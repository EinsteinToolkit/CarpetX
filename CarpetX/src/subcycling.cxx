#include "subcycling.hxx"

#include "schedule.hxx"
#include "timer.hxx"

#include <cctk.h>
#include <cctk_Parameters.h>

#include <AMReX_FabArray.H>
#include <AMReX_FabArrayBase.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_MFParallelFor.H>
#include <AMReX_MultiFab.H>

#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace CarpetX {

namespace {

using GroupData = GHExt::PatchData::LevelData::GroupData;

////////////////////////////////////////////////////////////////////////////////

// Runge-Kutta methods

// Butcher tableau
struct rk_tableau_t {
  int nstages;
  std::array<std::array<CCTK_REAL, 4>, 4> a;
  std::array<CCTK_REAL, 4> b, c;
};

constexpr rk_tableau_t rk_tableau(const rk_method_t method) {
  switch (method) {
  case rk_method_t::ssprk3:
    return {3,
            {{{}, {1}, {1.0 / 4, 1.0 / 4}}},
            {1.0 / 6, 1.0 / 6, 2.0 / 3},
            {0, 1, 1.0 / 2}};
  case rk_method_t::rk4:
    return {4,
            {{{}, {1.0 / 2}, {0, 1.0 / 2}, {0, 0, 1}}},
            {1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6},
            {0, 1.0 / 2, 1.0 / 2, 1}};
  }
  return {};
}

static_assert(rk_tableau(rk_method_t::ssprk3).nstages ==
              rk_num_stages(rk_method_t::ssprk3));
static_assert(rk_tableau(rk_method_t::rk4).nstages ==
              rk_num_stages(rk_method_t::rk4));

// Ratio between the time step sizes of a level and the next coarser
// level
constexpr CCTK_REAL rk_substep_ratio = 1.0 / 2;

// Dense output: The state at time `t0 + xsi * dt` is `y0 + dt *
// sum_s b_s(xsi) k_s`, with these weights `b_s(xsi)`
template <int RKSTAGES>
constexpr std::array<CCTK_REAL, RKSTAGES>
rk_dense_output_weights(const CCTK_REAL xsi) {
  static_assert(RKSTAGES == 3 || RKSTAGES == 4);
  const CCTK_REAL xsi2 = xsi * xsi;
  if constexpr (RKSTAGES == 3) {
    return {xsi - (5. / 6.) * xsi2, (1. / 6.) * xsi2, (2. / 3.) * xsi2};
  } else {
    const CCTK_REAL xsi3 = xsi2 * xsi;
    return {xsi - 1.5 * xsi2 + (2. / 3.) * xsi3, xsi2 - (2. / 3.) * xsi3,
            xsi2 - (2. / 3.) * xsi3, -0.5 * xsi2 + (2. / 3.) * xsi3};
  }
}

// The dense output at the end of the step must be the new state
template <rk_method_t method>
constexpr bool rk_dense_output_weights_end_at_tableau_b() {
  constexpr rk_tableau_t tableau = rk_tableau(method);
  const std::array<CCTK_REAL, tableau.nstages> b =
      rk_dense_output_weights<tableau.nstages>(1);
  for (int s = 0; s < tableau.nstages; ++s) {
    const CCTK_REAL difference = b[s] - tableau.b[s];
    if (!(difference <= 4 * std::numeric_limits<CCTK_REAL>::epsilon() &&
          -difference <= 4 * std::numeric_limits<CCTK_REAL>::epsilon()))
      return false;
  }
  return true;
}

static_assert(rk_dense_output_weights_end_at_tableau_b<rk_method_t::ssprk3>());
static_assert(rk_dense_output_weights_end_at_tableau_b<rk_method_t::rk4>());

// The state `Y_s` before stage `s` of a step of size `h` from `y`,
// expanded in `h`:
//
//   Y_s = y + f h * y' + df_f h^2 * y'' + h^3 * (d2f_f_f * f''ff +
//         df_df_f * f'f'f) + O(h^4)
//
// where `y' = f`, `y'' = f'f`, and `y''' = f''ff + f'f'f`
struct rk_fine_stage_t {
  CCTK_REAL f, df_f, d2f_f_f, df_df_f;
};

constexpr rk_fine_stage_t rk_fine_stage(const rk_tableau_t &tableau,
                                        const int s) {
  rk_fine_stage_t taylor{tableau.c[s], 0, 0, 0};
  for (int j = 0; j < s; ++j) {
    taylor.df_f += tableau.a[s][j] * tableau.c[j];
    taylor.d2f_f_f += tableau.a[s][j] * tableau.c[j] * tableau.c[j] / 2;
    for (int k = 0; k < j; ++k)
      taylor.df_df_f += tableau.a[s][j] * tableau.a[j][k] * tableau.c[k];
  }
  return taylor;
}

// Evaluate the state before stage `stage` (counted from 1) of a step
// of the fine level that begins at the fraction `xsi` of the coarse
// level's step of size `dtc`
template <rk_method_t method>
void rk_dense_output_impl(amrex::MultiFab &crse_patch,
                          const GroupData::rk_bands_t &bands, const int stage,
                          const CCTK_REAL xsi, const CCTK_REAL dtc) {
  constexpr rk_tableau_t tableau = rk_tableau(method);
  constexpr int RKSTAGES = tableau.nstages;
  static_assert(RKSTAGES == 3 || RKSTAGES == 4);
  assert(stage >= 1 && stage <= RKSTAGES);
  assert(int(bands.ks.size()) == RKSTAGES);

  constexpr CCTK_REAL r = rk_substep_ratio;
  const rk_fine_stage_t fine = rk_fine_stage(tableau, stage - 1);
  const CCTK_REAL at = fine.f * r;
  const CCTK_REAL att = fine.df_f * r * r;

  const int nvars = crse_patch.nComp();
  // The kernels below index all MultiFabs with one local box index
  assert(bands.old.nComp() == nvars);
  assert(bands.old.boxArray() == crse_patch.boxArray());
  assert(bands.old.DistributionMap() == crse_patch.DistributionMap());

  const CCTK_REAL xsi2 = xsi * xsi;

  // Start from the old state; the polynomial is then accumulated in
  // place
  amrex::MultiFab::Copy(crse_patch, bands.old, 0, 0, nvars, 0);

  auto yf_arrs = crse_patch.arrays();
  amrex::GpuArray<amrex::MultiArray4<const CCTK_REAL>, RKSTAGES> kcs_arrs;
  for (int s = 0; s < RKSTAGES; ++s) {
    const amrex::MultiFab &ks = bands.ks[s];
    assert(ks.nComp() == nvars);
    assert(ks.boxArray() == crse_patch.boxArray());
    assert(ks.DistributionMap() == crse_patch.DistributionMap());
    kcs_arrs[s] = ks.const_arrays();
  }

  if constexpr (RKSTAGES == 3) {
    const std::array<CCTK_REAL, 3> b = rk_dense_output_weights<3>(xsi);
    const std::array<CCTK_REAL, 3> bt = {
        1.0 - (5. / 3.) * xsi, // bt1
        (1. / 3.) * xsi,       // bt2
        (4. / 3.) * xsi        // bt3
    };
    constexpr std::array<CCTK_REAL, 3> btt = {
        -5. / 3., // btt1
        1. / 3.,  // btt2
        4. / 3.   // btt3
    };

    if (stage == 1) {
      amrex::ParallelFor(
          crse_patch, amrex::IntVect{0}, nvars,
          [=] AMREX_GPU_DEVICE(int b_, int i, int j, int k, int n) noexcept {
            const std::array<CCTK_REAL, 3> kk = {kcs_arrs[0][b_](i, j, k, n),
                                                 kcs_arrs[1][b_](i, j, k, n),
                                                 kcs_arrs[2][b_](i, j, k, n)};
            const CCTK_REAL uu = b[0] * kk[0] + b[1] * kk[1] + b[2] * kk[2];
            yf_arrs[b_](i, j, k, n) += dtc * uu;
          });
    } else if (stage == 2) {
      amrex::ParallelFor(
          crse_patch, amrex::IntVect{0}, nvars,
          [=] AMREX_GPU_DEVICE(int b_, int i, int j, int k, int n) noexcept {
            const std::array<CCTK_REAL, 3> kk = {kcs_arrs[0][b_](i, j, k, n),
                                                 kcs_arrs[1][b_](i, j, k, n),
                                                 kcs_arrs[2][b_](i, j, k, n)};
            const CCTK_REAL uu = b[0] * kk[0] + b[1] * kk[1] + b[2] * kk[2];
            const CCTK_REAL ut = bt[0] * kk[0] + bt[1] * kk[1] + bt[2] * kk[2];
            yf_arrs[b_](i, j, k, n) += dtc * (uu + at * ut);
          });
    } else { // stage 3
      amrex::ParallelFor(
          crse_patch, amrex::IntVect{0}, nvars,
          [=] AMREX_GPU_DEVICE(int b_, int i, int j, int k, int n) noexcept {
            const std::array<CCTK_REAL, 3> kk = {kcs_arrs[0][b_](i, j, k, n),
                                                 kcs_arrs[1][b_](i, j, k, n),
                                                 kcs_arrs[2][b_](i, j, k, n)};
            const CCTK_REAL uu = b[0] * kk[0] + b[1] * kk[1] + b[2] * kk[2];
            const CCTK_REAL ut = bt[0] * kk[0] + bt[1] * kk[1] + bt[2] * kk[2];
            const CCTK_REAL utt =
                btt[0] * kk[0] + btt[1] * kk[1] + btt[2] * kk[2];
            yf_arrs[b_](i, j, k, n) += dtc * (uu + at * ut + att * utt);
          });
    }
  } else { // RKSTAGES == 4
    const std::array<CCTK_REAL, 4> b = rk_dense_output_weights<4>(xsi);
    const std::array<CCTK_REAL, 4> bt = {
        1.0 - 3.0 * xsi + 2.0 * xsi2, // bt1
        2.0 * xsi - 2.0 * xsi2,       // bt2
        2.0 * xsi - 2.0 * xsi2,       // bt3
        -xsi + 2.0 * xsi2             // bt4
    };
    const std::array<CCTK_REAL, 4> btt = {
        -3.0 + 4.0 * xsi, // btt1
        2.0 - 4.0 * xsi,  // btt2
        2.0 - 4.0 * xsi,  // btt3
        -1.0 + 4.0 * xsi  // btt4
    };
    constexpr std::array<CCTK_REAL, 4> bttt = {
        4.0,  // bttt1
        -4.0, // bttt2
        -4.0, // bttt3
        4.0   // bttt4
    };

    if (stage == 1) {
      amrex::ParallelFor(
          crse_patch, amrex::IntVect{0}, nvars,
          [=] AMREX_GPU_DEVICE(int b_, int i, int j, int k, int n) noexcept {
            const std::array<CCTK_REAL, 4> kk = {
                kcs_arrs[0][b_](i, j, k, n), kcs_arrs[1][b_](i, j, k, n),
                kcs_arrs[2][b_](i, j, k, n), kcs_arrs[3][b_](i, j, k, n)};
            const CCTK_REAL uu =
                b[0] * kk[0] + b[1] * kk[1] + b[2] * kk[2] + b[3] * kk[3];
            yf_arrs[b_](i, j, k, n) += dtc * uu;
          });
    } else if (stage == 2) {
      amrex::ParallelFor(
          crse_patch, amrex::IntVect{0}, nvars,
          [=] AMREX_GPU_DEVICE(int b_, int i, int j, int k, int n) noexcept {
            const std::array<CCTK_REAL, 4> kk = {
                kcs_arrs[0][b_](i, j, k, n), kcs_arrs[1][b_](i, j, k, n),
                kcs_arrs[2][b_](i, j, k, n), kcs_arrs[3][b_](i, j, k, n)};
            const CCTK_REAL uu =
                b[0] * kk[0] + b[1] * kk[1] + b[2] * kk[2] + b[3] * kk[3];
            const CCTK_REAL ut =
                bt[0] * kk[0] + bt[1] * kk[1] + bt[2] * kk[2] + bt[3] * kk[3];
            yf_arrs[b_](i, j, k, n) += dtc * (uu + at * ut);
          });
    } else { // stage 3 or stage 4
      // The term `f'f'f` is taken from `k3 - k2`, whose `f'f` term
      // cancels only if stages 2 and 3 are evaluated at the same time
      static_assert(tableau.c[1] == tableau.c[2]);
      constexpr CCTK_REAL k3_minus_k2 =
          rk_fine_stage(tableau, 2).df_f - rk_fine_stage(tableau, 1).df_f;
      const CCTK_REAL attt = fine.d2f_f_f * r * r * r;
      const CCTK_REAL ak =
          (fine.df_df_f - fine.d2f_f_f) / (fine.d2f_f_f * k3_minus_k2);
      amrex::ParallelFor(
          crse_patch, amrex::IntVect{0}, nvars,
          [=] AMREX_GPU_DEVICE(int b_, int i, int j, int k, int n) noexcept {
            const std::array<CCTK_REAL, 4> kk = {
                kcs_arrs[0][b_](i, j, k, n), kcs_arrs[1][b_](i, j, k, n),
                kcs_arrs[2][b_](i, j, k, n), kcs_arrs[3][b_](i, j, k, n)};
            const CCTK_REAL uu =
                b[0] * kk[0] + b[1] * kk[1] + b[2] * kk[2] + b[3] * kk[3];
            const CCTK_REAL ut =
                bt[0] * kk[0] + bt[1] * kk[1] + bt[2] * kk[2] + bt[3] * kk[3];
            const CCTK_REAL utt = btt[0] * kk[0] + btt[1] * kk[1] +
                                  btt[2] * kk[2] + btt[3] * kk[3];
            const CCTK_REAL uttt = bttt[0] * kk[0] + bttt[1] * kk[1] +
                                   bttt[2] * kk[2] + bttt[3] * kk[3];
            yf_arrs[b_](i, j, k, n) +=
                dtc * (uu + at * ut + att * utt +
                       attt * (uttt + ak * (kk[2] - kk[1])));
          });
    }
  }
}

void rk_dense_output(amrex::MultiFab &crse_patch,
                     const GroupData::rk_bands_t &bands, const int stage,
                     const CCTK_REAL xsi, const CCTK_REAL dtc) {
  switch (bands.method) {
  case rk_method_t::ssprk3:
    rk_dense_output_impl<rk_method_t::ssprk3>(crse_patch, bands, stage, xsi,
                                              dtc);
    break;
  case rk_method_t::rk4:
    rk_dense_output_impl<rk_method_t::rk4>(crse_patch, bands, stage, xsi, dtc);
    break;
  }
}

////////////////////////////////////////////////////////////////////////////////

// Storing data for the next finer level

struct band_copy_t {
  amrex::MultiFab *band;
  const amrex::MultiFab *src;
};

// Copy the interiors of the sources into the bands
void copy_to_bands(const std::vector<band_copy_t> &copies,
                   const amrex::Periodicity &period) {
  for (const band_copy_t &copy : copies) {
    assert(copy.band->ixType() == copy.src->ixType());
    assert(copy.band->nComp() == copy.src->nComp());
    copy.band->ParallelCopy_nowait(*copy.src, 0, 0, copy.band->nComp(),
                                   amrex::IntVect{0}, amrex::IntVect{0},
                                   period);
  }
  for (const band_copy_t &copy : copies)
    copy.band->ParallelCopy_finish();
}

// Ensure that `finegroupdata.rk_bands` exists and has the layout of
// the coarse grid points from which the coarse-fine ghost zones of
// `finegroupdata` are prolongated. There are no bands if there are no
// such points.
void setup_bands(GroupData &finegroupdata, const amrex::Geometry &fgeom,
                 const amrex::Geometry &cgeom, const rk_method_t method) {
  const amrex::MultiFab &fmfab = *finegroupdata.mfab.at(0);
  const amrex::IntVect &nghosts = fmfab.nGrowVect();
  if (nghosts.max() == 0) {
    finegroupdata.rk_bands = nullptr;
    return;
  }

  // This is the same call as in `FillPatch_ProlongateGhosts`
  const amrex::IntVect ratio{2, 2, 2};
  const amrex::EB2::IndexSpace *const index_space = nullptr;
  const amrex::InterpolaterBoxCoarsener &coarsener =
      finegroupdata.interpolator->BoxCoarsener(ratio);
  const amrex::FabArrayBase::FPinfo &fpc = amrex::FabArrayBase::TheFPinfo(
      fmfab, fmfab, nghosts, coarsener, fgeom, cgeom, index_space);
  if (fpc.ba_crse_patch.empty()) {
    finegroupdata.rk_bands = nullptr;
    return;
  }

  const int nstages = rk_num_stages(method);
  auto &bands = finegroupdata.rk_bands;
  if (bands && int(bands->ks.size()) == nstages &&
      bands->old.boxArray() == fpc.ba_crse_patch &&
      bands->old.DistributionMap() == fpc.dm_patch)
    return;

  const auto make_band = [&]() {
    amrex::MultiFab band(fpc.ba_crse_patch, fpc.dm_patch, finegroupdata.numvars,
                         0, amrex::MFInfo(), *fpc.fact_crse_patch);
    // The bands are defined everywhere, also outside the domain where
    // nothing is copied into them
    band.setVal(0);
    return band;
  };
  bands = std::make_unique<GroupData::rk_bands_t>();
  bands->old = make_band();
  for (int s = 0; s < nstages; ++s)
    bands->ks.push_back(make_band());
}

} // namespace

void StoreRKOldState(const int level, const std::vector<int> &groups,
                     const rk_method_t method) {
  static Timer timer("StoreRKOldState");
  Interval interval(timer);

  // The state on this level is at the beginning of a time step. The
  // coarsest level has no coarse-fine ghost zones.
  if (level > 0)
    for (const auto &patchdata : ghext->patchdata)
      if (level < int(patchdata.leveldata.size()))
        for (const int gi : groups)
          patchdata.leveldata.at(level).groupdata.at(gi)->rk_fill = {method, 0};

  for (const auto &patchdata : ghext->patchdata) {
    if (level + 1 >= int(patchdata.leveldata.size()))
      continue;
    const auto &leveldata = patchdata.leveldata.at(level);
    const auto &fineleveldata = patchdata.leveldata.at(level + 1);
    const amrex::Geometry &cgeom = patchdata.amrcore->Geom(level);
    const amrex::Geometry &fgeom = patchdata.amrcore->Geom(level + 1);

    std::vector<band_copy_t> copies;
    for (const int gi : groups) {
      const auto &groupdata = *leveldata.groupdata.at(gi);
      auto &finegroupdata = *fineleveldata.groupdata.at(gi);
      assert(finegroupdata.numvars == groupdata.numvars);

      setup_bands(finegroupdata, fgeom, cgeom, method);
      if (!finegroupdata.rk_bands)
        continue;
      auto &bands = *finegroupdata.rk_bands;

      for (int vi = 0; vi < groupdata.numvars; ++vi)
        error_if_invalid(groupdata, vi, 0, make_valid_int(), []() {
          return "StoreRKOldState: The time step starts from the state on "
                 "time level 0";
        });

      bands.method = method;
      bands.iteration = leveldata.iteration;
      bands.num_stored = 0;
      copies.push_back({&bands.old, groupdata.mfab.at(0).get()});
    }
    copy_to_bands(copies, cgeom.periodicity());
  }
}

void StoreRKStage(const int level, const std::vector<int> &groups,
                  const std::vector<int> &rhs_groups, const int stage) {
  static Timer timer("StoreRKStage");
  Interval interval(timer);

  assert(rhs_groups.size() == groups.size());

  for (const auto &patchdata : ghext->patchdata) {
    if (level + 1 >= int(patchdata.leveldata.size()))
      continue;
    const auto &leveldata = patchdata.leveldata.at(level);
    const auto &fineleveldata = patchdata.leveldata.at(level + 1);
    const amrex::Geometry &cgeom = patchdata.amrcore->Geom(level);

    std::vector<band_copy_t> copies;
    for (std::size_t n = 0; n < groups.size(); ++n) {
      const auto &rhs_groupdata = *leveldata.groupdata.at(rhs_groups[n]);
      auto &finegroupdata = *fineleveldata.groupdata.at(groups[n]);
      assert(finegroupdata.numvars == rhs_groupdata.numvars);

      if (!finegroupdata.rk_bands)
        continue;
      auto &bands = *finegroupdata.rk_bands;

      if (bands.iteration != leveldata.iteration ||
          bands.num_stored != stage - 1 || stage > int(bands.ks.size()))
        CCTK_VERROR("StoreRKStage: Cannot store Runge-Kutta stage %d of "
                    "group %s on patch %d, refinement level %d: this is not "
                    "the next stage of the current time step (%d of %d "
                    "stages are stored)",
                    stage, CCTK_FullGroupName(groups[n]), leveldata.patch,
                    level, bands.num_stored, int(bands.ks.size()));

      for (int vi = 0; vi < rhs_groupdata.numvars; ++vi)
        error_if_invalid(rhs_groupdata, vi, 0, make_valid_int(), []() {
          return "StoreRKStage: The right-hand side is read from time level 0";
        });

      ++bands.num_stored;
      copies.push_back(
          {&bands.ks.at(stage - 1), rhs_groupdata.mfab.at(0).get()});
    }
    copy_to_bands(copies, cgeom.periodicity());
  }
}

void SetRKStage(const int level, const std::vector<int> &groups,
                const rk_method_t method, const int stage) {
  assert(stage >= 1 && stage <= rk_num_stages(method));

  // The coarsest level has no coarse-fine ghost zones
  if (level == 0)
    return;

  for (const auto &patchdata : ghext->patchdata) {
    if (level >= int(patchdata.leveldata.size()))
      continue;
    const auto &leveldata = patchdata.leveldata.at(level);
    for (const int gi : groups)
      leveldata.groupdata.at(gi)->rk_fill = {method, stage};
  }
}

void FillRKCoarsePatch(amrex::MultiFab &crse_patch,
                       const GHExt::PatchData::LevelData &leveldata,
                       const GHExt::PatchData::LevelData &coarseleveldata,
                       const GroupData &groupdata, const CCTK_REAL delta_time) {
  static Timer timer("FillRKCoarsePatch");
  Interval interval(timer);

  assert(groupdata.rk_fill);
  const rk_method_t method = groupdata.rk_fill->method;
  const int completed = groupdata.rk_fill->stage;
  const int nstages = rk_num_stages(method);

  if (!groupdata.rk_bands || groupdata.rk_bands->method != method ||
      groupdata.rk_bands->iteration != coarseleveldata.iteration ||
      groupdata.rk_bands->num_stored != nstages)
    CCTK_VERROR("Cannot fill the coarse-fine ghost zones of group %s on "
                "patch %d, refinement level %d: The Runge-Kutta stages of "
                "the current time step of the next coarser level have not "
                "all been stored. With subcycling, the time integrator must "
                "call StoreRKOldState and StoreRKStage on every level.",
                CCTK_FullGroupName(groupdata.groupindex), groupdata.patch,
                groupdata.level);
  const auto &bands = *groupdata.rk_bands;

  // The fraction of the coarse level's step at which the current step
  // of this level begins and ends
  const rat64 coarse_begin =
      coarseleveldata.iteration - coarseleveldata.delta_iteration;
  const rat64 end =
      (leveldata.iteration - coarse_begin) / coarseleveldata.delta_iteration;
  const rat64 begin =
      end - leveldata.delta_iteration / coarseleveldata.delta_iteration;
  assert(begin >= 0 && end <= 1);

  // After the last stage, the state is the one at the end of this
  // level's step, which is the state before the first stage of a step
  // that begins there
  assert(completed >= 0 && completed <= nstages);
  const bool step_done = completed == nstages;
  const int stage = step_done ? 1 : completed + 1;
  const CCTK_REAL xsi = CCTK_REAL(step_done ? end : begin);
  const CCTK_REAL dtc = delta_time * CCTK_REAL(coarseleveldata.delta_iteration);
  using std::isfinite;
  assert(isfinite(dtc) && dtc > 0);

  rk_dense_output(crse_patch, bands, stage, xsi, dtc);
}

} // namespace CarpetX
