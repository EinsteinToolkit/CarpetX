#ifndef CARPETX_CARPETX_SUBCYCLING_HXX
#define CARPETX_CARPETX_SUBCYCLING_HXX

#include "driver.hxx"

#include <cctk.h>

#include <AMReX_MultiFab.H>

#include <vector>

namespace CarpetX {

// Subcycling in time
//
// With subcycling, a refined level takes two time steps while the
// next coarser level takes one, and the coarser level takes its step
// first. While the refined level takes its steps, the coarser level
// is thus already at the end of its step, and the coarse-fine ghost
// zones of the refined level cannot be prolongated from its state.
//
// Instead, the time integrator stores the state at the beginning of
// the coarser level's step and the right-hand sides of all its
// Runge-Kutta stages, on those coarse grid points from which the
// refined level's ghost zones are prolongated. From these, the state
// of the coarser level is known as a polynomial in time over its
// whole step ("dense output"). The state that the refined level needs
// in its ghost zones before each of its own Runge-Kutta stages is
// obtained by expanding this polynomial in the refined level's step
// size, and is then prolongated in space. This follows McCorquodale &
// Colella (2011), who describe the method for the classical
// fourth-order Runge-Kutta method.
//
// The time integrator calls `StoreRKOldState`, `StoreRKStage`, and
// `SetRKStage` while it takes a step on a level. The functions do
// nothing for the parts that are not needed, e.g. on the finest level
// or for a level without a coarse-fine boundary.

// Number of stages of a Runge-Kutta method
constexpr int rk_num_stages(const rk_method_t method) {
  switch (method) {
  case rk_method_t::ssprk3:
    return 3;
  case rk_method_t::rk4:
    return 4;
  }
  return 0;
}

// Call this at the beginning of a time step of level `level`, before
// the first right-hand side is evaluated: Store the state (time level
// 0) of the grid function groups `groups` for the next finer level.
// From now on, a SYNC of these groups fills their coarse-fine ghost
// zones on level `level` from the data stored on the next coarser
// level.
void StoreRKOldState(int level, const std::vector<int> &groups,
                     rk_method_t method);

// Call this after the right-hand side of Runge-Kutta stage `stage`
// (counted from 1) has been evaluated on level `level`: Store the
// right-hand sides `rhs_groups` (time level 0) of the grid function
// groups `groups` for the next finer level. The stages must be stored
// in order.
void StoreRKStage(int level, const std::vector<int> &groups,
                  const std::vector<int> &rhs_groups, int stage);

// Call this after the state of the grid function groups `groups` has
// been updated on level `level` at the end of Runge-Kutta stage
// `stage` (counted from 1): From now on, a SYNC of these groups fills
// their coarse-fine ghost zones for the state that the update has
// produced.
void SetRKStage(int level, const std::vector<int> &groups, rk_method_t method,
                int stage);

// Evaluate the state of the next coarser level on the grid points
// from which the coarse-fine ghost zones of `groupdata` are
// prolongated, as requested by `groupdata.rk_fill`. `crse_patch` must
// have the same layout as the stored data. `delta_time` is the step
// size of the coarsest level.
void FillRKCoarsePatch(amrex::MultiFab &crse_patch,
                       const GHExt::PatchData::LevelData &leveldata,
                       const GHExt::PatchData::LevelData &coarseleveldata,
                       const GHExt::PatchData::LevelData::GroupData &groupdata,
                       CCTK_REAL delta_time);

} // namespace CarpetX

#endif // #ifndef CARPETX_CARPETX_SUBCYCLING_HXX
