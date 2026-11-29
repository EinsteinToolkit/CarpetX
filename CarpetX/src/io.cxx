#include "driver.hxx"
#include "io.hxx"
#include "io_adios2.hxx"
#include "io_meta.hxx"
#include "io_norm.hxx"
#include "io_openpmd.hxx"
#include "io_silo.hxx"
#include "io_tsv.hxx"
#include "schedule.hxx"
#include "timer.hxx"

#include <CactusBase/IOUtil/src/ioGH.h>
#include <CactusBase/IOUtil/src/ioutil_CheckpointRecovery.h>

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>
#include <util_Table.h>

#include <AMReX.H>
#include <AMReX_Orientation.H>
#include <AMReX_PlotFileUtil.H>
#include <AMReX_VisMF.H>

#include <yaml-cpp/yaml.h>

#include <algorithm>
#include <cmath>
#include <regex>
#include <string>
#include <utility>
#include <vector>

namespace CarpetX {

////////////////////////////////////////////////////////////////////////////////

namespace {
std::vector<bool> find_groups(const char *const method,
                              const char *const out_vars) {
  DECLARE_CCTK_PARAMETERS;

  std::vector<bool> enabled(CCTK_NumGroups(), false);
  const auto callback{
      [](const int index, const char *const optstring, void *const arg) {
        std::vector<bool> &enabled = *static_cast<std::vector<bool> *>(arg);
        enabled.at(CCTK_GroupIndexFromVarI(index)) = true;
      }};
  CCTK_TraverseString(out_vars, callback, &enabled, CCTK_GROUP_OR_VAR);
  if (verbose) {
    CCTK_VINFO("%s output for groups:", method);
    for (int gi = 0; gi < CCTK_NumGroups(); ++gi)
      if (enabled.at(gi))
        CCTK_VINFO("  %s", CCTK_FullGroupName(gi));
  }
  return enabled;
}

std::string get_parameter_filename() {
  std::vector<char> buf(10000);
  int ilen = CCTK_ParameterFilename(buf.size(), buf.data());
  assert(ilen < int(buf.size() - 1));
  std::string parfilename(buf.data());
  // Remove directory prefix, if any
  auto slash = parfilename.rfind('/');
  if (slash != std::string::npos)
    parfilename = parfilename.substr(slash + 1);
  // Remove suffix, if it is there
  auto suffix = parfilename.rfind('.');
  if (suffix != std::string::npos && parfilename.substr(suffix) == ".par")
    parfilename = parfilename.substr(0, suffix);
  return parfilename;
}

std::string get_simulation_name() {
  std::string name = get_parameter_filename();
  const size_t last_slash = name.rfind('/');
  if (last_slash != std::string::npos && last_slash < name.length())
    name = name.substr(last_slash + 1);
  const size_t last_dot = name.rfind('.');
  if (last_dot != std::string::npos && last_dot > 0)
    name = name.substr(0, last_dot);
  return name;
}
} // namespace

////////////////////////////////////////////////////////////////////////////////

// Recovering

int recover_iteration = -1;

extern "C" int CarpetX_RecoverParameters() {
  DECLARE_CCTK_PARAMETERS;

  static Timer timer("RecoverParameters");
  Interval interval(timer);

  if (CCTK_EQUALS(recover_method, "openpmd")) {

#ifdef HAVE_CAPABILITY_openPMD_api
    recover_iteration = InputOpenPMDParameters(recover_dir, recover_file);
#else
    CCTK_VERROR(
        "CarpetX::recover_method is set to \"openpmd\", but openPMD_api "
        "is not enabled");
#endif

  } else if (CCTK_EQUALS(recover_method, "silo")) {

#ifdef HAVE_CAPABILITY_Silo
    if (recover_iteration < 0)
      recover_iteration = InputSiloParameters(recover_dir, recover_file);
#else
    CCTK_VERROR("CarpetX::recover_method is set to \"silo\", but Silo "
                "is not enabled");
#endif

  } else {
    CCTK_ERROR("unknown value for paramater CarpetX::recover_method");
  }

  return recover_iteration >= 0;
}

////////////////////////////////////////////////////////////////////////////////

void RecoverGridStructure(cGH *restrict cctkGH) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  if (CCTK_EQUALS(recover_method, "openpmd")) {

#ifdef HAVE_CAPABILITY_openPMD_api
    InputOpenPMDGridStructure(cctkGH, recover_dir, recover_file,
                              recover_iteration);
#else
    CCTK_VERROR(
        "CarpetX::recover_method is set to \"openpmd\", but openPMD_api "
        "is not enabled");
#endif

  } else if (CCTK_EQUALS(recover_method, "silo")) {

#ifdef HAVE_CAPABILITY_Silo
    InputSiloGridStructure(cctkGH, recover_dir, recover_file,
                           recover_iteration);
#else
    CCTK_VERROR("CarpetX::recover_method is set to \"silo\", but Silo "
                "is not enabled");
#endif

  } else {
    CCTK_ERROR("unknown value for paramater CarpetX::recover_method");
  }
}

////////////////////////////////////////////////////////////////////////////////

void RecoverGH(const cGH *restrict cctkGH) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  static Timer timer("RecoverGH");
  Interval interval(timer);

  const bool is_root = CCTK_MyProc(nullptr) == 0;
  if (is_root) {
    const int runtime = CCTK_RunTime(); // seconds
    CCTK_VINFO("RecoverGH: iteration %d, time %f, run time %.2f h",
               cctk_iteration, double(cctk_time), double(runtime / 3600));
  }

  // Find input groups
  const std::vector<bool> group_enabled = [&] {
    std::vector<bool> enabled(CCTK_NumGroups(), false);
    for (int gi = 0; gi < CCTK_NumGroups(); ++gi) {
      const GHExt::GlobalData &globaldata = ghext->globaldata;
      if (globaldata.arraygroupdata.at(gi)) {
        // grid array
        enabled.at(gi) = globaldata.arraygroupdata.at(gi)->do_checkpoint;
      } else {
        // grid function
        const int patch = 0;
        const int level = 0;
        const GHExt::PatchData::LevelData &leveldata =
            ghext->patchdata.at(patch).leveldata.at(level);
        assert(leveldata.groupdata.at(gi));
        enabled.at(gi) = leveldata.groupdata.at(gi)->do_checkpoint;
      }
    }
    return enabled;
  }();

  if (CCTK_EQUALS(recover_method, "openpmd")) {

#ifdef HAVE_CAPABILITY_openPMD_api
    InputOpenPMD(cctkGH, group_enabled, recover_dir, recover_file);
#else
    CCTK_VERROR(
        "CarpetX::recover_method is set to \"openpmd\", but openPMD_api "
        "is not enabled");
#endif

  } else if (CCTK_EQUALS(recover_method, "silo")) {

#ifdef HAVE_CAPABILITY_Silo
    InputSilo(cctkGH, group_enabled, recover_dir, recover_file);
#else
    CCTK_VERROR("CarpetX::recover_method is set to \"silo\", but Silo "
                "is not enabled");
#endif

  } else {
    CCTK_ERROR("unknown value for paramater CarpetX::recover_method");
  }

  // Increment epoch
  carpetx_epoch.fetch_add(1, std::memory_order_relaxed);
}

void InputGH(const cGH *restrict cctkGH) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  static Timer timer("InputGH");
  Interval interval(timer);

  if (filereader_ID_files[0] == '\0')
    return;

  const bool is_root = CCTK_MyProc(nullptr) == 0;
  if (is_root) {
    const int runtime = CCTK_RunTime(); // seconds
    CCTK_VINFO("InputGH: iteration %d, time %f, run time %.2f h",
               cctk_iteration, double(cctk_time), double(runtime / 3600.0));
  }

  if (CCTK_EQUALS(filereader_method, "openpmd")) {

#ifdef HAVE_CAPABILITY_openPMD_api
    // TODO: handle multiple file names in `filereader_ID_files`
    const std::vector<bool> input_group =
        find_groups("openPMD", filereader_ID_vars);
    const std::string simulation_name = get_simulation_name();
    InputOpenPMD(cctkGH, input_group, filereader_ID_dir, filereader_ID_files);
#else
    // TODO: Check this at paramcheck
    CCTK_VERROR(
        "CarpetX::filereader_method is set to \"openpmd\", but openPMD_api "
        "is not enabled");
#endif

  } else if (CCTK_EQUALS(filereader_method, "silo")) {

    const std::vector<bool> input_group =
        find_groups("Silo", filereader_ID_vars);
#ifdef HAVE_CAPABILITY_Silo
    // TODO: Stop at paramcheck time when Silo input parameters are
    // set, but Silo is not available
    // TODO: handle multiple file names in `filereader_ID_files`
    const std::string simulation_name = get_simulation_name();
    InputSilo(cctkGH, input_group, filereader_ID_dir, filereader_ID_files);
#else
    // TODO: Check this at paramcheck
    CCTK_VERROR("CarpetX::filereader_method is set to \"silo\", but Silo is "
                "not enabled");
#endif

  } else {
    CCTK_ERROR("unknown value for paramater CarpetX::filereader_method");
  }
}

////////////////////////////////////////////////////////////////////////////////

void OutputPlotfile(const cGH *restrict cctkGH) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  static Timer timer("OutputPlotfile");
  Interval interval(timer);

  const int numgroups = CCTK_NumGroups();
  std::vector<bool> group_enabled(numgroups, false);
  auto enable_group{[](int index, const char *optstring, void *callback) {
    std::vector<bool> &group_enabled =
        *static_cast<std::vector<bool> *>(callback);
    // CCTK_TraverseString expands the given groups into their variables
    // so I condense it down again to groups only
    group_enabled.at(CCTK_GroupIndexFromVarI(index)) = true;
  }};
  CCTK_TraverseString(out_plotfile_groups, enable_group, &group_enabled,
                      CCTK_GROUP_OR_VAR);

  // TODO: Set the number of output files (the number of files written
  // in parallel) to reduce the total number of files
  // VisMF::SetNOutFiles(saveNFiles);

  for (int gi = 0; gi < numgroups; ++gi) {
    if (!group_enabled.at(gi))
      continue;
    if (CCTK_GroupTypeI(gi) != CCTK_GF)
      continue;

    auto &restrict groupdata0 =
        *ghext->patchdata.at(0).leveldata.at(0).groupdata.at(gi);
    if (groupdata0.mfab.size() > 0) {
      const int tl = 0;

      std::string groupname = CCTK_FullGroupName(gi);
      groupname = regex_replace(groupname, std::regex("::"), "-");
      for (auto &c : groupname)
        c = tolower(c);

      for (const auto &restrict patchdata : ghext->patchdata) {

        const std::string basename = [&]() {
          std::ostringstream buf;
          buf << groupname << ".it" << std::setw(8) << std::setfill('0')
              << cctk_iteration;
          if (ghext->num_patches() > 1)
            buf << ".m" << std::setw(2) << std::setfill('0') << patchdata.patch;
          return buf.str();
        }();
        const std::string filename = std::string(out_dir) + "/" + basename;

        amrex::Vector<std::string> varnames(groupdata0.numvars);
        for (int vi = 0; vi < groupdata0.numvars; ++vi) {
          std::ostringstream buf;
          buf << CCTK_VarName(groupdata0.firstvarindex + vi);
          for (int i = 0; i < tl; ++i)
            buf << "_p";
          varnames.at(vi) = buf.str();
        }

        amrex::Vector<const amrex::MultiFab *> mfabs(
            patchdata.leveldata.size());
        amrex::Vector<amrex::Geometry> geoms(patchdata.leveldata.size());
        amrex::Vector<int> iters(patchdata.leveldata.size());
        amrex::Vector<amrex::IntVect> reffacts(patchdata.leveldata.size());
        for (const auto &restrict leveldata : patchdata.leveldata) {
          mfabs.at(leveldata.level) = &*leveldata.groupdata.at(gi)->mfab.at(tl);
          geoms.at(leveldata.level) = patchdata.amrcore->Geom(leveldata.level);
          iters.at(leveldata.level) = cctk_iteration;
          reffacts.at(leveldata.level) = amrex::IntVect{2, 2, 2};
        }

        // TODO: Output all groups into a single file
        WriteMultiLevelPlotfile(filename, mfabs.size(), mfabs, varnames, geoms,
                                cctk_time, iters, reffacts);

        const bool is_root = CCTK_MyProc(nullptr) == 0;
        if (is_root) {
          const std::string visitname = [&]() {
            std::ostringstream buf;
            buf << out_dir << "/" << groupname << ".visit";
            return buf.str();
          }();
          std::ofstream visit(visitname, std::ios::app);
          assert(visit.good());
          visit << basename << "/Header\n";
          visit.close();
        } // if is_root
      } // for patchdata
    }
  }
}

////////////////////////////////////////////////////////////////////////////////

struct parameters {};
YAML::Emitter &operator<<(YAML::Emitter &yaml, parameters) {
  // Collect all parameters and their values
  std::vector<std::pair<std::string, const cParamData *> > parameter_values;
  int first = 1;
  for (;;) {
    const cParamData *data;
    // This call is not thread safe
    const int iret = CCTK_ParameterWalk(first, nullptr, nullptr, &data);
    assert(iret >= 0);
    if (iret)
      break;
    first = 0;
    // Ignore inactive thorns
    if (!CCTK_IsThornActive(data->thorn))
      continue;
    const std::string fullname = std::string(data->thorn) + "::" + data->name;
    parameter_values.emplace_back(fullname, data);
  }

  // Sort parameters alphabetically
  std::sort(parameter_values.begin(), parameter_values.end());

  // Output parameters
  yaml << YAML::LocalTag("parameters-1.0.0");
  yaml << YAML::BeginMap;
  for (const auto &parameter_value : parameter_values) {
    const std::string &fullname = parameter_value.first;
    const cParamData *const data = parameter_value.second;
    yaml << YAML::Key << fullname << YAML::Value << YAML::Flow;
    int type;
    const void *const pvalue =
        CCTK_ParameterGet(data->name, data->thorn, &type);
    switch (type) {
    case PARAMETER_KEYWORD:
    case PARAMETER_STRING:
      yaml << *static_cast<const char *const *>(pvalue);
      break;
    case PARAMETER_INT:
      yaml << *static_cast<const CCTK_INT *>(pvalue);
      break;
    case PARAMETER_REAL:
      yaml << *static_cast<const CCTK_REAL *>(pvalue);
      break;
    case PARAMETER_BOOLEAN:
      yaml << static_cast<bool>(*static_cast<const CCTK_INT *>(pvalue));
      break;
    default:
      assert(0);
    }
  }
  yaml << YAML::EndMap;

  return yaml;
}

void OutputMetadata(const cGH *restrict cctkGH) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  if (!out_metadata)
    return;

  static Timer timer("OutputMetadata");
  Interval interval(timer);

  const bool is_root = CCTK_MyProc(nullptr) == 0;
  if (!is_root)
    return;

  {
    YAML::Emitter yaml;
    yaml << YAML::Comment("CarpetX Metadata");
    yaml << YAML::BeginDoc;
    yaml << YAML::LocalTag("carpetx-metadata-1.0.0");
    yaml << YAML::BeginMap;
    yaml << YAML::Key << "nghostzones";
    yaml << YAML::Value << YAML::Flow << YAML::BeginSeq;
    for (int d = 0; d < dim; ++d)
      yaml << cctk_nghostzones[d];
    yaml << YAML::EndSeq;
    // Note: origin_space and delta_space are nan at this point
    // yaml << YAML::Key << "origin_space";
    // yaml << YAML::Value << YAML::Flow << YAML::BeginSeq;
    // for (int d = 0; d < dim; ++d)
    //   yaml << cctk_origin_space[d];
    // yaml << YAML::EndSeq;
    // yaml << YAML::Key << "delta_space";
    // yaml << YAML::Value << YAML::Flow << YAML::BeginSeq;
    // for (int d = 0; d < dim; ++d)
    //   yaml << cctk_delta_space[d];
    // yaml << YAML::EndSeq;
    yaml << YAML::Key << "iteration";
    yaml << YAML::Value << cctk_iteration;
    yaml << YAML::Key << "time";
    yaml << YAML::Value << cctk_time;
    yaml << YAML::Key << "delta_time";
    yaml << YAML::Value << cctk_delta_time;
    yaml << YAML::Key << "ghext";
    yaml << YAML::Value << *ghext;
    // yaml << YAML::Key << "parameters";
    // yaml << YAML::Value << parameters();
    yaml << YAML::EndMap;
    yaml << YAML::EndDoc;

    std::ostringstream buf;
    buf << out_dir << "/carpetx-metadata"
        << ".it" << std::setw(8) << std::setfill('0') << cctk_iteration
        << ".yaml";
    const std::string filename = buf.str();
    std::ofstream file(filename.c_str(), std::ofstream::out);
    file << yaml.c_str();
  }

  {
    YAML::Emitter yaml;
    yaml << YAML::Comment("Parameters");
    yaml << YAML::BeginDoc;
    yaml << parameters();
    yaml << YAML::EndDoc;

    std::ostringstream buf;
    buf << out_dir << "/parameters"
        << ".it" << std::setw(8) << std::setfill('0') << cctk_iteration
        << ".yaml";
    const std::string filename = buf.str();
    std::ofstream file(filename.c_str(), std::ofstream::out);
    file << yaml.c_str();
  }
}

int OutputGH(const cGH *restrict cctkGH) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  static Timer timer("OutputGH");
  Interval interval(timer);

  const bool is_root = CCTK_MyProc(nullptr) == 0;
  if (is_root)
    CCTK_VINFO("OutputGH: iteration %d, time %f, run time %d s", cctk_iteration,
               double(cctk_time), CCTK_RunTime());

  {
    const int every = out_metadata_every == -1 ? out_every : out_metadata_every;
    if (every > 0 && cctk_iteration % every == 0)
      OutputMetadata(cctkGH);
  }

  {
    const int every = out_norm_every == -1 ? out_every : out_norm_every;
    if (every > 0 && cctk_iteration % every == 0)
      OutputNorms(cctkGH);
  }

  {
    const int every = out_adios2_every == -1 ? out_every : out_adios2_every;
    if (every > 0 && cctk_iteration % every == 0) {
      const std::vector<bool> group_enabled =
          find_groups("ADIOS2", out_adios2_vars);
#ifdef HAVE_CAPABILITY_ADIOS2
      // TODO: Stop at paramcheck time when ADIOS2 output parameters
      // are set, but ADIOS2 is not available
      const std::string simulation_name = get_simulation_name();
      OutputADIOS2(cctkGH, group_enabled, out_dir, simulation_name);
#else
      if (strlen(out_adios2_vars) != 0)
        CCTK_VERROR("ADIOS2 is not enabled. The parameter "
                    "CarpetX::out_adios2_vars must be empty.");
#endif
    }
  }

  {
    const int every = out_openpmd_every == -1 ? out_every : out_openpmd_every;
    if (every > 0 && cctk_iteration % every == 0) {
      const std::vector<bool> group_enabled =
          find_groups("openPMD", out_openpmd_vars);
#ifdef HAVE_CAPABILITY_openPMD_api
      // TODO: Stop at paramcheck time when openPMD output parameters
      // are set, but openPMD is not available
      const std::string simulation_name = get_simulation_name();
      OutputOpenPMD(cctkGH, group_enabled, out_dir, simulation_name);
#else
      if (strlen(out_openpmd_vars) != 0)
        CCTK_VERROR("openPMD is not enabled. The parameter "
                    "CarpetX::out_openpmd_vars must be empty.");
#endif
    }
  }

  {
    const int every = out_plotfile_every == -1 ? out_every : out_plotfile_every;
    if (every > 0 && cctk_iteration % every == 0)
      OutputPlotfile(cctkGH);
  }

  {
    const int every = out_silo_every == -1 ? out_every : out_silo_every;
    if (every > 0 && cctk_iteration % every == 0) {
      const std::vector<bool> group_enabled =
          find_groups("Silo", out_silo_vars);
#ifdef HAVE_CAPABILITY_Silo
      // TODO: Stop at paramcheck time when Silo output parameters are
      // set, but Silo is not available
      const std::string simulation_name = get_simulation_name();
      OutputSilo(cctkGH, group_enabled, out_dir, simulation_name);
#else
      if (strlen(out_silo_vars) != 0)
        CCTK_VERROR("Silo is not enabled. The parameter "
                    "CarpetX::out_silo_vars must be empty.");
#endif
    }
  }

  OutputTSVold(cctkGH);

  {
    const int every = out_tsv_every == -1 ? out_every : out_tsv_every;
    if (every > 0 && cctk_iteration % every == 0)
      OutputTSV(cctkGH);
  }

  // Describe all output files
  OutputMeta(cctkGH);

  if (is_root)
    CCTK_VINFO("OutputGH done.");

  // TODO: This should be the number of variables output
  return 0;
}

////////////////////////////////////////////////////////////////////////////////

void Checkpoint(const cGH *const restrict cctkGH) {
  DECLARE_CCTK_PARAMETERS;

  static int last_checkpoint_iteration = -1;

  if (cctkGH->cctk_iteration == recover_iteration) {
    CCTK_VINFO(
        "Recovered from checkpoint at iteration %d; skipping checkpointing",
        cctkGH->cctk_iteration);
    return;
  }

  if (cctkGH->cctk_iteration <= last_checkpoint_iteration) {
    CCTK_VINFO(
        "Already wrote checkpoint at iteration %d; skipping checkpointing",
        cctkGH->cctk_iteration);
    return;
  }

  // With subcycling, the refinement boundary of a level that is
  // behind its next coarser level is filled from data that the time
  // integrator has stored on that level. These data are not
  // checkpointed, and the levels restart at the same time when
  // recovering.
  if (!levels_are_aligned())
    CCTK_VERROR("Cannot checkpoint at iteration %d: With "
                "CarpetX::use_subcycling = \"yes\", a checkpoint can only be "
                "written when all refinement levels are at the same time",
                cctkGH->cctk_iteration);

  last_checkpoint_iteration = cctkGH->cctk_iteration;

  static Timer timer("Checkpoint");
  Interval interval(timer);

  if (CCTK_EQUALS(checkpoint_method, "openpmd")) {

#ifdef HAVE_CAPABILITY_openPMD_api
    const std::vector<bool> checkpoint_group = [&] {
      std::vector<bool> enabled(CCTK_NumGroups(), false);
      for (int gi = 0; gi < CCTK_NumGroups(); ++gi) {
        const GHExt::GlobalData &globaldata = ghext->globaldata;
        if (globaldata.arraygroupdata.at(gi)) {
          // grid array
          enabled.at(gi) = globaldata.arraygroupdata.at(gi)->do_checkpoint;
        } else {
          // grid function
          const int patch = 0;
          const GHExt::PatchData &patchdata = ghext->patchdata.at(patch);
          const int level = 0;
          const GHExt::PatchData::LevelData &leveldata =
              patchdata.leveldata.at(level);
          assert(leveldata.groupdata.at(gi));
          enabled.at(gi) = leveldata.groupdata.at(gi)->do_checkpoint;
        }
      }
      return enabled;
    }();
    OutputOpenPMD(cctkGH, checkpoint_group, checkpoint_dir, checkpoint_file);
#else
    // TODO: Check this at paramcheck
    CCTK_VERROR(
        "CarpetX::checkpoint_method is set to \"openpmd\", but openPMD_api is "
        "not enabled");
#endif

  } else if (CCTK_EQUALS(checkpoint_method, "silo")) {

#ifdef HAVE_CAPABILITY_Silo
    const std::vector<bool> checkpoint_group = [&] {
      std::vector<bool> enabled(CCTK_NumGroups(), false);
      for (int gi = 0; gi < CCTK_NumGroups(); ++gi) {
        const GHExt::GlobalData &globaldata = ghext->globaldata;
        if (globaldata.arraygroupdata.at(gi)) {
          // grid array
          enabled.at(gi) = globaldata.arraygroupdata.at(gi)->do_checkpoint;
        } else {
          // grid function
          const int patch = 0;
          const GHExt::PatchData &patchdata = ghext->patchdata.at(patch);
          const int level = 0;
          const GHExt::PatchData::LevelData &leveldata =
              patchdata.leveldata.at(level);
          assert(leveldata.groupdata.at(gi));
          enabled.at(gi) = leveldata.groupdata.at(gi)->do_checkpoint;
        }
      }
      return enabled;
    }();
    OutputSilo(cctkGH, checkpoint_group, checkpoint_dir, checkpoint_file);
#else
    // TODO: Check this at paramcheck
    CCTK_VERROR("CarpetX::checkpoint_method is set to \"silo\", but Silo is "
                "not enabled");
#endif

  } else {
    CCTK_ERROR("unknown value for paramater CarpetX::checkpoint_method");
  }
}

namespace {

// Trigger state for `IO::checkpoint_every_walltime_hours`.
//
// Every checkpoint trigger mechanism is independent: it consults only its own
// state, never checkpoints written by the other mechanisms.
//
// This is the run time (seconds since the start of this run) at which the
// walltime trigger last fired; 0 means it has not fired yet. It is advanced
// whenever the trigger fires, even if the resulting checkpoint is then skipped
// because one had already been written for this iteration.
int last_walltime_trigger_runtime = 0; // seconds

// The triggers that have fired since the last checkpoint that
// `CarpetX_Checkpoint` wrote. With subcycling, a checkpoint can only
// be written when all levels are at the same time. If a trigger fires
// at another iteration, then the checkpoint is written at the next
// iteration at which this is the case.
bool checkpoint_by_iteration_is_pending = false;
bool checkpoint_by_walltime_is_pending = false;

// Whether the walltime criterion `IO::checkpoint_every_walltime_hours` is met
// at run time `runtime` (seconds since the start of this run), advancing the
// trigger's state when it is.
//
// The criterion is anchored to the start of the run, not to the previous
// checkpoint: slot boundaries lie at run times N, 2N, 3N, ... for an interval
// of N seconds, and the trigger fires at the first evaluation point that falls
// into a later slot than the previous firing did. The long-term rate is thus
// exactly one checkpoint per N, with no drift accumulating from the delay
// between a boundary and the next evaluation point.
//
// When a single time step spans several slots, the state snaps to the current
// slot instead of advancing one slot at a time, so that the slots skipped over
// do not make the trigger fire again on the following time steps.
//
// Both callers are scheduled with `OPTIONS: meta`, so this runs once per
// iteration. It must be called on every process with the same `runtime`, since
// it mutates state and decides whether a collective operation happens.
bool CheckWalltimeTrigger(const int runtime) {
  DECLARE_CCTK_PARAMETERS;

  if (!(checkpoint_every_walltime_hours > 0))
    return false;
  // Round to whole seconds, the resolution of `CCTK_RunTime`, but keep the
  // interval positive so that the slot arithmetic below is well defined
  const int interval =
      std::max(int(lrint(checkpoint_every_walltime_hours * 3600)), 1);
  if (runtime / interval <= last_walltime_trigger_runtime / interval)
    return false;
  last_walltime_trigger_runtime = runtime;
  return true;
}

// Name the triggers that fired, for the log message
std::string DescribeTriggers(const char *const name1, const bool fired1,
                             const char *const name2, const bool fired2) {
  std::string description;
  if (fired1)
    description += name1;
  if (fired2) {
    if (!description.empty())
      description += ", ";
    description += name2;
  }
  return description;
}

} // namespace

extern "C" void CarpetX_CheckpointInitial(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  int runtime = CCTK_RunTime(); // seconds
  MPI_Bcast(&runtime, 1, MPI_INT, 0, MPI_COMM_WORLD);

  // Setting up initial conditions can take a long time, so the walltime
  // criterion is evaluated here as well and not only during the evolution
  const bool checkpoint_by_walltime = CheckWalltimeTrigger(runtime);

  if (checkpoint_ID || checkpoint_by_walltime) {
    CCTK_VINFO("Checkpointing initial conditions at iteration %d, time %f, run "
               "time %.2f h (triggered by %s)",
               cctk_iteration, double(cctk_time), double(runtime / 3600.0),
               DescribeTriggers("checkpoint_ID", checkpoint_ID,
                                "checkpoint_every_walltime_hours",
                                checkpoint_by_walltime)
                   .c_str());
    Checkpoint(cctkGH);
  }
}

extern "C" void CarpetX_Checkpoint(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  int runtime = CCTK_RunTime(); // seconds
  MPI_Bcast(&runtime, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if (checkpoint_every > 0 && cctk_iteration % checkpoint_every == 0)
    checkpoint_by_iteration_is_pending = true;
  if (CheckWalltimeTrigger(runtime))
    checkpoint_by_walltime_is_pending = true;

  // Without subcycling, the levels are always aligned
  if ((checkpoint_by_iteration_is_pending ||
       checkpoint_by_walltime_is_pending) &&
      levels_are_aligned()) {
    CCTK_VINFO("Checkpointing at iteration %d, time %f, run time %.2f h "
               "(triggered by %s)",
               cctk_iteration, double(cctk_time), double(runtime / 3600.0),
               DescribeTriggers("checkpoint_every",
                                checkpoint_by_iteration_is_pending,
                                "checkpoint_every_walltime_hours",
                                checkpoint_by_walltime_is_pending)
                   .c_str());
    checkpoint_by_iteration_is_pending = false;
    checkpoint_by_walltime_is_pending = false;
    Checkpoint(cctkGH);
  }
}

extern "C" void CarpetX_CheckpointTerminate(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTS;
  DECLARE_CCTK_PARAMETERS;

  if (checkpoint_on_terminate) {
    const int runtime = CCTK_RunTime(); // seconds
    CCTK_VINFO("Checkpointing before terminating at iteration %d, time %f, run "
               "time %.2f h",
               cctk_iteration, double(cctk_time), double(runtime / 3600.0));
    Checkpoint(cctkGH);
  }
}

} // namespace CarpetX
