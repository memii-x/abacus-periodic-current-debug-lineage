#ifndef MODULE_RT_OUTPUT_DENSITY_H_PROBE_H
#define MODULE_RT_OUTPUT_DENSITY_H_PROBE_H

#include "output_density_h_closure.h"
#include <fstream>
#include <string>

class Input_para;
class UnitCell;
namespace hamilt { template <typename T> class HContainer; }
namespace ModuleGint { class GintInfo; }

namespace module_rt
{
// Opt-in, accepted-output-only local-PBE diagnostic. Does not modify production
// potential, HR/Hk, mixer, force_scc, or accepted history. All ranks participate.
class OutputDensityHProbe
{
  public:
    OutputDensityHProbe(const Input_para& input, const UnitCell& cell, bool has_exx,
                        bool is_world_root, const std::string& output_directory);
    void capture(const ModuleBase::matrix& potential, const ModuleGint::GintInfo* grid,
                 int step, int iteration);
    template <typename T>
    void record(const ModuleBase::matrix& output_potential, const hamilt::HContainer<T>& trial_h,
                const ModuleGint::GintInfo* grid, int step, int iteration, bool accepted);

  private:
    // Eligibility assigned only during construction; no per-step workflow switch.
    bool supported_ = false;
    OutputDensityPotentialTrial trial_;
    std::ofstream output_;
};
}
#endif
