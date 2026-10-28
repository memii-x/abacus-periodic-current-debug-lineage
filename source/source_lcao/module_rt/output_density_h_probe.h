#ifndef MODULE_RT_OUTPUT_DENSITY_H_PROBE_H
#define MODULE_RT_OUTPUT_DENSITY_H_PROBE_H

#include "output_density_h_closure.h"
#include <fstream>
#include <memory>
#include <string>

class Input_para;
class UnitCell;
namespace hamilt { template <typename T> class HContainer; }
namespace ModuleGint { class GintInfo; }

namespace module_rt
{
// A measured native NAO/R Frobenius residual, NOT a fixed-point error bound
// or an orthonormal-basis operator norm. delta_hr_ry owns independent local
// values/topology; its Parallel_Orbitals layout remains borrowed and must live
// longer than this result. Unavailable and moved-from results have no owner.
struct OutputDensityHResidual
{
    OutputDensityHResidual();
    ~OutputDensityHResidual();
    OutputDensityHResidual(OutputDensityHResidual&& other) noexcept;
    OutputDensityHResidual& operator=(OutputDensityHResidual&& other) noexcept;
    OutputDensityHResidual(const OutputDensityHResidual&) = delete;
    OutputDensityHResidual& operator=(const OutputDensityHResidual&) = delete;

    bool available = false;
    int step = -1;
    int iteration = 0;
    std::unique_ptr<hamilt::HContainer<double>> delta_hr_ry;
    double delta_hr_fro_ry = 0.0;
    double trial_hr_fro_ry = 0.0;
    double normalized_residual = 0.0;
};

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
    // Same single integration/write/reset as record(), with the independently
    // owned DeltaHR returned only after collective success. Disabled,
    // unsupported and unaccepted calls return unavailable without consuming
    // a captured trial. This does not certify a Hamiltonian error bound.
    template <typename T>
    OutputDensityHResidual record_with_result(
        const ModuleBase::matrix& output_potential, const hamilt::HContainer<T>& trial_h,
        const ModuleGint::GintInfo* grid, int step, int iteration, bool accepted);

  private:
    // Eligibility assigned only during construction; no per-step workflow switch.
    bool supported_ = false;
    OutputDensityPotentialTrial trial_;
    std::ofstream output_;
};
}
#endif
