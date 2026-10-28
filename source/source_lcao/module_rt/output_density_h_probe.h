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

// Copied into immutable construction settings. Every rank must supply the same
// flags. Required support rejects disabled or unsupported measurements before
// opening a diagnostics file; otherwise an unsupported probe stays inactive.
struct OutputDensityHProbeOptions
{
    bool measurement_enabled = false;
    bool write_diagnostics = false;
    bool require_supported = false;
};

// Opt-in, accepted-output-only local-PBE measurement. Does not modify production
// potential, HR/Hk, mixer, force_scc, or accepted history. All ranks participate.
class OutputDensityHProbe
{
  public:
    // Legacy diagnostic construction: measurement follows the INPUT diagnostic
    // flag, and its supported/unsupported header is always written by the root.
    OutputDensityHProbe(const Input_para& input, const UnitCell& cell, bool has_exx,
                        bool is_world_root, const std::string& output_directory);
    // Explicit measurement does not consult or mutate the INPUT diagnostic
    // flag. write_diagnostics=false never opens or validates an output file.
    OutputDensityHProbe(const Input_para& input, const UnitCell& cell, bool has_exx,
                        bool is_world_root, const std::string& output_directory,
                        const OutputDensityHProbeOptions& options);
    // Production collective construction: synchronize object allocation before
    // entering initialize(), whose support and I/O checks use collectives.
    static std::unique_ptr<OutputDensityHProbe> create_collective(
        const Input_para& input, const UnitCell& cell, bool has_exx,
        bool is_world_root, const std::string& output_directory,
        const OutputDensityHProbeOptions& options);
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
    explicit OutputDensityHProbe(const OutputDensityHProbeOptions& options);
    void initialize(const Input_para& input, const UnitCell& cell, bool has_exx,
                    bool is_world_root, const std::string& output_directory,
                    const char* disabled_reason);
    const bool measurement_enabled_;
    const bool write_diagnostics_;
    const bool require_supported_;
    // Eligibility assigned only during construction; no per-step workflow switch.
    bool supported_ = false;
    OutputDensityPotentialTrial trial_;
    std::ofstream output_;
};
}
#endif
