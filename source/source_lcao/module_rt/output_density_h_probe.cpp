#include "output_density_h_probe.h"
#include "accepted_curvature_error.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <memory>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
const char* unsupported_reason(const Input_para& input, const UnitCell& cell, bool has_exx)
{
    if (input.device != "cpu" || input.precision != "double" || input.gint_precision != "double")
    {
        return "requires CPU and consistently fp64 grid integration";
    }
    if (input.nspin != 1 || input.lspinorb || input.noncolin || input.td_stype != 2
        || input.kpar != 1 || input.bndpar != 1)
    {
        return "requires nspin=1, sHG, kpar=1 and bndpar=1";
    }
    if (has_exx || input.ml_exx || input.dft_plus_u || input.dft_plus_dmft || input.deepks_scf
        || input.imp_sol || input.sc_mag_switch || !input.vl_in_h || !input.vh_in_h
        || !input.xc_exch_ext.empty() || !input.xc_corr_ext.empty())
    {
        return "density-dependent Hamiltonian extensions are outside the local-PBE probe";
    }
    const std::vector<int> pbe_ids = {XC_GGA_X_PBE, XC_GGA_C_PBE};
    if (XC_Functional::get_func_type() != 2 || XC_Functional::get_ked_flag()
        || XC_Functional::get_func_id() != pbe_ids)
    {
        return "requires the resolved PBE functional";
    }
    if (cell.cell_parameter_updated || input.mdp.md_type == "npt" || input.mdp.md_type == "msst")
    {
        return "requires a fixed cell";
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atom = cell.atoms[type];
        if (atom.ncpp.tvanp) { return "requires norm-conserving pseudopotentials"; }
        if (atom.mbl.size() != static_cast<std::size_t>(atom.na)) { return "missing ionic mobility data"; }
        for (int i = 0; i < atom.na; ++i)
        {
            const auto& move = atom.mbl[i];
            if (move.x || move.y || move.z) { return "requires fixed ions"; }
        }
    }
    return nullptr;
}

void require_collectively(int failed, const std::string& message)
{
    Parallel_Reduce::reduce_max(failed);
    if (failed) { throw std::runtime_error(message); }
}

void require_same_stamp(int step, int iteration)
{
    int min_step = step;
    int max_step = step;
    int min_iteration = iteration;
    int max_iteration = iteration;
    Parallel_Reduce::reduce_min(min_step);
    Parallel_Reduce::reduce_max(max_step);
    Parallel_Reduce::reduce_min(min_iteration);
    Parallel_Reduce::reduce_max(max_iteration);
    if (min_step != max_step || min_iteration != max_iteration)
    {
        throw std::runtime_error("Output-density H probe chronology differs across ranks");
    }
}

int checked_grid_size(const ModuleGint::GintInfo* grid)
{
    if (!grid || grid->use_gpu() || grid->get_nspin() != 1
        || grid->get_exec_precision() != ModuleGint::GintPrecision::fp64)
    {
        throw std::invalid_argument("Output-density H probe grid context is not CPU fp64 nspin=1");
    }
    if (&ModuleGint::Gint::get_gint_info() != grid)
    {
        throw std::invalid_argument("Output-density H probe grid context differs from production");
    }
    if (!grid->get_ucell() || grid->get_ucell()->cell_parameter_updated)
    {
        throw std::invalid_argument("Output-density H probe cell changed");
    }
    return grid->get_local_mgrid_num();
}

template <typename T>
std::unique_ptr<hamilt::HContainer<double>> independent_real_hr(const hamilt::HContainer<T>& reference)
{
    if (!reference.get_paraV()) { throw std::invalid_argument("Output-density H probe needs an orbital layout"); }
    std::unique_ptr<hamilt::HContainer<double>> delta(new hamilt::HContainer<double>(reference.get_paraV()));
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& pair = reference.get_atom_pair(ip);
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto translation = pair.get_R_index(ir);
            const hamilt::AtomPair<double> real_pair(pair.get_atom_i(), pair.get_atom_j(), translation,
                                                   reference.get_paraV());
            delta->insert_pair(real_pair);
        }
    }
    if (reference.is_gamma_only()) { delta->fix_gamma(); }
    delta->allocate(nullptr, true);
    return delta;
}
}

OutputDensityHResidual::OutputDensityHResidual() = default;
OutputDensityHResidual::~OutputDensityHResidual() = default;

OutputDensityHResidual::OutputDensityHResidual(OutputDensityHResidual&& other) noexcept
{
    *this = std::move(other);
}

OutputDensityHResidual& OutputDensityHResidual::operator=(OutputDensityHResidual&& other) noexcept
{
    if (this != &other)
    {
        available = other.available;
        step = other.step;
        iteration = other.iteration;
        delta_hr_ry = std::move(other.delta_hr_ry);
        delta_hr_fro_ry = other.delta_hr_fro_ry;
        trial_hr_fro_ry = other.trial_hr_fro_ry;
        normalized_residual = other.normalized_residual;
        other.available = false;
        other.step = -1;
        other.iteration = 0;
        other.delta_hr_fro_ry = 0.0;
        other.trial_hr_fro_ry = 0.0;
        other.normalized_residual = 0.0;
    }
    return *this;
}

OutputDensityHProbe::OutputDensityHProbe(const Input_para& input, const UnitCell& cell, bool has_exx,
                                       bool is_world_root, const std::string& output_directory)
    : measurement_enabled_(input.td_h_closure_diagnostics), write_diagnostics_(true), require_supported_(false)
{
    initialize(input, cell, has_exx, is_world_root, output_directory, "diagnostic disabled");
}

OutputDensityHProbe::OutputDensityHProbe(const Input_para& input, const UnitCell& cell, bool has_exx,
                                       bool is_world_root, const std::string& output_directory,
                                       const OutputDensityHProbeOptions& options)
    : measurement_enabled_(options.measurement_enabled), write_diagnostics_(options.write_diagnostics),
      require_supported_(options.require_supported)
{
    initialize(input, cell, has_exx, is_world_root, output_directory, "measurement disabled");
}

OutputDensityHProbe::OutputDensityHProbe(const OutputDensityHProbeOptions& options)
    : measurement_enabled_(options.measurement_enabled), write_diagnostics_(options.write_diagnostics),
      require_supported_(options.require_supported)
{
}

std::unique_ptr<OutputDensityHProbe> OutputDensityHProbe::create_collective(
    const Input_para& input, const UnitCell& cell, const bool has_exx,
    const bool is_world_root, const std::string& output_directory,
    const OutputDensityHProbeOptions& options)
{
    std::unique_ptr<OutputDensityHProbe> result;
    int failed = 0;
    try { result.reset(new OutputDensityHProbe(options)); }
    catch (...) { failed = 1; }
    require_collectively(failed, "Cannot allocate the output-density H probe");
    result->initialize(input, cell, has_exx, is_world_root, output_directory, "measurement disabled");
    return result;
}

void OutputDensityHProbe::initialize(const Input_para& input, const UnitCell& cell, bool has_exx,
                                    bool is_world_root, const std::string& output_directory,
                                    const char* disabled_reason)
{
    int settings = 0;
    if (measurement_enabled_) { settings |= 1; }
    if (write_diagnostics_) { settings |= 2; }
    if (require_supported_) { settings |= 4; }
    int low_settings = settings;
    int high_settings = settings;
    Parallel_Reduce::reduce_min(low_settings);
    Parallel_Reduce::reduce_max(high_settings);
    if (low_settings != high_settings)
    {
        throw std::runtime_error("Output-density H probe construction settings differ across ranks");
    }
    const char* reason = disabled_reason;
    int failed = 0;
    try
    {
        if (measurement_enabled_) { reason = unsupported_reason(input, cell, has_exx); }
    }
    catch (...) { failed = 1; }
    require_collectively(failed, "Cannot evaluate output-density H probe support");
    supported_ = reason == nullptr;
    // Eligibility is immutable; all ranks must agree before any later Gint call.
    int low = supported_;
    int high = supported_;
    Parallel_Reduce::reduce_min(low);
    Parallel_Reduce::reduce_max(high);
    if (low != high) { throw std::runtime_error("Output-density H probe support differs across ranks"); }
    if (require_supported_ && !supported_)
    {
        const std::string message = std::string("Required output-density H measurement is unavailable: ") + reason;
        throw std::runtime_error(message);
    }
    if (!write_diagnostics_) { return; }
    failed = 0;
    try
    {
        if (is_world_root)
        {
            const auto mode = std::ios::out | (input.mdp.md_restart ? std::ios::app : std::ios::trunc);
            output_.open(output_directory + "td_output_h_closure.tsv", mode);
            const bool write_header = output_.tellp() == std::streampos(0);
            if (!supported_)
            {
                output_ << "# unsupported: " << reason << '\n';
            }
            else
            {
                output_ << "# density-converged candidates; compensation acceptance is recorded separately\n"
                        << "# DeltaHR=integral(phi*(Vout-Vtrial)*phi); native Ry/NAO/R Frobenius norm\n"
                        << "# not a fixed-point error bound or an orthonormal-basis operator norm\n";
                if (write_header)
                {
                    output_ << "step\titer\tdelta_hr_fro_ry\ttrial_hr_fro_ry\tnormalized_residual\n";
                }
            }
            output_.flush();
            failed = !output_;
        }
    }
    catch (...) { failed = 1; }
    require_collectively(failed, "Cannot open td_output_h_closure.tsv");
}

void OutputDensityHProbe::capture(const ModuleBase::matrix& potential, const ModuleGint::GintInfo* grid,
                                 int step, int iteration)
{
    if (!supported_) { return; }
    require_same_stamp(step, iteration);
    int failed = 0;
    try
    {
        const int local_size = checked_grid_size(grid);
        trial_.capture(potential, local_size, step, iteration);
    }
    catch (const std::exception&) { failed = 1; }
    Parallel_Reduce::reduce_max(failed);
    if (failed)
    {
        // A local capture may already have succeeded on another rank. Do not
        // permit record() to consume a mixture of old and new same-key trials
        // if a future caller catches this error and continues.
        trial_.reset();
        throw std::runtime_error("Cannot capture output-density H probe trial potential on one or more ranks");
    }
}

template <typename T>
void OutputDensityHProbe::record(const ModuleBase::matrix& output_potential, const hamilt::HContainer<T>& trial_h,
                                const ModuleGint::GintInfo* grid, int step, int iteration, bool accepted)
{
    (void)record_with_result(output_potential, trial_h, grid, step, iteration, accepted);
}

template <typename T>
OutputDensityHResidual OutputDensityHProbe::record_with_result(
    const ModuleBase::matrix& output_potential, const hamilt::HContainer<T>& trial_h,
    const ModuleGint::GintInfo* grid, int step, int iteration, bool accepted)
{
    OutputDensityHResidual result;
    if (!supported_) { return result; }
    int low = accepted;
    int high = accepted;
    Parallel_Reduce::reduce_min(low);
    Parallel_Reduce::reduce_max(high);
    if (low != high) { throw std::runtime_error("Output-density H acceptance differs across ranks"); }
    if (!accepted) { return result; }
    require_same_stamp(step, iteration);
    int failed = 0;
    std::vector<double> delta_v;
    std::unique_ptr<hamilt::HContainer<double>> delta_h;
    HContainerL2Terms terms;
    try
    {
        const int local_size = checked_grid_size(grid);
        delta_v = trial_.difference(output_potential, local_size, step, iteration);
        terms = local_hcontainer_l2_terms(trial_h, trial_h);
        delta_h = independent_real_hr(trial_h);
    }
    catch (const std::exception&) { failed = 1; }
    require_collectively(failed, "Cannot prepare independent output-density H integration on one or more ranks");

    // Empty local grids still participate in the integrator's matrix transfer.
    // No production HR cache, vnew or Gint context is changed here.
    const double empty_grid_value = 0.0;
    const double* potential_data = delta_v.empty() ? &empty_grid_value : delta_v.data();
    ModuleGint::cal_gint_vl(potential_data, delta_h.get());
    try
    {
        const auto delta_terms = local_hcontainer_l2_terms(*delta_h, *delta_h);
        terms.squared_difference = delta_terms.squared_reference;
    }
    catch (const std::exception&) { failed = 1; }
    require_collectively(failed, "Nonfinite independent output-density H integral on one or more ranks");
    Parallel_Reduce::reduce_all(terms.squared_difference);
    Parallel_Reduce::reduce_all(terms.squared_reference);
    const double difference = std::sqrt(terms.squared_difference);
    const double reference = std::sqrt(terms.squared_reference);
    const double residual = difference / std::max(1.0, reference);
    if (!std::isfinite(difference) || !std::isfinite(reference) || !std::isfinite(residual))
    {
        throw std::overflow_error("Output-density H probe global norm overflow");
    }
    if (write_diagnostics_)
    {
        try
        {
            if (output_.is_open())
            {
                output_ << std::setprecision(17) << step << '\t' << iteration << '\t' << difference
                        << '\t' << reference << '\t' << residual << '\n';
                output_.flush();
                failed = !output_;
            }
        }
        catch (...) { failed = 1; }
        require_collectively(failed, "Cannot write td_output_h_closure.tsv");
    }
    trial_.reset();
    result.available = true;
    result.step = step;
    result.iteration = iteration;
    result.delta_hr_ry = std::move(delta_h);
    result.delta_hr_fro_ry = difference;
    result.trial_hr_fro_ry = reference;
    result.normalized_residual = residual;
    return result;
}

template void OutputDensityHProbe::record(const ModuleBase::matrix&, const hamilt::HContainer<double>&,
                                         const ModuleGint::GintInfo*, int, int, bool);
template void OutputDensityHProbe::record(const ModuleBase::matrix&,
                                         const hamilt::HContainer<std::complex<double>>&,
                                         const ModuleGint::GintInfo*, int, int, bool);
template OutputDensityHResidual OutputDensityHProbe::record_with_result(
    const ModuleBase::matrix&, const hamilt::HContainer<double>&,
    const ModuleGint::GintInfo*, int, int, bool);
template OutputDensityHResidual OutputDensityHProbe::record_with_result(
    const ModuleBase::matrix&, const hamilt::HContainer<std::complex<double>>&,
    const ModuleGint::GintInfo*, int, int, bool);
}
