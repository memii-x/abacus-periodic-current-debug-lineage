#include "endpoint_potential_diagnostics.h"
#include "source_base/matrix.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_io/module_parameter/input_parameter.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace ModuleRT
{
const char* endpoint_potential_scope_rejection(const Input_para& input,
    const int xc_type, const bool exact_exchange, const bool ultrasoft, const bool fixed_ions)
{
    std::string functional = input.dft_functional;
    std::transform(functional.begin(), functional.end(), functional.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (functional != "pbe" || xc_type != 2 || exact_exchange || ultrasoft)
    { return "Endpoint potential diagnostics require explicit PBE and norm-conserving pseudopotentials"; }
    if (input.basis_type != "lcao" || input.esolver_type != "tddft" || input.calculation != "md"
        || input.td_stype != 2 || input.device != "cpu" || input.precision != "double"
        || input.gint_precision != "double" || input.kpar != 1 || input.bndpar != 1
        || (input.nspin != 1 && input.nspin != 2))
    { return "Endpoint potential diagnostics require CPU fp64 LCAO sHG with one pool and nspin 1 or 2"; }
    if (!fixed_ions || input.mdp.md_type == "npt" || input.mdp.md_type == "msst" || input.socket_driver
        || input.mdp.md_restart || input.restart_load || input.init_wfc == "file"
        || input.init_chg != "atomic" || input.init_vecpot_file)
    { return "Endpoint potential diagnostics require fixed ions and atomic initialization without restart"; }
    if (!input.vl_in_h || !input.vh_in_h || !input.vion_in_h || input.dft_plus_u
        || input.deepks_scf || input.deepks_out_labels || input.deepks_out_unittest
        || input.deepks_out_base != "none" || input.rdmft || input.sc_mag_switch
        || input.imp_sol || input.efield_flag || input.gate_flag || input.rpa
        || input.ri_hartree_benchmark != "none" || input.assume_isolated != "none")
    { return "Endpoint potential diagnostics do not support altered or additional potential components"; }
    return nullptr;
}

void require_endpoint_potential_condition(const bool valid, const char* message)
{
    int rejected = !valid;
    Parallel_Reduce::reduce_max(rejected);
    if (rejected) { throw std::runtime_error(message); }
}

void prepare_endpoint_potential_output(std::ofstream& output, const std::string& path, const bool writer)
{
    int writers = writer;
    Parallel_Reduce::reduce_all(writers);
    require_endpoint_potential_condition(writers == 1, "Endpoint potential diagnostics require one world writer");
    bool success = true;
    if (writer)
    {
        try
        {
            output.open(path, std::ios::out | std::ios::trunc);
            output << "# Accepted local scalar potential update only; A_state is metadata, not a phase.\n"
                   << "step\titer\ttime_fs\tA_state_x_ha\tA_state_y_ha\tA_state_z_ha\tspin"
                   << "\tworld_max_abs_delta_V_Ry\tworld_max_abs_delta_HR_local_Ry\n";
            output.flush();
            success = output.good();
        }
        catch (...) { success = false; }
    }
    require_endpoint_potential_condition(success, "Cannot prepare endpoint potential diagnostics output");
}

namespace
{
template <typename TR>
hamilt::HContainer<double> make_scalar_scratch(const hamilt::HContainer<TR>& source)
{
    const std::vector<int> ijr = source.get_ijr_info();
    const Parallel_Orbitals* orbitals = source.get_paraV();
    if (orbitals != nullptr)
    {
        hamilt::HContainer<double> result(orbitals, nullptr, &ijr);
        if (source.is_gamma_only()) { result.fix_gamma(); }
        result.set_zero();
        return result;
    }
    const int atoms = static_cast<int>(source.get_sparse_ap().size());
    hamilt::HContainer<double> result(atoms);
    if (source.is_gamma_only()) { result.fix_gamma(); }
    for (int i = 0; i < source.size_atom_pairs(); ++i)
    {
        const auto& source_pair = source.get_atom_pair(i);
        const int atom_i = source_pair.get_atom_i();
        const int atom_j = source_pair.get_atom_j();
        hamilt::AtomPair<double> pair(atom_i, atom_j);
        const int columns = source_pair.get_col_size();
        const int rows = source_pair.get_row_size();
        pair.set_size(columns, rows);
        for (int r = 0; r < source_pair.get_R_size(); ++r)
        {
            const auto index = source_pair.get_R_index(r);
            pair.get_HR_values(index.x, index.y, index.z);
        }
        result.insert_pair(pair);
    }
    result.allocate(nullptr, true);
    return result;
}
}

template <typename TR>
std::vector<EndpointPotentialDelta> collect_endpoint_potential_delta(
    const ModuleBase::matrix& potential, const bool delta_exists, const int nspin, const int local_grid_count,
    const std::vector<hamilt::HContainer<TR>*>& layouts, const EndpointPotentialProjector projector)
{
    bool valid = delta_exists && (nspin == 1 || nspin == 2) && local_grid_count >= 0
        && layouts.size() == static_cast<size_t>(nspin) && projector != nullptr;
    if (local_grid_count > 0)
    { valid = valid && potential.nr == nspin && potential.nc == local_grid_count && potential.c != nullptr; }
    else { valid = valid && potential.nc == 0 && (potential.nr == 0 || potential.nr == nspin); }
    if (valid)
    {
        for (int spin = 0; spin < nspin; ++spin)
        {
            const auto* layout = layouts[spin];
            if (layout == nullptr || (layout->get_nnr() > 0 && layout->get_wrapper() == nullptr))
            { valid = false; break; }
            for (int point = 0; point < local_grid_count; ++point)
            { valid = valid && std::isfinite(potential(spin, point)); }
        }
    }
    require_endpoint_potential_condition(valid, "Invalid endpoint potential increment or spin layout");
    int minimum_spin = nspin;
    int maximum_spin = nspin;
    Parallel_Reduce::reduce_min(minimum_spin);
    Parallel_Reduce::reduce_max(maximum_spin);
    require_endpoint_potential_condition(minimum_spin == maximum_spin,
        "Endpoint potential spin count differs across ranks");

    std::vector<hamilt::HContainer<double>> scratch;
    std::vector<EndpointPotentialDelta> values;
    bool allocated = true;
    try
    {
        scratch.reserve(nspin);
        values.resize(nspin);
        for (int spin = 0; spin < nspin; ++spin)
        {
            scratch.push_back(make_scalar_scratch(*layouts[spin]));
            const auto& projected = scratch.back();
            allocated = allocated && projected.get_ijr_info() == layouts[spin]->get_ijr_info()
                && projected.get_nnr() == layouts[spin]->get_nnr();
            if (projected.get_nnr() > 0)
            {
                const void* scratch_buffer = projected.get_wrapper();
                const void* live_buffer = layouts[spin]->get_wrapper();
                allocated = allocated && scratch_buffer != live_buffer;
            }
        }
    }
    catch (...) { allocated = false; }
    require_endpoint_potential_condition(allocated, "Cannot allocate independent endpoint potential scratch");

    // Zero-grid ranks still call the collective projector with a safe dummy.
    const double zero = 0.0;
    for (int spin = 0; spin < nspin; ++spin)
    {
        const double* row = &zero;
        if (local_grid_count > 0) { row = &potential(spin, 0); }
        // Production Gint owns internal allocations before its world transfer.
        // A rank-local exception inside it is not recoverable by a later reduce.
        // The collective postcondition below applies only after normal return.
        projector(row, &scratch[spin]);
        double potential_max = 0.0;
        for (int point = 0; point < local_grid_count; ++point)
        {
            const double magnitude = std::abs(row[point]);
            potential_max = std::max(potential_max, magnitude);
        }
        double hr_max = 0.0;
        bool finite = true;
        for (size_t i = 0; i < scratch[spin].get_nnr(); ++i)
        {
            const double value = scratch[spin].get_wrapper()[i];
            finite = finite && std::isfinite(value);
            const double magnitude = std::abs(value);
            hr_max = std::max(hr_max, magnitude);
        }
        require_endpoint_potential_condition(finite, "Nonfinite endpoint potential projected increment");
        Parallel_Reduce::reduce_max(potential_max);
        Parallel_Reduce::reduce_max(hr_max);
        values[spin].spin = spin;
        values[spin].potential_max_ry = potential_max;
        values[spin].local_hr_max_ry = hr_max;
    }
    return values;
}

void write_endpoint_potential_delta(std::ostream* output, const EndpointPotentialFrame& frame,
    const std::vector<EndpointPotentialDelta>& values)
{
    int writers = output != nullptr;
    Parallel_Reduce::reduce_all(writers);
    require_endpoint_potential_condition(writers == 1, "Endpoint potential diagnostics require one world writer");
    bool valid = frame.step > 0 && frame.iteration > 0 && std::isfinite(frame.time_fs) && frame.time_fs > 0.0;
    for (int axis = 0; axis < 3; ++axis) { valid = valid && std::isfinite(frame.a_state_ha[axis]); }
    valid = valid && (values.size() == 1 || values.size() == 2);
    for (size_t spin = 0; spin < values.size(); ++spin)
    {
        valid = valid && values[spin].spin == static_cast<int>(spin)
            && std::isfinite(values[spin].potential_max_ry) && values[spin].potential_max_ry >= 0.0
            && std::isfinite(values[spin].local_hr_max_ry) && values[spin].local_hr_max_ry >= 0.0;
    }
    require_endpoint_potential_condition(valid, "Invalid endpoint potential diagnostic frame");
    bool success = true;
    if (output != nullptr)
    {
        try
        {
            *output << std::scientific << std::setprecision(17);
            for (const auto& value : values)
            {
                *output << frame.step << '\t' << frame.iteration << '\t' << frame.time_fs << '\t'
                    << frame.a_state_ha.x << '\t' << frame.a_state_ha.y << '\t' << frame.a_state_ha.z << '\t'
                    << value.spin << '\t' << value.potential_max_ry << '\t' << value.local_hr_max_ry << '\n';
            }
            output->flush();
            success = output->good();
        }
        catch (...) { success = false; }
    }
    require_endpoint_potential_condition(success, "Cannot write endpoint potential diagnostics output");
}

template std::vector<EndpointPotentialDelta> collect_endpoint_potential_delta<double>(
    const ModuleBase::matrix&, bool, int, int, const std::vector<hamilt::HContainer<double>*>&, EndpointPotentialProjector);
template std::vector<EndpointPotentialDelta> collect_endpoint_potential_delta<std::complex<double>>(
    const ModuleBase::matrix&, bool, int, int,
    const std::vector<hamilt::HContainer<std::complex<double>>*>&, EndpointPotentialProjector);
}
