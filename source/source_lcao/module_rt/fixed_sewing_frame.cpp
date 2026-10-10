#include "fixed_sewing_frame.h"
#include "source_cell/unitcell.h"

#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace
{
void validate_phases(const std::vector<std::complex<double>>& phases)
{
    for (const auto phase : phases)
    {
        if (!std::isfinite(phase.real()) || !std::isfinite(phase.imag())
            || std::abs(std::norm(phase)-1.0) > 1e-12)
        {
            throw std::invalid_argument("Fixed sewing frame requires finite unit phases");
        }
    }
}
}

namespace module_rt
{
bool uses_restored_rt_density(const bool kpoint_symmetry, const bool fixed_sewing_frame)
{
    return kpoint_symmetry || fixed_sewing_frame;
}

bool fixed_sewing_atoms_are_frozen(const UnitCell& cell)
{
    if (cell.ntype <= 0 || cell.nat <= 0 || cell.atoms == nullptr) { return false; }
    int atoms = 0;
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atom = cell.atoms[type];
        if (atom.na < 0 || atom.mbl.size() != static_cast<std::size_t>(atom.na)) { return false; }
        atoms += atom.na;
        for (const auto& mobility : atom.mbl)
        {
            if (mobility.x != 0 || mobility.y != 0 || mobility.z != 0) { return false; }
        }
    }
    return atoms == cell.nat;
}

FixedSewingStep make_fixed_sewing_step(const UnitCell& cell, const int basis_size,
    const int nspin, const ModuleBase::Vector3<double>& initial_a_ha,
    const ModuleBase::Vector3<double>& propagation_a_ha,
    const ModuleBase::Vector3<double>& endpoint_a_ha,
    const ModuleBase::Vector3<double>& propagation_e_ha,
    const ModuleBase::Vector3<double>& historical_e_ha)
{
    if (basis_size <= 0 || (nspin != 1 && nspin != 2) || cell.ntype <= 0
        || cell.atoms == nullptr || !std::isfinite(cell.lat0) || cell.lat0 <= 0.0)
    { throw std::invalid_argument("Invalid fixed sewing AO geometry or spin"); }
    for (const auto* field : {&initial_a_ha,&propagation_a_ha,&endpoint_a_ha,&propagation_e_ha,&historical_e_ha})
    {
        if (!std::isfinite(field->x) || !std::isfinite(field->y) || !std::isfinite(field->z))
        { throw std::invalid_argument("Nonfinite fixed sewing field"); }
    }
    FixedSewingStep result;
    result.initial_phases.resize(basis_size);
    result.propagation_phases.resize(basis_size);
    result.endpoint_phases.resize(basis_size);
    result.connection_ry.resize(basis_size);
    result.history_connection_ry.resize(basis_size);
    std::vector<bool> assigned(basis_size,false);
    int atom_count = 0;
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atom = cell.atoms[type];
        if (atom.na < 0 || atom.nw <= 0 || atom.taud.size() != static_cast<std::size_t>(atom.na)
            || atom.stapos_wf < 0)
        { throw std::invalid_argument("Invalid fixed sewing atom AO metadata"); }
        atom_count += atom.na;
        for (int center = 0; center < atom.na; ++center)
        {
            const auto position = atom.taud[center]*cell.latvec*cell.lat0;
            const double initial_phase = initial_a_ha.x*position.x+initial_a_ha.y*position.y+initial_a_ha.z*position.z;
            const double propagation_phase = propagation_a_ha.x*position.x+propagation_a_ha.y*position.y+propagation_a_ha.z*position.z;
            const double endpoint_phase = endpoint_a_ha.x*position.x+endpoint_a_ha.y*position.y+endpoint_a_ha.z*position.z;
            const double connection = 2.0*(propagation_e_ha.x*position.x+propagation_e_ha.y*position.y+propagation_e_ha.z*position.z);
            const double history_connection = 2.0*(historical_e_ha.x*position.x+historical_e_ha.y*position.y+historical_e_ha.z*position.z);
            if (!std::isfinite(initial_phase) || !std::isfinite(propagation_phase)
                || !std::isfinite(endpoint_phase) || !std::isfinite(connection) || !std::isfinite(history_connection))
            { throw std::invalid_argument("Nonfinite fixed sewing AO position"); }
            for (int orbital = 0; orbital < atom.nw; ++orbital)
            {
                const long index = static_cast<long>(atom.stapos_wf)+static_cast<long>(center)*atom.nw+orbital;
                if (index < 0 || index >= basis_size || assigned[index])
                { throw std::invalid_argument("Invalid or overlapping fixed sewing AO ordering"); }
                assigned[index] = true;
                result.initial_phases[index] = std::polar(1.0,initial_phase);
                result.propagation_phases[index] = std::polar(1.0,propagation_phase);
                result.endpoint_phases[index] = std::polar(1.0,endpoint_phase);
                result.connection_ry[index] = connection;
                result.history_connection_ry[index] = history_connection;
            }
        }
    }
    if (atom_count != cell.nat || std::find(assigned.begin(),assigned.end(),false) != assigned.end())
    { throw std::invalid_argument("Incomplete fixed sewing AO geometry"); }
    return result;
}

void fixed_sewing_frame_operators(
    const std::vector<std::complex<double>>& row_phases,
    const std::vector<std::complex<double>>& column_phases,
    const std::vector<double>& column_connection_ry,
    std::vector<std::complex<double>>& hamiltonian,
    std::vector<std::complex<double>>& overlap)
{
    validate_phases(row_phases);
    validate_phases(column_phases);
    const std::size_t rows = row_phases.size();
    const std::size_t columns = column_phases.size();
    if (column_connection_ry.size() != columns || hamiltonian.size() < rows*columns
        || overlap.size() < rows*columns || &hamiltonian == &overlap)
    {
        throw std::invalid_argument("Invalid fixed sewing frame operator tile");
    }
    for (const double connection : column_connection_ry)
    {
        if (!std::isfinite(connection))
        {
            throw std::invalid_argument("Nonfinite fixed sewing frame connection");
        }
    }
    for (std::size_t column = 0; column < columns; ++column)
    {
        for (std::size_t row = 0; row < rows; ++row)
        {
            const std::size_t index = row+column*rows;
            const auto phase = std::conj(row_phases[row])*column_phases[column];
            overlap[index] *= phase;
            hamiltonian[index] = hamiltonian[index]*phase
                                 - overlap[index]*column_connection_ry[column];
        }
    }
}

void fixed_sewing_frame_coefficients(
    const std::vector<std::complex<double>>& row_phases,
    const int local_band_count,
    const SewingFrameDirection direction,
    std::vector<std::complex<double>>& coefficients)
{
    validate_phases(row_phases);
    if (local_band_count < 0
        || coefficients.size() < row_phases.size()*static_cast<std::size_t>(local_band_count)
        || (direction != SewingFrameDirection::ToFixed && direction != SewingFrameDirection::ToPhysical))
    {
        throw std::invalid_argument("Invalid fixed sewing frame coefficient tile");
    }
    for (int band = 0; band < local_band_count; ++band)
    {
        for (std::size_t row = 0; row < row_phases.size(); ++row)
        {
            const auto phase = direction == SewingFrameDirection::ToFixed
                                   ? std::conj(row_phases[row]) : row_phases[row];
            coefficients[row+band*row_phases.size()] *= phase;
        }
    }
}
}
