#include "fixed_sewing_frame.h"
#include "source_cell/unitcell.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_reduce.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"

#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>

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

SewingOperatorResidual measure_sewing_operator_covariance(
    const std::vector<std::complex<double>>& representative_h,
    const std::vector<std::complex<double>>& representative_s,
    const std::vector<std::complex<double>>& member_h,
    const std::vector<std::complex<double>>& member_s,
    const std::vector<std::complex<double>>& sewing,
    const std::vector<std::complex<double>>& connection_ry,
    const Parallel_2D& layout)
{
    using Complex = std::complex<double>;
    const int n = layout.get_global_row_size();
    const std::size_t count = layout.get_local_size();
    const std::vector<Complex>* inputs[] = {&representative_h,&representative_s,
        &member_h,&member_s,&sewing,&connection_ry};
    int invalid = n <= 0 || n != layout.get_global_col_size();
    for (const auto* input : inputs)
    {
        if (input->size() < count) { invalid = 1; continue; }
        for (std::size_t i = 0; i < count; ++i)
        {
            if (!std::isfinite((*input)[i].real()) || !std::isfinite((*input)[i].imag()))
            { invalid = 1; }
        }
    }
#ifdef __MPI
    int any_invalid = 0;
    Parallel_Reduce::reduce_comm(&invalid,&any_invalid,1,MPI_MAX,layout.comm());
    invalid = any_invalid;
#endif
    if (invalid) { throw std::invalid_argument("Invalid sewing covariance operator tile"); }

    // Padding permits a valid ScaLAPACK address on empty AO tiles; no input
    // storage is changed, and no global AO gather or MPI-rank indexing is used.
    const std::size_t storage = std::max<std::size_t>(count,1);
    const auto padded = [count,storage](const std::vector<Complex>& input) {
        std::vector<Complex> result(storage,Complex(0));
        std::copy_n(input.begin(),count,result.begin());
        return result;
    };
    const auto m = padded(sewing);
    const auto product = [&layout,n,storage](const char left_operation,
        const char right_operation,
        const std::vector<Complex>& left, const std::vector<Complex>& right) {
        std::vector<Complex> result(storage,Complex(0));
        const Complex one(1.0,0.0);
        const Complex zero(0.0,0.0);
#ifdef __MPI
        const int first = 1;
        ScalapackConnector::gemm(left_operation,right_operation,n,n,n,one,
            left.data(),first,first,layout.desc,right.data(),first,first,layout.desc,
            zero,result.data(),first,first,layout.desc);
#else
        BlasConnector::gemm_cm(left_operation,right_operation,n,n,n,one,
            left.data(),n,right.data(),n,zero,result.data(),n);
#endif
        return result;
    };
    const auto h_member = padded(member_h);
    const auto s_member = padded(member_s);
    const auto s_rep = padded(representative_s);
    const auto k = padded(connection_ry);
    const auto hm = product('N','C',h_member,m);
    const auto sm = product('N','C',s_member,m);
    const auto transformed_h = product('N','N',m,hm);
    const auto transformed_s = product('N','N',m,sm);
    const auto sk = product('N','N',s_rep,k);
    const auto gram = product('C','N',m,m);
    int nonfinite = 0;
    const std::vector<Complex>* products[] = {&transformed_h,&transformed_s,&sk,&gram};
    for (const auto* matrix : products)
    {
        for (std::size_t i = 0; i < count; ++i)
        {
            if (!std::isfinite((*matrix)[i].real()) || !std::isfinite((*matrix)[i].imag()))
            { nonfinite = 1; }
        }
    }
#ifdef __MPI
    int any_nonfinite = 0;
    Parallel_Reduce::reduce_comm(&nonfinite,&any_nonfinite,1,MPI_MAX,layout.comm());
    nonfinite = any_nonfinite;
#endif
    if (nonfinite) { throw std::invalid_argument("Nonfinite sewing covariance product"); }
    double maxima[3] = {};
    double norms[4] = {};
    for (int column = 0; column < layout.get_col_size(); ++column)
    {
        for (int row = 0; row < layout.get_row_size(); ++row)
        {
            const int index = row+column*layout.get_row_size();
            const Complex ds = transformed_s[index]-representative_s[index];
            const Complex dh = transformed_h[index]+sk[index]-representative_h[index];
            const bool diagonal = layout.local2global_row(row)==layout.local2global_col(column);
            const Complex identity = diagonal ? Complex(1) : Complex(0);
            maxima[0] = std::max(maxima[0],std::abs(ds));
            maxima[1] = std::max(maxima[1],std::abs(dh));
            maxima[2] = std::max(maxima[2],std::abs(gram[index]-identity));
            norms[0] += std::norm(ds);
            norms[1] += std::norm(representative_s[index]);
            norms[2] += std::norm(dh);
            norms[3] += std::norm(representative_h[index]);
        }
    }
#ifdef __MPI
    double global_maxima[3] = {};
    double global_norms[4] = {};
    Parallel_Reduce::reduce_comm(maxima,global_maxima,3,MPI_MAX,layout.comm());
    Parallel_Reduce::reduce_comm(norms,global_norms,4,MPI_SUM,layout.comm());
    std::copy_n(global_maxima,3,maxima);
    std::copy_n(global_norms,4,norms);
#endif
    for (const double value : maxima)
    {
        if (!std::isfinite(value)) { throw std::invalid_argument("Nonfinite sewing covariance residual"); }
    }
    for (const double value : norms)
    {
        if (!std::isfinite(value)) { throw std::invalid_argument("Nonfinite sewing covariance norm"); }
    }
    const auto relative = [](const double error, const double reference) {
        if (reference > 0.0) { return std::sqrt(error/reference); }
        return error == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
    };
    SewingOperatorResidual result;
    result.overlap_max = maxima[0];
    result.overlap_frobenius = std::sqrt(norms[0]);
    result.overlap_relative = relative(norms[0],norms[1]);
    result.generator_max = maxima[1];
    result.generator_frobenius = std::sqrt(norms[2]);
    result.generator_relative = relative(norms[2],norms[3]);
    result.unitary_max = maxima[2];
    return result;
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
    if (basis_size <= 0 || (nspin != 1 && nspin != 2 && nspin != 4) || cell.ntype <= 0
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
    const int npol = nspin == 4 ? 2 : 1;
    for (int type = 0; type < cell.ntype; ++type)
    {
        const auto& atom = cell.atoms[type];
        if (atom.na < 0 || atom.nw <= 0 || atom.taud.size() != static_cast<std::size_t>(atom.na)
            || atom.stapos_wf < 0)
        { throw std::invalid_argument("Invalid fixed sewing atom AO metadata"); }
        atom_count += atom.na;
        const long long rows_per_atom = static_cast<long long>(atom.nw) * npol;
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
            for (long long row = 0; row < rows_per_atom; ++row)
            {
                const long long index = atom.stapos_wf + center * rows_per_atom + row;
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

std::vector<std::complex<double>> make_center_sewing_connection(
    const UnitCell& cell, const Parallel_2D& layout, const int nspin,
    const int operation, const ModuleBase::Vector3<double>& e)
{
    std::vector<std::complex<double>> result(layout.get_local_size(),0.0);
    int invalid = operation < 0 || operation >= cell.symm.nrotk
        || cell.symm.nrotk > 48 || layout.get_global_row_size()!=layout.get_global_col_size()
        || cell.st.iat2it == nullptr || cell.st.iat2ia == nullptr;
    try
    {
        if (invalid) { throw std::invalid_argument("Invalid sewing connection geometry"); }
        const ModuleBase::Vector3<double> zero;
        const int basis = layout.get_global_row_size();
        const auto frame = make_fixed_sewing_step(cell,basis,nspin,zero,zero,zero,e,e);
        for (int atom=0; atom<cell.nat; ++atom)
        {
            const int mapped = cell.symm.get_rotated_atom(operation,atom);
            if (mapped<0 || mapped>=cell.nat) { throw std::invalid_argument("Invalid sewing connection atom map"); }
            const int type = cell.st.iat2it[atom];
            const int center = cell.st.iat2ia[atom];
            const int target_type = cell.st.iat2it[mapped];
            const int target_center = cell.st.iat2ia[mapped];
            if (type<0 || type>=cell.ntype || target_type!=type || center<0 || center>=cell.atoms[type].na
                || target_center<0 || target_center>=cell.atoms[type].na)
            { throw std::invalid_argument("Invalid sewing connection atom ownership"); }
            const auto& species = cell.atoms[type];
            const int npol = nspin == 4 ? 2 : 1;
            const int rows_per_atom = species.nw * npol;
            const int first = species.stapos_wf + center * rows_per_atom;
            const int target = species.stapos_wf + target_center * rows_per_atom;
            const double difference = frame.connection_ry[target]-frame.connection_ry[first];
            for (int orbital = 0; orbital < rows_per_atom; ++orbital)
            {
                const int ao = target+orbital;
                if (layout.in_this_processor(ao,ao))
                {
                    const int local = layout.global2local_row(ao)+layout.global2local_col(ao)*layout.get_row_size();
                    result[local]=difference;
                }
            }
        }
    }
    catch (const std::invalid_argument&) { invalid = 1; }
#ifdef __MPI
    int any_invalid = 0;
    Parallel_Reduce::reduce_comm(&invalid,&any_invalid,1,MPI_MAX,layout.comm());
    invalid = any_invalid;
#endif
    if (invalid) { throw std::invalid_argument("Invalid center sewing connection"); }
#ifdef __MPI
    const double field[3] = {e.x,e.y,e.z};
    double minimum_field[3] = {};
    double maximum_field[3] = {};
    int minimum_operation = 0;
    int maximum_operation = 0;
    Parallel_Reduce::reduce_comm(field,minimum_field,3,MPI_MIN,layout.comm());
    Parallel_Reduce::reduce_comm(field,maximum_field,3,MPI_MAX,layout.comm());
    Parallel_Reduce::reduce_comm(&operation,&minimum_operation,1,MPI_MIN,layout.comm());
    Parallel_Reduce::reduce_comm(&operation,&maximum_operation,1,MPI_MAX,layout.comm());
    invalid = minimum_operation!=maximum_operation;
    for (int i=0; i<3; ++i) { invalid |= minimum_field[i]!=maximum_field[i]; }
    if (invalid) { throw std::invalid_argument("Rank-inconsistent center sewing connection"); }
#endif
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
