#include "time_dependent_folding_jet.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_base/matrix3.h"
#include "source_base/libm/libm.h"
#include "source_base/constants.h"

#include <climits>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;

bool finite(const Complex& value)
{
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

void validate_vector(const ModuleBase::Vector3<double>& vector)
{
    if (!std::isfinite(vector.x) || !std::isfinite(vector.y) || !std::isfinite(vector.z))
    {
        throw std::invalid_argument("Nonfinite time-dependent folding vector");
    }
}
}

template <typename T>
TimeDependentFoldingJet time_dependent_folding_jet(
    const std::array<const hamilt::HContainer<T>*, 3>& block_derivatives,
    const ModuleBase::Vector3<double>& k_direct, const ModuleBase::Matrix3& lattice,
    double lattice_scale, const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    int local_rows, int local_columns, int hk_type)
{
    if (local_rows < 0 || local_columns < 0 || (hk_type != 0 && hk_type != 1)
        || !std::isfinite(lattice_scale) || lattice_scale <= 0.0)
    {
        throw std::invalid_argument("Invalid time-dependent folding layout or lattice scale");
    }
    const std::size_t size = static_cast<std::size_t>(local_rows)*local_columns;
    if (size > INT_MAX/2)
    {
        throw std::invalid_argument("Time-dependent folding native index overflow");
    }
    validate_vector(k_direct);
    validate_vector(vector_potential);
    validate_vector(electric_field);
    validate_vector(field_derivative);
    const std::array<double,9> lattice_values = {{lattice.e11,lattice.e12,lattice.e13,
        lattice.e21,lattice.e22,lattice.e23,lattice.e31,lattice.e32,lattice.e33}};
    for (double value : lattice_values)
    {
        if (!std::isfinite(value))
        {
            throw std::invalid_argument("Nonfinite time-dependent folding lattice");
        }
    }
    for (const auto* matrix : block_derivatives)
    {
        if (matrix == nullptr || matrix->get_current_R() >= 0)
        {
            throw std::invalid_argument("Null or restricted-R time-dependent folding source");
        }
    }
    const auto& reference = *block_derivatives[0];
    for (const auto* matrix : block_derivatives)
    {
        if (matrix->get_paraV() != reference.get_paraV()
            || matrix->size_atom_pairs() != reference.size_atom_pairs()
            || matrix->is_gamma_only() != reference.is_gamma_only())
        {
            throw std::invalid_argument("Time-dependent folding topology or layout owner mismatch");
        }
        for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
        {
            const auto& primal = reference.get_atom_pair(ip);
            const auto* pair = matrix->find_pair(primal.get_atom_i(),primal.get_atom_j());
            if (pair == nullptr || pair->get_R_size() != primal.get_R_size()
                || pair->get_begin_row() != primal.get_begin_row()
                || pair->get_begin_col() != primal.get_begin_col()
                || pair->get_row_size() != primal.get_row_size()
                || pair->get_col_size() != primal.get_col_size()
                || pair->get_paraV() != matrix->get_paraV())
            {
                throw std::invalid_argument("Time-dependent folding block layout mismatch");
            }
            const int row_start = pair->get_begin_row();
            const int column_start = pair->get_begin_col();
            const int rows = pair->get_row_size();
            const int columns = pair->get_col_size();
            if (row_start < 0 || column_start < 0 || rows < 0 || columns < 0
                || row_start > local_rows || column_start > local_columns
                || rows > local_rows-row_start || columns > local_columns-column_start)
            {
                throw std::invalid_argument("Time-dependent folding block outside local extent");
            }
            for (int ir = 0; ir < primal.get_R_size(); ++ir)
            {
                const auto r = primal.get_R_index(ir);
                const int matching = pair->find_R(r);
                if (matching < 0)
                {
                    throw std::invalid_argument("Time-dependent folding translation mismatch");
                }
                const auto* values = pair->get_pointer(matching);
                const int count = rows*columns;
                if (count > 0 && values == nullptr)
                {
                    throw std::invalid_argument("Unallocated time-dependent folding block");
                }
                for (int j = 0; j < count; ++j)
                {
                    if (!finite(values[j]))
                    {
                        throw std::invalid_argument("Nonfinite time-dependent folding block");
                    }
                }
            }
        }
    }
    TimeDependentFoldingJet result;
    for (auto& matrix : result.total_derivatives)
    {
        matrix.resize(size);
    }
    result.fixed_phase_second_derivative.resize(size);
    result.phase_shift.resize(size);
    const int leading = hk_type == 0 ? local_columns : local_rows;
    const int binomial[3][3] = {{1,0,0},{1,1,0},{1,2,1}};
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& primal = reference.get_atom_pair(ip);
        if (primal.get_row_size() == 0 || primal.get_col_size() == 0)
        {
            continue;
        }
        for (int ir = 0; ir < primal.get_R_size(); ++ir)
        {
            const auto r = primal.get_R_index(ir);
            const ModuleBase::Vector3<double> direct(r.x,r.y,r.z);
            const ModuleBase::Vector3<double> cartesian = direct*lattice*lattice_scale;
            validate_vector(cartesian);
            const double argument_k = (k_direct*direct)*ModuleBase::TWO_PI;
            const double argument_a = vector_potential*cartesian;
            const double x = electric_field*cartesian;
            const double xd = field_derivative*cartesian;
            if (!std::isfinite(argument_k) || !std::isfinite(argument_a)
                || !std::isfinite(x) || !std::isfinite(xd))
            {
                throw std::invalid_argument("Time-dependent folding contraction overflow");
            }
            double sine = 0.0;
            double cosine = 0.0;
            ModuleBase::libm::sincos(argument_k,&sine,&cosine);
            const Complex kphase(cosine,sine);
            ModuleBase::libm::sincos(argument_a,&sine,&cosine);
            const Complex aphase(cosine,sine);
            const Complex phase = kphase*aphase;
            const std::array<Complex,3> phase_jet = {{phase,Complex(0.0,-x)*phase,Complex(-x*x,-xd)*phase}};
            const Complex shift = Complex(0.0,xd)*phase;
            for (const auto& value : phase_jet)
            {
                if (!finite(value))
                {
                    throw std::runtime_error("Time-dependent folding phase derivative overflow");
                }
            }
            for (int block_order = 0; block_order < 3; ++block_order)
            {
                const auto* pair = block_derivatives[block_order]->find_pair(primal.get_atom_i(),primal.get_atom_j());
                const int matching = pair->find_R(r);
                for (int order = block_order; order < 3; ++order)
                {
                    const Complex weight = static_cast<double>(binomial[order][block_order])*phase_jet[order-block_order];
                    auto* destination = result.total_derivatives[order].data();
                    pair->add_to_matrix(matching,destination,leading,weight,hk_type);
                }
                if (block_order == 2)
                {
                    auto* destination = result.fixed_phase_second_derivative.data();
                    pair->add_to_matrix(matching,destination,leading,phase,hk_type);
                }
            }
            auto* shift_destination = result.phase_shift.data();
            primal.add_to_matrix(ir,shift_destination,leading,shift,hk_type);
        }
    }
    for (const auto& matrix : result.total_derivatives)
    {
        for (const auto& value : matrix)
        {
            if (!finite(value))
            {
                throw std::runtime_error("Nonfinite total time-dependent folded derivative");
            }
        }
    }
    for (const auto* matrix : {&result.fixed_phase_second_derivative,&result.phase_shift})
    {
        for (const auto& value : *matrix)
        {
            if (!finite(value))
            {
                throw std::runtime_error("Nonfinite frozen-phase folded derivative");
            }
        }
    }
    return result;
}

template TimeDependentFoldingJet time_dependent_folding_jet<double>(
    const std::array<const hamilt::HContainer<double>*,3>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Matrix3&,double,const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&,const ModuleBase::Vector3<double>&,int,int,int);
template TimeDependentFoldingJet time_dependent_folding_jet<std::complex<double>>(
    const std::array<const hamilt::HContainer<std::complex<double>>*,3>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Matrix3&,double,const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&,const ModuleBase::Vector3<double>&,int,int,int);
}
