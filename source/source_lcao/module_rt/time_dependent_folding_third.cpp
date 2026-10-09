#include "time_dependent_folding_third.h"
#include "time_dependent_folding_jet.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/matrix3.h"

#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;

bool finite(const Complex& x)
{
    return std::isfinite(x.real()) && std::isfinite(x.imag());
}

void finite_vector(const ModuleBase::Vector3<double>& x)
{
    if (!std::isfinite(x.x) || !std::isfinite(x.y) || !std::isfinite(x.z))
    {
        throw std::invalid_argument("Nonfinite third-folding field vector");
    }
}

template <typename T>
const hamilt::AtomPair<T>* matching_pair(const hamilt::HContainer<T>& container, int atom_i, int atom_j)
{
    for (int ip = 0; ip < container.size_atom_pairs(); ++ip)
    {
        const auto& pair = container.get_atom_pair(ip);
        if (pair.get_atom_i() == atom_i && pair.get_atom_j() == atom_j)
        {
            return &pair;
        }
    }
    return nullptr;
}
}

template <typename T>
ThirdTimeDependentFoldingJet time_dependent_folding_third(
    const std::array<const hamilt::HContainer<T>*, 4>& blocks,
    const ModuleBase::Vector3<double>& k_direct, const ModuleBase::Matrix3& lattice,
    double lattice_scale, const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows, int local_columns, int hk_type)
{
    if (blocks[3] == nullptr || !std::isfinite(lattice_scale) || lattice_scale <= 0.0)
    {
        throw std::invalid_argument("Invalid third-folding input");
    }
    finite_vector(field_second_derivative);
    const std::array<const hamilt::HContainer<T>*,3> lower = {{blocks[0],blocks[1],blocks[2]}};
    // Reuse all established validation and phase conventions for orders 0..2.
    time_dependent_folding_jet(lower,k_direct,lattice,lattice_scale,vector_potential,
        electric_field,field_derivative,local_rows,local_columns,hk_type);
    const auto& reference = *blocks[0];
    if (blocks[3]->get_paraV() != reference.get_paraV()
        || blocks[3]->size_atom_pairs() != reference.size_atom_pairs()
        || blocks[3]->is_gamma_only() != reference.is_gamma_only())
    {
        throw std::invalid_argument("Third-folding topology mismatch");
    }
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& primal = reference.get_atom_pair(ip);
        const auto* pair = matching_pair(*blocks[3],primal.get_atom_i(),primal.get_atom_j());
        if (pair == nullptr || pair->get_paraV() != blocks[3]->get_paraV()
            || pair->get_R_size() != primal.get_R_size()
            || pair->get_row_size() != primal.get_row_size()
            || pair->get_col_size() != primal.get_col_size()
            || pair->get_begin_row() != primal.get_begin_row()
            || pair->get_begin_col() != primal.get_begin_col())
        {
            throw std::invalid_argument("Third-folding block layout mismatch");
        }
        for (int ir = 0; ir < primal.get_R_size(); ++ir)
        {
            const int matching = pair->find_R(primal.get_R_index(ir));
            if (matching < 0)
            {
                throw std::invalid_argument("Third-folding translation mismatch");
            }
            const int count = pair->get_row_size()*pair->get_col_size();
            const auto* values = pair->get_pointer(matching);
            if (count > 0 && values == nullptr)
            {
                throw std::invalid_argument("Unallocated third-folding block");
            }
            for (int j = 0; j < count; ++j)
            {
                if (!finite(Complex(values[j])))
                {
                    throw std::invalid_argument("Nonfinite third-folding block");
                }
            }
        }
    }
    const int leading = hk_type == 0 ? local_columns : local_rows;
    if (local_rows < 0 || local_columns < 0 || (hk_type != 0 && hk_type != 1))
    {
        throw std::invalid_argument("Invalid third-folding local layout");
    }
    ThirdTimeDependentFoldingJet result;
    result.third_derivative.assign(static_cast<std::size_t>(local_rows)*local_columns,Complex(0.0,0.0));
    const int binomial[4] = {1,3,3,1};
    for (int ip = 0; ip < reference.size_atom_pairs(); ++ip)
    {
        const auto& primal = reference.get_atom_pair(ip);
        const int rows = primal.get_row_size();
        const int columns = primal.get_col_size();
        if (primal.get_begin_row() < 0 || primal.get_begin_col() < 0
            || primal.get_begin_row() > local_rows || primal.get_begin_col() > local_columns
            || rows > local_rows-primal.get_begin_row() || columns > local_columns-primal.get_begin_col())
        {
            throw std::invalid_argument("Third-folding block outside local extent");
        }
        for (int ir = 0; ir < primal.get_R_size(); ++ir)
        {
            const auto r = primal.get_R_index(ir);
            const ModuleBase::Vector3<double> direct(r.x,r.y,r.z);
            const auto cartesian = direct*lattice*lattice_scale;
            const double x = electric_field*cartesian;
            const double xd = field_derivative*cartesian;
            const double xdd = field_second_derivative*cartesian;
            const double argument = (k_direct*direct)*ModuleBase::TWO_PI
                + vector_potential*cartesian;
            if (!std::isfinite(x) || !std::isfinite(xd) || !std::isfinite(xdd)
                || !std::isfinite(argument))
            {
                throw std::invalid_argument("Third-folding phase overflow");
            }
            double sine = 0.0, cosine = 0.0;
            ModuleBase::libm::sincos(argument,&sine,&cosine);
            const Complex phase(cosine,sine);
            const std::array<Complex,4> phase_jet = {{phase,
                Complex(0.0,-x)*phase,
                Complex(-x*x,-xd)*phase,
                Complex(-3.0*x*xd,x*x*x-xdd)*phase}};
            for (int order = 0; order < 4; ++order)
            {
                const auto* pair = matching_pair(*blocks[order],primal.get_atom_i(),primal.get_atom_j());
                if (pair == nullptr)
                {
                    throw std::invalid_argument("Third-folding missing atom pair");
                }
                const int matching = pair->find_R(r);
                if (matching < 0)
                {
                    throw std::invalid_argument("Third-folding missing translation");
                }
                const Complex weight = static_cast<double>(binomial[order])*phase_jet[3-order];
                pair->add_to_matrix(matching,result.third_derivative.data(),leading,weight,hk_type);
            }
        }
    }
    for (const auto& value : result.third_derivative)
    {
        if (!finite(value))
        {
            throw std::runtime_error("Nonfinite third-folding result");
        }
    }
    return result;
}

template ThirdTimeDependentFoldingJet time_dependent_folding_third<double>(
    const std::array<const hamilt::HContainer<double>*,4>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Matrix3&,double,const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&,const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&,int,int,int);
template ThirdTimeDependentFoldingJet time_dependent_folding_third<std::complex<double>>(
    const std::array<const hamilt::HContainer<std::complex<double>>*,4>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Matrix3&,double,const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&,const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&,int,int,int);
}
