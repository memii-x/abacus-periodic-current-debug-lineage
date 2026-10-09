#include "fixed_ion_folding_jet.h"
#include "fixed_ion_phase_jet.h"
#include "td_folding.h"
#include "source_base/libm/libm.h"
#include "source_base/matrix3.h"

#include <climits>
#include <cmath>
#include <stdexcept>

namespace module_rt
{
namespace
{
bool finite(const std::complex<double>& value)
{
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

void validate_vector(const ModuleBase::Vector3<double>& value)
{
    if (!std::isfinite(value.x) || !std::isfinite(value.y) || !std::isfinite(value.z))
    {
        throw std::invalid_argument("fixed-ion folding: nonfinite vector");
    }
}
}

template <typename T>
std::array<std::vector<std::complex<double>>, 4> fixed_ion_folding_jet(
    const hamilt::HContainer<T>& real_space,
    const ModuleBase::Vector3<double>& k_direct,
    const ModuleBase::Matrix3& lattice,
    double lattice_scale,
    const ModuleBase::Vector3<double>& vector_potential,
    const ModuleBase::Vector3<double>& electric_field,
    const ModuleBase::Vector3<double>& field_derivative,
    const ModuleBase::Vector3<double>& field_second_derivative,
    int local_rows,
    int local_columns,
    int hk_type)
{
    if (local_rows < 0 || local_columns < 0 || (hk_type != 0 && hk_type != 1)
        || !std::isfinite(lattice_scale) || lattice_scale <= 0.0)
    {
        throw std::invalid_argument("fixed-ion folding: invalid dimensions, layout or lattice scale");
    }
    const std::size_t size = static_cast<std::size_t>(local_rows) * local_columns;
    if (size > INT_MAX / 2)
    {
        throw std::invalid_argument("fixed-ion folding: native integer indexing overflow");
    }
    validate_vector(k_direct);
    validate_vector(vector_potential);
    validate_vector(electric_field);
    validate_vector(field_derivative);
    validate_vector(field_second_derivative);
    const std::array<double, 9> lattice_values = {{lattice.e11, lattice.e12, lattice.e13,
        lattice.e21, lattice.e22, lattice.e23, lattice.e31, lattice.e32, lattice.e33}};
    for (double value : lattice_values)
    {
        if (!std::isfinite(value))
        {
            throw std::invalid_argument("fixed-ion folding: nonfinite lattice");
        }
    }
    const std::array<double, 3> a = {{vector_potential.x, vector_potential.y, vector_potential.z}};
    const std::array<double, 3> e = {{electric_field.x, electric_field.y, electric_field.z}};
    const std::array<double, 3> ed = {{field_derivative.x, field_derivative.y, field_derivative.z}};
    const std::array<double, 3> edd = {{field_second_derivative.x, field_second_derivative.y, field_second_derivative.z}};
    std::array<std::map<ModuleBase::Vector3<int>, std::complex<double>>, 4> phase_maps;
    for (int ip = 0; ip < real_space.size_atom_pairs(); ++ip)
    {
        const auto& pair = real_space.get_atom_pair(ip);
        const int row_start = pair.get_begin_row();
        const int column_start = pair.get_begin_col();
        const int rows = pair.get_row_size();
        const int columns = pair.get_col_size();
        if (row_start < 0 || column_start < 0 || rows < 0 || columns < 0
            || row_start > local_rows || column_start > local_columns
            || rows > local_rows - row_start || columns > local_columns - column_start)
        {
            throw std::invalid_argument("fixed-ion folding: block outside local matrix");
        }
        for (int ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto* values = pair.get_pointer(ir);
            if (rows * columns > 0 && values == nullptr)
            {
                throw std::invalid_argument("fixed-ion folding: unallocated block");
            }
            for (int j = 0; j < rows * columns; ++j)
            {
                if (!finite(values[j]))
                {
                    throw std::invalid_argument("fixed-ion folding: nonfinite real-space block");
                }
            }
            const auto r = pair.get_R_index(ir);
            if (phase_maps[0].count(r) != 0)
            {
                continue;
            }
            const ModuleBase::Vector3<double> direct(r.x, r.y, r.z);
            const ModuleBase::Vector3<double> cartesian = direct * lattice * lattice_scale;
            const std::array<double, 3> displacement = {{cartesian.x, cartesian.y, cartesian.z}};
            // Derivative multipliers come from the independently tested scalar
            // primitive. Preserve native libm phase for the zeroth fold.
            const auto phase_jet = fixed_ion_phase_jet(0.0, displacement, a, e, ed, edd);
            const double argument = vector_potential * cartesian;
            double sine = 0.0;
            double cosine = 0.0;
            ModuleBase::libm::sincos(argument, &sine, &cosine);
            const std::complex<double> phase(cosine, sine);
            phase_maps[0].emplace(r, phase);
            for (int order = 1; order < 4; ++order)
            {
                const std::complex<double> derivative = phase * (phase_jet[order] / phase_jet[0]);
                phase_maps[order].emplace(r, derivative);
            }
        }
    }
    std::array<std::vector<std::complex<double>>, 4> result;
    const int leading_dimension = hk_type == 0 ? local_columns : local_rows;
    for (int order = 0; order < 4; ++order)
    {
        auto& matrix = result[order];
        matrix.resize(size);
        folding_HR_td(real_space, matrix.data(), k_direct, vector_potential,
                      phase_maps[order], leading_dimension, hk_type);
        for (const auto& value : matrix)
        {
            if (!finite(value))
            {
                throw std::runtime_error("fixed-ion folding: nonfinite folded result");
            }
        }
    }
    return result;
}

template std::array<std::vector<std::complex<double>>, 4> fixed_ion_folding_jet<double>(
    const hamilt::HContainer<double>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Matrix3&, double, const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&, int, int, int);
template std::array<std::vector<std::complex<double>>, 4> fixed_ion_folding_jet<std::complex<double>>(
    const hamilt::HContainer<std::complex<double>>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Matrix3&, double, const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&, const ModuleBase::Vector3<double>&,
    const ModuleBase::Vector3<double>&, int, int, int);
}
