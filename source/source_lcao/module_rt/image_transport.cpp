#include "image_transport.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;

bool finite(const Complex value)
{
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

void validate_phases(const std::vector<Complex>& phases)
{
    for (const auto phase : phases)
    {
        if (!finite(phase) || std::abs(std::abs(phase) - 1.0) > 1e-12)
        {
            throw std::invalid_argument("Invalid unit phase in atom-image transport");
        }
    }
}

void validate_size(const std::size_t rows, const std::size_t cols, const std::size_t size)
{
    if ((rows != 0 && cols > std::numeric_limits<std::size_t>::max() / rows) || size != rows * cols)
    {
        throw std::invalid_argument("Invalid local atom-image transport block shape");
    }
}

void validate_values(const std::vector<Complex>& values)
{
    for (const auto value : values)
    {
        if (!finite(value))
        {
            throw std::invalid_argument("Nonfinite atom-image transport block");
        }
    }
}
}

std::vector<Complex> atom_image_phases(
    const ModuleBase::Vector3<double>& q_lattice,
    const std::vector<ModuleBase::Vector3<int>>& image_shifts)
{
    for (int j = 0; j < 3; ++j)
    {
        if (!std::isfinite(q_lattice[j]))
        {
            throw std::invalid_argument("Nonfinite atom-image source frame");
        }
    }
    std::vector<Complex> phases;
    phases.reserve(image_shifts.size());
    for (const auto& image : image_shifts)
    {
        const double argument = q_lattice.x * image.x + q_lattice.y * image.y + q_lattice.z * image.z;
        if (!std::isfinite(argument))
        {
            throw std::invalid_argument("Nonfinite atom-image phase argument");
        }
        phases.push_back(std::polar(1.0, argument));
    }
    return phases;
}

std::vector<Complex> local_image_phases(const std::vector<Complex>& atom_phases,
                                      const std::vector<int>& local_atom_indices)
{
    validate_phases(atom_phases);
    std::vector<Complex> output;
    output.reserve(local_atom_indices.size());
    for (const int atom : local_atom_indices)
    {
        if (atom < 0 || static_cast<std::size_t>(atom) >= atom_phases.size())
        {
            throw std::invalid_argument("Invalid local basis atom in image transport");
        }
        output.push_back(atom_phases[atom]);
    }
    return output;
}

std::vector<Complex> transport_coefficient_block(const std::vector<Complex>& coefficients,
                                                const std::vector<Complex>& local_row_phases,
                                                const std::size_t rhs_columns)
{
    const std::size_t rows = local_row_phases.size();
    validate_size(rows, rhs_columns, coefficients.size());
    validate_phases(local_row_phases);
    validate_values(coefficients);
    auto output = coefficients;
    for (std::size_t col = 0; col < rhs_columns; ++col)
    {
        for (std::size_t row = 0; row < rows; ++row)
        {
            output[col * rows + row] *= local_row_phases[row];
        }
    }
    validate_values(output);
    return output;
}

std::vector<Complex> transport_conjugate_density_block(const std::vector<Complex>& density,
                                                      const std::vector<Complex>& local_row_phases,
                                                      const std::vector<Complex>& local_col_phases,
                                                      const ImageBlockLayout layout)
{
    if (layout != ImageBlockLayout::row_major && layout != ImageBlockLayout::column_major)
    {
        throw std::invalid_argument("Invalid atom-image density layout");
    }
    const std::size_t rows = local_row_phases.size();
    const std::size_t cols = local_col_phases.size();
    validate_size(rows, cols, density.size());
    validate_phases(local_row_phases);
    validate_phases(local_col_phases);
    validate_values(density);
    auto output = density;
    for (std::size_t col = 0; col < cols; ++col)
    {
        for (std::size_t row = 0; row < rows; ++row)
        {
            const std::size_t index = layout == ImageBlockLayout::column_major ? col * rows + row : row * cols + col;
            output[index] *= std::conj(local_row_phases[row]) * local_col_phases[col];
        }
    }
    validate_values(output);
    return output;
}
}
