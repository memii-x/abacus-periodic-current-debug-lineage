#include "fixed_sewing_frame.h"

#include <cmath>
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
