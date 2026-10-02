#ifndef IMAGE_TRANSPORT_H
#define IMAGE_TRANSPORT_H

#include "source_base/vector3.h"

#include <complex>
#include <cstddef>
#include <vector>

namespace module_rt
{
enum class ImageBlockLayout { row_major, column_major };

// q_lattice[j] = 2*pi*k_d[j] + A dot a_j * lat0 at the source time.
std::vector<std::complex<double>> atom_image_phases(
    const ModuleBase::Vector3<double>& q_lattice,
    const std::vector<ModuleBase::Vector3<int>>& image_shifts);

// local_atom_indices follows the actual local basis order, not atom-contiguous
// or prefix ownership. Repeated atoms and empty rank-local maps are valid.
std::vector<std::complex<double>> local_image_phases(
    const std::vector<std::complex<double>>& atom_phases,
    const std::vector<int>& local_atom_indices);

// Column-major (basis rows, RHS columns), matching host psi storage.
// Return a new buffer: the caller owns the multi-object commit boundary.
std::vector<std::complex<double>> transport_coefficient_block(
    const std::vector<std::complex<double>>& coefficients,
    const std::vector<std::complex<double>>& local_row_phases,
    const std::size_t rhs_columns);

// ABACUS DMK has the conjugation on the first basis index, unlike C*f*C^dagger.
std::vector<std::complex<double>> transport_conjugate_density_block(
    const std::vector<std::complex<double>>& density,
    const std::vector<std::complex<double>>& local_row_phases,
    const std::vector<std::complex<double>>& local_col_phases,
    const ImageBlockLayout layout);
}

#endif
