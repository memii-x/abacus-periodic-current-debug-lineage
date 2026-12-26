#ifndef MODULE_RT_SELECTED_BAND_TRANSFER_H
#define MODULE_RT_SELECTED_BAND_TRANSFER_H

#include <complex>
#include <cstddef>
#include <vector>

class Parallel_2D;

namespace module_rt
{
#ifdef __MPI
// Form the private conj-first density over the occupied span. Exact zero
// weights between active bands are kept, without another redistribution.
void occupied_span_density(const Parallel_2D& matrix, const int* wfc, const double* weights,
                           const std::complex<double>* coefficients, std::complex<double>* density,
                           std::vector<std::complex<double>>& scratch);

// Both descriptors belong to the same BLACS grid. Selection order is retained.
// Leading columns with matching block ownership use local copies; other
// selections are redistributed one contiguous run at a time. Returns the
// number of redistribution calls, not an MPI message count. Zero-local blocks
// are valid and are never dereferenced by the local-copy path.
std::size_t transfer_selected_band_columns(int basis_size,
                                          const std::vector<int>& bands,
                                          std::complex<double>* full_coefficients,
                                          const int* full_descriptor,
                                          std::complex<double>* packed_coefficients,
                                          const int* packed_descriptor,
                                          bool pack);
#endif
}
#endif
