#ifndef MODULE_RT_SELECTED_BAND_TRANSFER_H
#define MODULE_RT_SELECTED_BAND_TRANSFER_H

#include <complex>
#include <cstddef>
#include <vector>

namespace module_rt
{
#ifdef __MPI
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
