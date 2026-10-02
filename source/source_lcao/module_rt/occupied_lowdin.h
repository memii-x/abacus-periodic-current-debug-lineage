#ifndef OCCUPIED_LOWDIN_H
#define OCCUPIED_LOWDIN_H

#include <complex>
#include <vector>

namespace module_rt
{
// Column-major dense matrices. Only selected coefficient columns are replaced;
// failures do not modify coefficients. The caller owns occupation semantics.
void occupied_lowdin(const int basis_size,
                     const int band_count,
                     const std::vector<std::complex<double>>& overlap,
                     const std::vector<int>& selected_bands,
                     const double eigenvalue_floor,
                     std::vector<std::complex<double>>& coefficients);
}

#endif
