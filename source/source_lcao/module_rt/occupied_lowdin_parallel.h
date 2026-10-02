#ifndef MODULE_RT_OCCUPIED_LOWDIN_PARALLEL_H
#define MODULE_RT_OCCUPIED_LOWDIN_PARALLEL_H

#include <complex>
#include <vector>

class Parallel_Orbitals;

namespace module_rt
{
#ifdef __MPI
// Collective on the orbitals BLACS grid. All ranks supply the same selection.
// S and C retain their distributed column-major layouts. Only the selected
// Gram/transform is gathered; failure leaves the original coefficients intact.
void occupied_lowdin_parallel(const Parallel_Orbitals& orbitals,
                              int basis_size,
                              int band_count,
                              const std::complex<double>* overlap,
                              const std::vector<int>& selected_bands,
                              double eigenvalue_floor,
                              std::complex<double>* coefficients);
#endif
}
#endif
