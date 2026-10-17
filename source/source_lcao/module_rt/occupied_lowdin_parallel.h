#ifndef MODULE_RT_OCCUPIED_LOWDIN_PARALLEL_H
#define MODULE_RT_OCCUPIED_LOWDIN_PARALLEL_H

#include <complex>
#include <vector>

class Parallel_Orbitals;

namespace ModuleRT
{
class SewingTiming;
}

namespace module_rt
{
#ifdef __MPI
struct OccupiedGramDiagnostics;

void occupied_orthonormalize_parallel(const Parallel_Orbitals& orbitals,
                                      int basis_size,
                                      int band_count,
                                      const std::complex<double>* overlap,
                                      const std::vector<int>& selected_bands,
                                      const std::vector<double>& weights,
                                      double eigenvalue_floor,
                                      bool apply,
                                      OccupiedGramDiagnostics* diagnostics,
                                      std::complex<double>* coefficients);

// Explicit optional local-only detail profiling; legacy callers stay disabled.
void occupied_orthonormalize_parallel(const Parallel_Orbitals& orbitals,
                                      int basis_size,
                                      int band_count,
                                      const std::complex<double>* overlap,
                                      const std::vector<int>& selected_bands,
                                      const std::vector<double>& weights,
                                      double eigenvalue_floor,
                                      bool apply,
                                      OccupiedGramDiagnostics* diagnostics,
                                      std::complex<double>* coefficients,
                                      ModuleRT::SewingTiming* timing);

// Collective on the orbitals BLACS grid. All ranks supply the same selection.
// S and C retain their distributed column-major layouts. Only the selected
// Gram, eigensystem, weighted SVD and transform remain distributed; failure
// leaves the original coefficients intact. Weights are identical on all ranks.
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
