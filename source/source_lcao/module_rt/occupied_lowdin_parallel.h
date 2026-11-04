#ifndef MODULE_RT_OCCUPIED_LOWDIN_PARALLEL_H
#define MODULE_RT_OCCUPIED_LOWDIN_PARALLEL_H

#include <complex>
#include <cstddef>
#include <memory>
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

// Invocation-local scratch, shared by consecutive k points on a BLACS grid.
// Only allocation capacity and workspace sizes are retained, never a metric,
// eigensystem or SVD result. All ranks participate in the same call sequence;
// concurrent k tasks must not share one instance.
class OccupiedLowdinWorkspace
{
  public:
    OccupiedLowdinWorkspace();
    ~OccupiedLowdinWorkspace();
    OccupiedLowdinWorkspace(const OccupiedLowdinWorkspace&) = delete;
    OccupiedLowdinWorkspace& operator=(const OccupiedLowdinWorkspace&) = delete;

    std::size_t eigensystem_workspace_queries() const;
    std::size_t svd_workspace_queries() const;
    std::size_t buffer_growths() const;

  private:
    struct Storage;
    std::unique_ptr<Storage> storage_;

    friend void occupied_orthonormalize_parallel(
        const Parallel_Orbitals&, int, int, const std::complex<double>*,
        const std::vector<int>&, const std::vector<double>&, double, bool,
        OccupiedGramDiagnostics*, std::complex<double>*, ModuleRT::SewingTiming*,
        OccupiedLowdinWorkspace*);
};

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

// A null workspace retains the cold, per-call allocation/query behavior.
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
                                      ModuleRT::SewingTiming* timing,
                                      OccupiedLowdinWorkspace* workspace);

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
