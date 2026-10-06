#ifndef OCCUPIED_LOWDIN_H
#define OCCUPIED_LOWDIN_H

#include <complex>
#include <vector>

namespace module_rt
{
struct OccupiedGramDiagnostics
{
    bool available = false;
    double max_diagonal_error = 0.0;
    double max_offdiagonal_error = 0.0;
    double frobenius_error = 0.0;
    double weighted_frobenius_error = 0.0;
    double electron_count_error = 0.0;
};

// Metric is a column-major selected-band Gram matrix. Empty weights mean equal
// occupations. On apply=false, only diagnostics are computed.
std::vector<std::complex<double>> occupied_metric_transform(
    int count,
    const std::vector<std::complex<double>>& metric,
    const std::vector<double>& weights,
    double eigenvalue_floor,
    bool apply,
    OccupiedGramDiagnostics* diagnostics);

void occupied_orthonormalize(int basis_size,
                             int band_count,
                             const std::vector<std::complex<double>>& overlap,
                             const std::vector<int>& selected_bands,
                             const std::vector<double>& weights,
                             double eigenvalue_floor,
                             bool apply,
                             OccupiedGramDiagnostics* diagnostics,
                             std::vector<std::complex<double>>& coefficients);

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
