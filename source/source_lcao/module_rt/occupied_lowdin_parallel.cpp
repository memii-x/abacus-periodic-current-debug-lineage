#include "occupied_lowdin_parallel.h"

#include "occupied_lowdin.h"
#include "selected_band_transfer.h"
#include "sewing_timing.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_2d.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
#ifdef __MPI
namespace
{
using Complex = std::complex<double>;
using ProfileScope = ModuleRT::SewingTiming::PropagationScope;
using ProfilePhase = ModuleRT::SewingTiming::PropagationPhase;

int grid_max(const int context, int value)
{
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    Cigamx2d(context, scope, topology, 1, 1, &value, 1, &row, &col, -1, -1, -1);
    return value;
}

int workspace_size(const double query)
{
    if (!std::isfinite(query) || query < 1.0
        || query > static_cast<double>(std::numeric_limits<int>::max()))
    {
        return 0;
    }
    return static_cast<int>(std::ceil(query));
}

void measure_gram(const Parallel_2D& layout,
                  const std::vector<Complex>& gram,
                  const std::vector<double>& weights,
                  const double largest_weight,
                  OccupiedGramDiagnostics* diagnostics)
{
    std::array<double, 2> maxima{};
    std::array<double, 3> sums{};
    int nonfinite = 0;
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int global_col = layout.local2global_col(col);
        for (int row = 0; row < layout.nrow; ++row)
        {
            const int global_row = layout.local2global_row(row);
            const Complex value = gram[col * layout.desc[8] + row];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
            {
                nonfinite = 1;
                continue;
            }
            const bool diagonal = global_row == global_col;
            const Complex identity = diagonal ? Complex(1.0, 0.0) : Complex(0.0, 0.0);
            const Complex defect = value - identity;
            const int maximum_index = diagonal ? 0 : 1;
            maxima[maximum_index] = std::max(maxima[maximum_index], std::abs(defect));
            sums[0] += std::norm(defect);
            sums[1] += weights[global_row] / largest_weight
                       * (weights[global_col] / largest_weight) * std::norm(defect);
            if (diagonal)
            {
                sums[2] += weights[global_col] * defect.real();
            }
        }
    }
    if (grid_max(layout.blacs_ctxt, nonfinite) != 0)
    {
        throw std::runtime_error("Nonfinite distributed occupied Gram matrix");
    }
    if (diagnostics == nullptr)
    {
        return;
    }
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    Cdgamx2d(layout.blacs_ctxt, scope, topology, 1, 2, maxima.data(), 1,
              &row, &col, -1, -1, -1);
    Cdgsum2d(layout.blacs_ctxt, scope, topology, 1, 3, sums.data(), 1, -1, -1);
    diagnostics->available = true;
    diagnostics->max_diagonal_error = maxima[0];
    diagnostics->max_offdiagonal_error = maxima[1];
    diagnostics->frobenius_error = std::sqrt(sums[0]);
    diagnostics->weighted_frobenius_error = std::sqrt(sums[1]);
    diagnostics->electron_count_error = sums[2];
}

std::vector<Complex> distributed_transform(const Parallel_2D& layout,
                                           std::vector<Complex>& gram,
                                           const std::vector<double>& weights,
                                           const double largest_weight,
                                           const double smallest_weight,
                                           const double eigenvalue_floor,
                                           ModuleRT::SewingTiming* timing)
{
    ProfileScope eigensystem_scope(timing, ProfilePhase::Eigensystem);
    const int count = static_cast<int>(weights.size());
    const int context = layout.blacs_ctxt;
    const int* desc = layout.desc;
    const std::size_t local_size = gram.size();
    std::vector<Complex> adjoint(local_size);
    ScalapackConnector::tranc(count, count, 1.0, gram.data(), 1, 1, desc,
                              0.0, adjoint.data(), 1, 1, desc);
    ScalapackConnector::geadd('N', count, count, 0.5, adjoint.data(), 1, 1, desc,
                              0.5, gram.data(), 1, 1, desc);

    std::vector<double> eigenvalues(count);
    std::vector<Complex> eigenvectors(local_size);
    Complex work_query(0.0, 0.0);
    double real_query = 0.0;
    int integer_query = 0;
    int info = 0;
    ScalapackConnector::heevd(count, gram.data(), desc, eigenvalues.data(), eigenvectors.data(),
                              &work_query, -1, &real_query, -1, &integer_query, -1, info);
    int lwork = workspace_size(work_query.real());
    int lrwork = workspace_size(real_query);
    int liwork = integer_query;
    const int query_failed = info != 0 || lwork == 0 || lrwork == 0 || liwork < 1;
    if (grid_max(context, query_failed) != 0)
    {
        throw std::runtime_error("Occupied PZHEEVD workspace query failed");
    }
    // Preserve the legacy global-workspace fix: all grid ranks use the maxima.
    lwork = grid_max(context, lwork);
    lrwork = grid_max(context, lrwork);
    liwork = grid_max(context, liwork);
    std::vector<Complex> work(lwork);
    std::vector<double> real_work(lrwork);
    std::vector<int> integer_work(liwork);
    ScalapackConnector::heevd(count, gram.data(), desc, eigenvalues.data(), eigenvectors.data(),
                              work.data(), lwork, real_work.data(), lrwork,
                              integer_work.data(), liwork, info);
    int failed = info != 0;
    for (const double eigenvalue : eigenvalues)
    {
        if (!std::isfinite(eigenvalue) || eigenvalue <= eigenvalue_floor)
        {
            failed = 1;
        }
    }
    if (grid_max(context, failed) != 0)
    {
        throw std::runtime_error("Occupied PZHEEVD failed or Gram matrix is singular");
    }
    std::vector<Complex> scaled(eigenvectors);
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int eigen = layout.local2global_col(col);
        const double scale = 1.0 / std::sqrt(eigenvalues[eigen]);
        for (int row = 0; row < layout.nrow; ++row)
        {
            scaled[col * desc[8] + row] *= scale;
        }
    }
    std::vector<Complex> inverse_half(local_size);
    ScalapackConnector::gemm('N', 'C', count, count, count, 1.0,
                             scaled.data(), 1, 1, desc, eigenvectors.data(), 1, 1, desc,
                             0.0, inverse_half.data(), 1, 1, desc);
    const bool equal_weights = largest_weight - smallest_weight
                               <= 16.0 * std::numeric_limits<double>::epsilon() * largest_weight;
    eigensystem_scope.stop();
    if (equal_weights)
    {
        return inverse_half;
    }
    ProfileScope svd_scope(timing, ProfilePhase::WeightedSvd);
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int eigen = layout.local2global_col(col);
        for (int row = 0; row < layout.nrow; ++row)
        {
            scaled[col * desc[8] + row] *= eigenvalues[eigen];
        }
    }
    std::vector<Complex> weighted_half(local_size);
    ScalapackConnector::gemm('N', 'C', count, count, count, 1.0,
                             scaled.data(), 1, 1, desc, eigenvectors.data(), 1, 1, desc,
                             0.0, weighted_half.data(), 1, 1, desc);
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int global_col = layout.local2global_col(col);
        const double weight = weights[global_col] / largest_weight;
        for (int row = 0; row < layout.nrow; ++row)
        {
            weighted_half[col * desc[8] + row] *= weight;
        }
    }
    std::vector<Complex> left(local_size);
    std::vector<Complex> right_adjoint(local_size);
    std::vector<double> singular_values(count);
    // PZGESVD requires RWORK(1 + 4*max(M,N)), including during its query.
    std::vector<double> svd_real_work(1 + 4 * count);
    ScalapackConnector::gesvd(count, weighted_half.data(), desc, singular_values.data(),
                              left.data(), right_adjoint.data(), &work_query, -1,
                              svd_real_work.data(), info);
    int svd_lwork = workspace_size(work_query.real());
    const int svd_query_failed = info != 0 || svd_lwork == 0;
    if (grid_max(context, svd_query_failed) != 0)
    {
        throw std::runtime_error("Occupied PZGESVD workspace query failed");
    }
    svd_lwork = grid_max(context, svd_lwork);
    std::vector<Complex> svd_work(svd_lwork);
    ScalapackConnector::gesvd(count, weighted_half.data(), desc, singular_values.data(),
                              left.data(), right_adjoint.data(), svd_work.data(), svd_lwork,
                              svd_real_work.data(), info);
    const int svd_failed = info != 0;
    if (grid_max(context, svd_failed) != 0)
    {
        throw std::runtime_error("Occupied PZGESVD failed");
    }
    std::vector<Complex> rotation(local_size);
    std::vector<Complex> transform(local_size);
    ScalapackConnector::gemm('N', 'N', count, count, count, 1.0,
                             left.data(), 1, 1, desc, right_adjoint.data(), 1, 1, desc,
                             0.0, rotation.data(), 1, 1, desc);
    ScalapackConnector::gemm('N', 'N', count, count, count, 1.0,
                             inverse_half.data(), 1, 1, desc, rotation.data(), 1, 1, desc,
                             0.0, transform.data(), 1, 1, desc);
    return transform;
}
}

void occupied_orthonormalize_parallel(const Parallel_Orbitals& orbitals,
                                      const int basis_size,
                                      const int band_count,
                                      const std::complex<double>* overlap,
                                      const std::vector<int>& selected_bands,
                                      const std::vector<double>& weights,
                                      const double eigenvalue_floor,
                                      const bool apply,
                                      OccupiedGramDiagnostics* diagnostics,
                                      std::complex<double>* coefficients)
{
    occupied_orthonormalize_parallel(orbitals, basis_size, band_count, overlap, selected_bands,
                                      weights, eigenvalue_floor, apply, diagnostics, coefficients, nullptr);
}

void occupied_orthonormalize_parallel(const Parallel_Orbitals& orbitals,
                                      const int basis_size,
                                      const int band_count,
                                      const std::complex<double>* overlap,
                                      const std::vector<int>& selected_bands,
                                      const std::vector<double>& weights,
                                      const double eigenvalue_floor,
                                      const bool apply,
                                      OccupiedGramDiagnostics* diagnostics,
                                      std::complex<double>* coefficients,
                                      ModuleRT::SewingTiming* timing)
{
    ProfileScope preparation_scope(timing, ProfilePhase::Validation);
    using Complex = std::complex<double>;
    const int context = orbitals.desc[1];
    if (basis_size <= 0 || band_count <= 0 || orbitals.nb <= 0 || !overlap || !coefficients
        || !std::isfinite(eigenvalue_floor) || eigenvalue_floor <= 0.0
        || orbitals.desc[2] != basis_size || orbitals.desc[3] != basis_size
        || orbitals.desc_wfc[1] != context || orbitals.desc_wfc[2] != basis_size
        || orbitals.desc_wfc[3] != band_count)
    {
        throw std::invalid_argument("Invalid distributed occupied Lowdin layout");
    }
    std::vector<bool> seen(band_count, false);
    for (const int band : selected_bands)
    {
        if (band < 0 || band >= band_count || seen[band])
        {
            throw std::invalid_argument("Invalid distributed occupied Lowdin selection");
        }
        seen[band] = true;
    }
    const int count = static_cast<int>(selected_bands.size());
    if (count == 0)
    {
        return;
    }
    if (!weights.empty() && weights.size() != selected_bands.size())
    {
        throw std::invalid_argument("Invalid distributed occupied weight count");
    }
    const std::vector<double> occupations = weights.empty() ? std::vector<double>(count, 1.0) : weights;
    double largest_weight = 0.0;
    double smallest_weight = std::numeric_limits<double>::max();
    for (const double weight : occupations)
    {
        if (!std::isfinite(weight) || weight <= 0.0)
        {
            throw std::invalid_argument("Distributed occupied weights must be finite and positive");
        }
        largest_weight = std::max(largest_weight, weight);
        smallest_weight = std::min(smallest_weight, weight);
    }
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    Cblacs_gridinfo(context, &rows, &cols, &my_row, &my_col);
    if (my_row < 0 || my_col < 0)
    {
        throw std::invalid_argument("Occupied Lowdin rank is outside the BLACS grid");
    }
    Parallel_2D occupied_layout;
    Parallel_2D gram_layout;
    // set() returns a zero-local-size flag, not a descriptor error. Empty
    // local blocks are valid when the selected set is smaller than the grid.
    occupied_layout.set(basis_size, count, orbitals.nb, context);
    gram_layout.set(count, count, orbitals.nb, context);
    // Allocate one sentinel on ranks with zero local elements for ScaLAPACK.
    const std::size_t occupied_size = static_cast<std::size_t>(occupied_layout.desc[8])
                                       * std::max(1, occupied_layout.ncol);
    const std::size_t gram_size = static_cast<std::size_t>(gram_layout.desc[8])
                                   * std::max(1, gram_layout.ncol);
    bool all_columns = count == band_count;
    for (int col = 0; col < count; ++col)
    {
        all_columns = all_columns && selected_bands[col] == col;
    }
    for (const int field : {0, 1, 2, 3, 4, 5, 6, 7})
    {
        all_columns = all_columns && orbitals.desc_wfc[field] == occupied_layout.desc[field];
    }
    std::vector<Complex> occupied;
    std::vector<Complex> sc(occupied_size);
    std::vector<Complex> corrected(occupied_size);
    std::vector<Complex> gram(gram_size);
    const Complex* occupied_data = coefficients;
    const int* occupied_descriptor = orbitals.desc_wfc;
    preparation_scope.stop();
    if (!all_columns)
    {
        ProfileScope transfer_scope(timing, ProfilePhase::SelectedTransfer);
        occupied.resize(occupied_size);
        transfer_selected_band_columns(basis_size, selected_bands, coefficients,
                                         orbitals.desc_wfc, occupied.data(), occupied_layout.desc, true);
        occupied_data = occupied.data();
        occupied_descriptor = occupied_layout.desc;
    }
    ProfileScope gram_scope(timing, ProfilePhase::Gram);
    ScalapackConnector::gemm('N', 'N', basis_size, count, basis_size, 1.0,
                             overlap, 1, 1, orbitals.desc,
                             occupied_data, 1, 1, occupied_descriptor, 0.0,
                             sc.data(), 1, 1, occupied_layout.desc);
    ScalapackConnector::gemm('C', 'N', count, count, basis_size, 1.0,
                             occupied_data, 1, 1, occupied_descriptor,
                             sc.data(), 1, 1, occupied_layout.desc, 0.0,
                             gram.data(), 1, 1, gram_layout.desc);
    measure_gram(gram_layout, gram, occupations, largest_weight, diagnostics);
    gram_scope.stop();
    if (!apply)
    {
        return;
    }
    const std::vector<Complex> transform = distributed_transform(
        gram_layout, gram, occupations, largest_weight, smallest_weight, eigenvalue_floor, timing);
    ProfileScope apply_scope(timing, ProfilePhase::Orthogonalize);
    ScalapackConnector::gemm('N', 'N', basis_size, count, count, 1.0,
                             occupied_data, 1, 1, occupied_descriptor,
                             transform.data(), 1, 1, gram_layout.desc, 0.0,
                             corrected.data(), 1, 1, occupied_layout.desc);
    apply_scope.stop();
    ProfileScope transfer_scope(timing, ProfilePhase::SelectedTransfer);
    transfer_selected_band_columns(basis_size, selected_bands, coefficients,
                                     orbitals.desc_wfc, corrected.data(), occupied_layout.desc, false);
}

void occupied_lowdin_parallel(const Parallel_Orbitals& orbitals,
                              const int basis_size,
                              const int band_count,
                              const std::complex<double>* overlap,
                              const std::vector<int>& selected_bands,
                              const double eigenvalue_floor,
                              std::complex<double>* coefficients)
{
    occupied_orthonormalize_parallel(orbitals, basis_size, band_count, overlap, selected_bands,
                                      {}, eigenvalue_floor, true, nullptr, coefficients);
}
#endif
}
