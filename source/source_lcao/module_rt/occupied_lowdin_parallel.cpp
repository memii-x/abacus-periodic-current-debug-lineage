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
#include <string>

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

// A 256-column complex metric occupies 1 MiB on the grid root. Its
// eigensystem and weighted polar factor are small enough for one LAPACK
// solve. A remapped grid also uses this path: distributed diagonalization
// can return an invalid spectrum on reordered BLACS contexts.
bool local_metric(int count, int context, int row, int col, int columns)
{
    if (count <= 256) { return true; }
    int world_rank = 0;
    int world_size = 0;
    Cblacs_pinfo(&world_rank, &world_size);
    const bool remapped = world_rank != row * columns + col;
    return grid_max(context, remapped) != 0;
}

// Only the root owns the single metric tile. Collective GEMM still forms
// the Gram from distributed columns and applies the resulting transform.
void solve_local_metric(const Parallel_2D& layout, const std::vector<Complex>& gram,
                        const std::vector<double>& weights, double floor,
                        std::vector<Complex>& transform)
{
    int failed = 0;
    if (layout.get_coord_row() == 0 && layout.get_coord_col() == 0)
    {
        try
        {
            const int count = static_cast<int>(weights.size());
            const auto solution = occupied_metric_transform(count, gram, weights, floor, true, nullptr);
            for (const auto value : solution)
            {
                if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) { failed = 1; }
            }
            if (!failed) { std::copy(solution.begin(), solution.end(), transform.begin()); }
        }
        catch (const std::exception&)
        {
            failed = 1;
        }
    }
    if (grid_max(layout.blacs_ctxt, failed))
    {
        throw std::runtime_error("Occupied metric is singular or the single-owner transform failed");
    }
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

void validate_gram_eigensystem(const int context,
                               const int info,
                               const std::vector<double>& eigenvalues,
                               const double eigenvalue_floor)
{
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

}

struct OccupiedLowdinWorkspace::Storage
{
    struct Query
    {
        std::array<int, 13> key{};
        int complex_size = 0;
        int real_size = 0;
        int integer_size = 0;

        bool matches(const std::array<int, 13>& candidate) const
        {
            return complex_size > 0 && key == candidate;
        }
    };

    struct QueryRequest
    {
        std::array<int, 13> key{};
        std::array<int, 2> missing{};
    };

    Query eigen_query;
    Query svd_query;
    std::size_t eigen_queries = 0;
    std::size_t svd_queries = 0;
    std::size_t growths = 0;
    std::vector<Complex> occupied;
    std::vector<Complex> sc;
    std::vector<Complex> corrected;
    std::vector<Complex> gram;
    std::vector<Complex> adjoint;
    std::vector<Complex> eigenvectors;
    std::vector<Complex> scaled;
    std::vector<Complex> inverse_half;
    std::vector<Complex> weighted_half;
    std::vector<Complex> left;
    std::vector<Complex> right_adjoint;
    std::vector<Complex> rotation;
    std::vector<Complex> transform;
    std::vector<Complex> eigen_work;
    std::vector<Complex> svd_work;
    std::vector<double> eigenvalues;
    std::vector<double> eigen_real_work;
    std::vector<double> singular_values;
    std::vector<double> svd_real_work;
    std::vector<int> eigen_integer_work;

    template <typename T>
    void reset(std::vector<T>& buffer, const std::size_t size)
    {
        if (size > buffer.capacity())
        {
            ++growths;
        }
        // Preserve the cold path's initialized padding/sentinels and prevent
        // stale values from a different k point or local block shape.
        buffer.assign(size, T{});
    }

    const std::vector<Complex>& distributed_transform(const Parallel_2D& layout,
        const std::vector<double>& weights, double largest_weight,
        double smallest_weight, double eigenvalue_floor, ModuleRT::SewingTiming* timing);
    QueryRequest workspace_queries(const Parallel_2D& layout, bool equal_weights) const;
    void prepare_eigen_workspace(const Parallel_2D& layout, const QueryRequest& request);
    void prepare_svd_workspace(const Parallel_2D& layout, const QueryRequest& request);
};

OccupiedLowdinWorkspace::OccupiedLowdinWorkspace()
{
    storage_.reset(new Storage);
}

OccupiedLowdinWorkspace::~OccupiedLowdinWorkspace() = default;

std::size_t OccupiedLowdinWorkspace::eigensystem_workspace_queries() const
{
    return storage_->eigen_queries;
}

std::size_t OccupiedLowdinWorkspace::svd_workspace_queries() const
{
    return storage_->svd_queries;
}

std::size_t OccupiedLowdinWorkspace::buffer_growths() const
{
    return storage_->growths;
}

OccupiedLowdinWorkspace::Storage::QueryRequest
OccupiedLowdinWorkspace::Storage::workspace_queries(const Parallel_2D& layout, const bool equal_weights) const
{
    QueryRequest request;
    std::copy(layout.desc, layout.desc + 9, request.key.begin());
    request.key[9] = layout.get_dim0();
    request.key[10] = layout.get_dim1();
    request.key[11] = layout.get_coord_row();
    request.key[12] = layout.get_coord_col();
    request.missing[0] = eigen_query.matches(request.key) ? 0 : 1;
    request.missing[1] = equal_weights || svd_query.matches(request.key) ? 0 : 1;
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    // A rank-local cold/cleared cache must not split collective query order.
    Cigamx2d(layout.blacs_ctxt, scope, topology, 1, 2, request.missing.data(), 1,
              &row, &col, -1, -1, -1);
    return request;
}

void OccupiedLowdinWorkspace::Storage::prepare_eigen_workspace(const Parallel_2D& layout,
                                                               const QueryRequest& request)
{
    if (request.missing[0] != 0)
    {
        const int count = layout.get_global_row_size();
        const int context = layout.blacs_ctxt;
        Complex work_query(0.0, 0.0);
        double real_query = 0.0;
        int integer_query = 0;
        int info = 0;
        ++eigen_queries;
        ScalapackConnector::heevd(count, gram.data(), layout.desc, eigenvalues.data(), eigenvectors.data(),
                                  &work_query, -1, &real_query, -1, &integer_query, -1, info);
        int queried_complex = workspace_size(work_query.real());
        int queried_real = workspace_size(real_query);
        int queried_integer = integer_query;
        const int query_failed = info != 0 || queried_complex == 0
                                 || queried_real == 0 || queried_integer < 1;
        if (grid_max(context, query_failed) != 0)
        {
            throw std::runtime_error("Occupied PZHEEVD workspace query failed");
        }
        // Preserve the legacy global-workspace fix: all grid ranks use maxima.
        queried_complex = grid_max(context, queried_complex);
        queried_real = grid_max(context, queried_real);
        queried_integer = grid_max(context, queried_integer);
        eigen_query.key = request.key;
        eigen_query.complex_size = queried_complex;
        eigen_query.real_size = queried_real;
        eigen_query.integer_size = queried_integer;
    }
    reset(eigen_work, eigen_query.complex_size);
    reset(eigen_real_work, eigen_query.real_size);
    reset(eigen_integer_work, eigen_query.integer_size);
}

void OccupiedLowdinWorkspace::Storage::prepare_svd_workspace(const Parallel_2D& layout,
                                                             const QueryRequest& request)
{
    const int count = layout.get_global_row_size();
    const std::size_t local_size = gram.size();
    reset(left, local_size);
    reset(right_adjoint, local_size);
    reset(singular_values, count);
    // PZGESVD requires RWORK(1 + 4*max(M,N)), including during its query.
    const int real_size = 1 + 4 * count;
    reset(svd_real_work, real_size);
    if (request.missing[1] != 0)
    {
        Complex work_query(0.0, 0.0);
        int info = 0;
        const int context = layout.blacs_ctxt;
        ++svd_queries;
        ScalapackConnector::gesvd(count, weighted_half.data(), layout.desc, singular_values.data(),
                                  left.data(), right_adjoint.data(), &work_query, -1,
                                  svd_real_work.data(), info);
        int queried_complex = workspace_size(work_query.real());
        const int query_failed = info != 0 || queried_complex == 0;
        if (grid_max(context, query_failed) != 0)
        {
            throw std::runtime_error("Occupied PZGESVD workspace query failed");
        }
        queried_complex = grid_max(context, queried_complex);
        svd_query.key = request.key;
        svd_query.complex_size = queried_complex;
    }
    reset(svd_work, svd_query.complex_size);
}

const std::vector<Complex>& OccupiedLowdinWorkspace::Storage::distributed_transform(const Parallel_2D& layout,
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
    reset(adjoint, local_size);
    ScalapackConnector::tranc(count, count, 1.0, gram.data(), 1, 1, desc,
                              0.0, adjoint.data(), 1, 1, desc);
    ScalapackConnector::geadd('N', count, count, 0.5, adjoint.data(), 1, 1, desc,
                              0.5, gram.data(), 1, 1, desc);

    reset(eigenvalues, count);
    reset(eigenvectors, local_size);
    const bool equal_weights = largest_weight - smallest_weight
                               <= 16.0 * std::numeric_limits<double>::epsilon() * largest_weight;
    ProfileScope agreement_scope(timing, ProfilePhase::WorkspaceAgreement);
    const QueryRequest request = workspace_queries(layout, equal_weights);
    agreement_scope.stop();
    ProfileScope eigen_workspace_scope(timing, ProfilePhase::EigenWorkspace);
    prepare_eigen_workspace(layout, request);
    eigen_workspace_scope.stop();
    int info = 0;
    const int lwork = eigen_query.complex_size;
    const int lrwork = eigen_query.real_size;
    const int liwork = eigen_query.integer_size;
    ProfileScope eigen_solve_scope(timing, ProfilePhase::EigenDecomposition);
    ScalapackConnector::heevd(count, gram.data(), desc, eigenvalues.data(), eigenvectors.data(),
                              eigen_work.data(), lwork, eigen_real_work.data(), lrwork,
                              eigen_integer_work.data(), liwork, info);
    eigen_solve_scope.stop();
    ProfileScope eigen_check_scope(timing, ProfilePhase::EigenChecks);
    validate_gram_eigensystem(context, info, eigenvalues, eigenvalue_floor);
    eigen_check_scope.stop();
    ProfileScope inverse_half_scope(timing, ProfilePhase::EigenInverseHalf);
    reset(scaled, local_size);
    std::copy(eigenvectors.begin(), eigenvectors.end(), scaled.begin());
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int eigen = layout.local2global_col(col);
        const double scale = 1.0 / std::sqrt(eigenvalues[eigen]);
        for (int row = 0; row < layout.nrow; ++row)
        {
            scaled[col * desc[8] + row] *= scale;
        }
    }
    reset(inverse_half, local_size);
    ScalapackConnector::gemm('N', 'C', count, count, count, 1.0,
                             scaled.data(), 1, 1, desc, eigenvectors.data(), 1, 1, desc,
                             0.0, inverse_half.data(), 1, 1, desc);
    inverse_half_scope.stop();
    eigensystem_scope.stop();
    if (equal_weights)
    {
        return inverse_half;
    }
    ProfileScope svd_scope(timing, ProfilePhase::WeightedSvd);
    ProfileScope svd_build_scope(timing, ProfilePhase::WeightedSvdBuild);
    for (int col = 0; col < layout.ncol; ++col)
    {
        const int eigen = layout.local2global_col(col);
        for (int row = 0; row < layout.nrow; ++row)
        {
            scaled[col * desc[8] + row] *= eigenvalues[eigen];
        }
    }
    reset(weighted_half, local_size);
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
    svd_build_scope.stop();
    ProfileScope svd_workspace_scope(timing, ProfilePhase::WeightedSvdWorkspace);
    prepare_svd_workspace(layout, request);
    svd_workspace_scope.stop();
    const int svd_lwork = svd_query.complex_size;
    ProfileScope svd_solve_scope(timing, ProfilePhase::WeightedSvdDecomposition);
    ScalapackConnector::gesvd(count, weighted_half.data(), desc, singular_values.data(),
                              left.data(), right_adjoint.data(), svd_work.data(), svd_lwork,
                              svd_real_work.data(), info);
    svd_solve_scope.stop();
    ProfileScope svd_check_scope(timing, ProfilePhase::WeightedSvdChecks);
    const int svd_failed = info != 0;
    if (grid_max(context, svd_failed) != 0)
    {
        throw std::runtime_error("Occupied PZGESVD failed on this process grid, local INFO=" + std::to_string(info));
    }
    svd_check_scope.stop();
    ProfileScope svd_rotation_scope(timing, ProfilePhase::WeightedSvdRotation);
    reset(rotation, local_size);
    reset(transform, local_size);
    ScalapackConnector::gemm('N', 'N', count, count, count, 1.0,
                             left.data(), 1, 1, desc, right_adjoint.data(), 1, 1, desc,
                             0.0, rotation.data(), 1, 1, desc);
    ScalapackConnector::gemm('N', 'N', count, count, count, 1.0,
                             inverse_half.data(), 1, 1, desc, rotation.data(), 1, 1, desc,
                             0.0, transform.data(), 1, 1, desc);
    return transform;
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
    occupied_orthonormalize_parallel(orbitals, basis_size, band_count, overlap, selected_bands,
                                      weights, eigenvalue_floor, apply, diagnostics, coefficients, timing, nullptr);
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
                                      ModuleRT::SewingTiming* timing,
                                      OccupiedLowdinWorkspace* workspace)
{
    if (workspace == nullptr)
    {
        OccupiedLowdinWorkspace local_workspace;
        occupied_orthonormalize_parallel(orbitals, basis_size, band_count, overlap, selected_bands,
                                          weights, eigenvalue_floor, apply, diagnostics, coefficients,
                                          timing, &local_workspace);
        return;
    }
    OccupiedLowdinWorkspace::Storage& scratch = *workspace->storage_;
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
    const bool compact = local_metric(count, context, my_row, my_col, cols);
    const int metric_block = compact ? count : orbitals.nb;
    gram_layout.set(count, count, metric_block, context);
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
    std::vector<Complex>& occupied = scratch.occupied;
    std::vector<Complex>& sc = scratch.sc;
    std::vector<Complex>& corrected = scratch.corrected;
    std::vector<Complex>& gram = scratch.gram;
    scratch.reset(sc, occupied_size);
    scratch.reset(corrected, occupied_size);
    scratch.reset(gram, gram_size);
    const Complex* occupied_data = coefficients;
    const int* occupied_descriptor = orbitals.desc_wfc;
    preparation_scope.stop();
    if (!all_columns)
    {
        ProfileScope transfer_scope(timing, ProfilePhase::SelectedTransfer);
        scratch.reset(occupied, occupied_size);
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
    if (compact)
    {
        ProfileScope eigensystem_scope(timing, ProfilePhase::Eigensystem);
        scratch.reset(scratch.transform, gram_size);
        solve_local_metric(gram_layout, gram, occupations, eigenvalue_floor, scratch.transform);
    }
    const auto& transform = compact ? scratch.transform : scratch.distributed_transform(
        gram_layout, occupations, largest_weight, smallest_weight, eigenvalue_floor, timing);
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
