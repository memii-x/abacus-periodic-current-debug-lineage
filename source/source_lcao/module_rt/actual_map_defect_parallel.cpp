#include "actual_map_defect_parallel.h"

#ifdef __MPI
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

int grid_max(const int context, int value)
{
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    Cigamx2d(context, scope, topology, 1, 1, &value, 1, &row, &col, -1, -1, -1);
    return value;
}

template <typename T>
void broadcast(const int context, const bool owner, const int count, T* values)
{
    char scope[] = "All";
    char topology[] = " ";
    if (owner)
    {
        Cxgebs2d(context, scope, topology, count, 1, values, count);
    }
    else
    {
        Cxgebr2d(context, scope, topology, count, 1, values, count, 0, 0);
    }
}

struct PackedShape
{
    int rows = 0;
    int cols = 0;
    std::size_t storage = 0;
};

PackedShape validate_layout(const Parallel_Orbitals& layout,
                            const int n,
                            const int m,
                            const int grid_rows,
                            const int grid_cols,
                            const int my_row,
                            const int my_col,
                            const Matrix& left,
                            const ActualMapDefectParallelInput* input)
{
    const int context = layout.blacs_ctxt;
    const bool owner = my_row == 0 && my_col == 0;
    const int* desc = layout.desc_wfc;
    std::array<int, 4> shape{{n, m, desc[4], desc[5]}};
    broadcast(context, owner, 4, shape.data());
    int invalid = n <= 0 || m <= 0 || m > n || shape[0] != n || shape[1] != m
                  || desc[0] != 1 || desc[1] != context || desc[2] != n || desc[3] != m
                  || desc[4] <= 0 || desc[5] <= 0 || desc[4] != shape[2] || desc[5] != shape[3]
                  || desc[6] != 0 || desc[7] != 0 || owner != (input != nullptr);
    // Synchronize malformed dimensions before calling numroc or allocating.
    if (grid_max(context, invalid) != 0)
    {
        throw std::invalid_argument("Invalid distributed actual-map layout or root ownership");
    }
    // This exploratory dense bridge intentionally bounds every communicated
    // extent by the integer-count interface, including the kernel's 3*m block.
    // Check by division before multiplying; do not rely on allocation failure.
    const int max_count = std::numeric_limits<int>::max();
    const Matrix empty;
    const std::size_t max_storage = empty.max_size();
    invalid = m > max_count / 3 || n > max_count / n || n > max_count / m
              || desc[4] > max_count / grid_rows || desc[5] > max_count / grid_cols;
    if (!invalid)
    {
        const std::size_t square = static_cast<std::size_t>(n) * n;
        const std::size_t rectangular = static_cast<std::size_t>(n) * m;
        invalid = square > max_storage || rectangular > max_storage;
    }
    if (grid_max(context, invalid) != 0)
    {
        throw std::invalid_argument("Distributed actual-map extent exceeds dense integer-count limits");
    }
    const int source = 0;
    PackedShape local;
    local.rows = numroc_(&n, &desc[4], &my_row, &source, &grid_rows);
    local.cols = numroc_(&m, &desc[5], &my_col, &source, &grid_cols);
    invalid = desc[8] < std::max(1, local.rows);
    if (!invalid)
    {
        const int storage_cols = std::max(1, local.cols);
        invalid = desc[8] > max_count / storage_cols;
        if (!invalid)
        {
            local.storage = static_cast<std::size_t>(desc[8]) * storage_cols;
            invalid = local.storage > max_storage
                      || (local.rows > 0 && local.cols > 0 && left.size() < local.storage);
        }
    }
    if (grid_max(context, invalid) != 0)
    {
        throw std::invalid_argument("Invalid distributed actual-map local storage");
    }
    return local;
}

Matrix transform(const int n, const int m, const Matrix& root, const Matrix& coefficients)
{
    const std::size_t square = static_cast<std::size_t>(n) * n;
    const std::size_t rectangular = static_cast<std::size_t>(n) * m;
    if (root.size() != square || coefficients.size() != rectangular)
    {
        throw std::invalid_argument("Invalid actual-map frame transform shape");
    }
    Matrix result(rectangular);
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'N', n, m, n, one, root.data(), n,
                           coefficients.data(), n, zero, result.data(), n);
    for (const Complex& value : result)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::runtime_error("Nonfinite actual-map frame transform");
        }
    }
    return result;
}

void share_report(const int context,
                  const bool owner,
                  const ActualMapDefectStep& step,
                  ActualMapDefectParallelReport& report)
{
    std::array<int, 4> counts{{step.iterations, step.full_cn_factorizations,
                               step.small_factorizations, step.root_cholesky_checks}};
    std::array<double, 3> errors{{step.closure_residual, step.endpoint_gram_error,
                                  step.max_cn_backward_error}};
    broadcast(context, owner, 4, counts.data());
    broadcast(context, owner, 3, errors.data());
    report.iterations = counts[0];
    report.full_cn_factorizations = counts[1];
    report.small_factorizations = counts[2];
    report.root_cholesky_checks = counts[3];
    report.closure_residual = errors[0];
    report.endpoint_gram_error = errors[1];
    report.max_cn_backward_error = errors[2];
}
}

ActualMapDefectParallelResult actual_map_defect_packed_parallel(
    const Parallel_Orbitals& packed_layout,
    const int basis_size,
    const int occupied_count,
    const std::vector<std::complex<double>>& left_coefficients,
    const ActualMapDefectParallelInput* root_input)
{
    const int context = packed_layout.blacs_ctxt;
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    Cblacs_gridinfo(context, &rows, &cols, &my_row, &my_col);
    if (my_row < 0 || my_col < 0 || rows <= 0 || cols <= 0)
    {
        throw std::invalid_argument("Actual-map rank is outside the BLACS grid");
    }
    const bool owner = my_row == 0 && my_col == 0;
    const PackedShape local = validate_layout(packed_layout, basis_size, occupied_count,
                                               rows, cols, my_row, my_col,
                                               left_coefficients, root_input);
    ActualMapDefectParallelResult result;
    Matrix gathered;
    int failed = 0;
    try
    {
        result.coefficients.resize(local.storage);
        const std::size_t dense_size = static_cast<std::size_t>(basis_size) * occupied_count;
        const std::size_t gathered_size = owner ? dense_size : 1;
        gathered.resize(gathered_size);
    }
    catch (...)
    {
        failed = 1;
    }
    if (grid_max(context, failed) != 0)
    {
        throw std::runtime_error("Distributed actual-map allocation failed");
    }
    std::array<int, 9> dense_desc{{1, context, basis_size, occupied_count,
                                   basis_size, occupied_count, 0, 0, basis_size}};
    Complex sentinel(0.0, 0.0);
    const bool empty_shard = local.rows == 0 || local.cols == 0;
    const Complex* source = empty_shard ? &sentinel : left_coefficients.data();
    Complex* gather_source = const_cast<Complex*>(source);
    int* packed_desc = const_cast<int*>(packed_layout.desc_wfc);
    // Cpxgemr2d is also used by gatherPsi/distributePsi. Allocate first so an
    // allocation failure is collective, and keep dense storage only at (0,0).
    Cpxgemr2d(basis_size, occupied_count, gather_source, 1, 1, packed_desc,
              gathered.data(), 1, 1, dense_desc.data(), context);
    ActualMapDefectStep step;
    if (owner)
    {
        try
        {
            const Matrix left_q = transform(basis_size, occupied_count,
                                             root_input->frames.left_root, gathered);
            step = actual_map_defect_step(basis_size, occupied_count, left_q,
                                           root_input->coefficient_generator,
                                           root_input->physical_defect, root_input->frames,
                                           root_input->timestep_ha, root_input->settings);
            gathered = transform(basis_size, occupied_count,
                                   root_input->frames.right_inverse_root, step.endpoint);
        }
        catch (...)
        {
            failed = 1;
        }
    }
    if (grid_max(context, failed) != 0)
    {
        throw std::runtime_error("Distributed actual-map root validation or solve failed");
    }
    share_report(context, owner, step, result.report);
    Cpxgemr2d(basis_size, occupied_count, gathered.data(), 1, 1, dense_desc.data(),
              result.coefficients.data(), 1, 1, packed_desc, context);
    return result;
}
}
#endif
