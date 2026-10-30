#include "actual_map_defect_parallel.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

#ifdef __MPI
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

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

bool actual_grid_owner(const Parallel_Orbitals& layout)
{
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    Cblacs_gridinfo(layout.blacs_ctxt, &rows, &cols, &my_row, &my_col);
    if (rows <= 0 || cols <= 0 || my_row < 0 || my_col < 0)
    {
        throw std::invalid_argument("Actual-map caller rank is outside its BLACS grid");
    }
    const int invalid = layout.get_coord_row() != my_row || layout.get_coord_col() != my_col
                        || layout.dim0 != rows || layout.dim1 != cols;
    if (grid_max(layout.blacs_ctxt, invalid) != 0)
    {
        throw std::invalid_argument("Actual-map cached BLACS coordinates do not match the actual grid");
    }
    return my_row == 0 && my_col == 0;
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

PackedShape validate_frozen_layout(const Parallel_Orbitals& layout, const int n, const int m,
                                    const Matrix& left, const Matrix& midpoint, const Matrix& tangent,
                                    const int call_index, const double h, const GramTangentCayleySettings& settings)
{
    const int context = layout.blacs_ctxt;
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    Cblacs_gridinfo(context, &rows, &cols, &my_row, &my_col);
    const int* desc = layout.desc_wfc;
    int invalid = n <= 0 || m <= 0 || m > n || desc[0] != 1 || desc[1] != context
        || desc[2] != n || desc[3] != m || desc[4] <= 0 || desc[5] <= 0
        || desc[6] != 0 || desc[7] != 0 || call_index < 0 || !std::isfinite(h) || h <= 0.0
        || !std::isfinite(settings.gram_floor) || settings.gram_floor <= 0.0
        || (settings.solver != ActualMapDefectSolver::LowRank
            && settings.solver != ActualMapDefectSolver::DenseReference);
    const double tolerances[] = {settings.tangent_tolerance, settings.factor_tolerance,
                                 settings.linear_tolerance, settings.gram_tolerance};
    for (const double tolerance : tolerances)
    {
        invalid = invalid || !std::isfinite(tolerance) || tolerance <= 0.0 || tolerance >= 1.0;
    }
    if (grid_max(context, invalid) != 0)
    {
        throw std::invalid_argument("Invalid frozen Cayley local metadata or controls");
    }
    // Agree metadata before allocating or calling any PBLAS redistribution.
    // No local row shard is required to be Gram tangent on its own.
    const std::array<int, 6> integers{{n, m, desc[4], desc[5], static_cast<int>(settings.solver), call_index}};
    std::array<int, 6> agreed_integers(integers);
    const bool owner = my_row == 0 && my_col == 0;
    broadcast(context, owner, 6, agreed_integers.data());
    bool identical = true;
    for (std::size_t i = 0; i < integers.size(); ++i)
    {
        identical = identical && integers[i] == agreed_integers[i];
    }
    const std::array<double, 6> controls{{h, settings.gram_floor, settings.tangent_tolerance,
        settings.factor_tolerance, settings.linear_tolerance, settings.gram_tolerance}};
    std::array<double, 6> agreed_controls(controls);
    broadcast(context, owner, 6, agreed_controls.data());
    for (std::size_t i = 0; i < controls.size(); ++i)
    {
        identical = identical && controls[i] == agreed_controls[i];
    }
    if (grid_max(context, identical ? 0 : 1) != 0)
    {
        throw std::invalid_argument("Frozen Cayley metadata differs across grid ranks");
    }
    const int maximum = std::numeric_limits<int>::max();
    invalid = m > maximum / 2 || n > maximum / m || desc[4] > maximum / rows
        || desc[5] > maximum / cols;
    if (!invalid)
    {
        const int rank = 2 * m;
        invalid = n > maximum / rank || rank > maximum / rank
            || (settings.solver == ActualMapDefectSolver::DenseReference && n > maximum / n);
    }
    if (grid_max(context, invalid) != 0)
    {
        throw std::invalid_argument("Frozen Cayley distributed extent exceeds integer-count limits");
    }
    const int source = 0;
    PackedShape local;
    local.rows = numroc_(&n, &desc[4], &my_row, &source, &rows);
    local.cols = numroc_(&m, &desc[5], &my_col, &source, &cols);
    invalid = desc[8] < std::max(1, local.rows) || desc[8] > maximum / std::max(1, local.cols);
    if (!invalid)
    {
        local.storage = static_cast<std::size_t>(desc[8]) * std::max(1, local.cols);
        invalid = local.storage > left.max_size() || local.storage > midpoint.max_size()
            || local.storage > tangent.max_size();
        if (local.rows > 0 && local.cols > 0)
        {
            invalid = invalid || left.size() < local.storage || midpoint.size() < local.storage
                || tangent.size() < local.storage;
            if (!invalid)
            {
                for (int col = 0; col < local.cols; ++col)
                {
                    for (int row = 0; row < local.rows; ++row)
                    {
                        const std::size_t index = row + static_cast<std::size_t>(desc[8]) * col;
                        const Complex values[] = {left[index], midpoint[index], tangent[index]};
                        for (const Complex value : values)
                        {
                            invalid = invalid || !std::isfinite(value.real()) || !std::isfinite(value.imag());
                        }
                    }
                }
            }
        }
    }
    if (grid_max(context, invalid) != 0)
    {
        throw std::invalid_argument("Invalid frozen Cayley active local data or storage");
    }
    return local;
}

void share_frozen_report(const int context, const bool owner, GramTangentCayleyReport& report)
{
    std::array<int, 3> counts{{report.gram_factorizations, report.small_factorizations, report.dense_factorizations}};
    std::array<double, 9> errors{{report.tangent_residual_absolute, report.tangent_residual,
        report.factor_action_residual_absolute, report.factor_action_residual, report.linear_residual_absolute,
        report.linear_backward_error, report.gram_change_absolute, report.gram_change, report.midpoint_gram_deviation}};
    broadcast(context, owner, 3, counts.data());
    broadcast(context, owner, 9, errors.data());
    report.gram_factorizations = counts[0];
    report.small_factorizations = counts[1];
    report.dense_factorizations = counts[2];
    report.tangent_residual_absolute = errors[0];
    report.tangent_residual = errors[1];
    report.factor_action_residual_absolute = errors[2];
    report.factor_action_residual = errors[3];
    report.linear_residual_absolute = errors[4];
    report.linear_backward_error = errors[5];
    report.gram_change_absolute = errors[6];
    report.gram_change = errors[7];
    report.midpoint_gram_deviation = errors[8];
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
    std::array<int, 15> counts{{step.iterations, step.full_cn_factorizations,
        step.small_factorizations, step.root_cholesky_checks, step.map_evaluations,
        step.svd_factorizations, step.last_svd_rank, step.anderson_attempts,
        step.anderson_accepted, step.anderson_rejected, step.history_resets,
        step.damping_backtracks, step.fallback_steps, step.fresh_closure_failures,
        step.correction_retries}};
    std::array<double, 4> errors{{step.closure_residual, step.endpoint_gram_error,
                                  step.max_cn_backward_error, step.correction_scale_used}};
    broadcast(context, owner, 15, counts.data());
    broadcast(context, owner, 4, errors.data());
    report.iterations = counts[0];
    report.full_cn_factorizations = counts[1];
    report.small_factorizations = counts[2];
    report.root_cholesky_checks = counts[3];
    report.map_evaluations = counts[4];
    report.svd_factorizations = counts[5];
    report.last_svd_rank = counts[6];
    report.anderson_attempts = counts[7];
    report.anderson_accepted = counts[8];
    report.anderson_rejected = counts[9];
    report.history_resets = counts[10];
    report.damping_backtracks = counts[11];
    report.fallback_steps = counts[12];
    report.fresh_closure_failures = counts[13];
    report.correction_retries = counts[14];
    report.closure_residual = errors[0];
    report.endpoint_gram_error = errors[1];
    report.max_cn_backward_error = errors[2];
    report.correction_scale_used = errors[3];
}

void require_matching(const Matrix& actual, const Matrix& expected, const double tolerance)
{
    if (actual.size() != expected.size())
    {
        throw std::invalid_argument("Actual-map stage matrix size mismatch");
    }
    double error = 0.0;
    double scale = 0.0;
    for (std::size_t i = 0; i < actual.size(); ++i)
    {
        error = std::hypot(error, std::abs(actual[i] - expected[i]));
        scale = std::hypot(scale, std::abs(expected[i]));
    }
    if (!std::isfinite(error) || !std::isfinite(scale)
        || error > tolerance * std::max(1.0, scale))
    {
        throw std::invalid_argument("Actual-map supplied frame/generator does not match the actual stage");
    }
}
}

void actual_map_defect_require_all(const Parallel_Orbitals& layout, const bool valid, const char* message)
{
    const int failed = valid ? 0 : 1;
    if (grid_max(layout.blacs_ctxt, failed) != 0)
    {
        throw std::invalid_argument(message);
    }
}

Matrix replicate_rt_matrix(const Parallel_Orbitals& layout, const int rows, const int columns,
                           const Matrix& local, const std::array<int, 9>& source, const int call_index)
{
    const int context = layout.blacs_ctxt;
    const bool owner = actual_grid_owner(layout);
    int grid_rows = 0;
    int grid_columns = 0;
    int my_row = 0;
    int my_column = 0;
    Cblacs_gridinfo(context, &grid_rows, &grid_columns, &my_row, &my_column);
    const std::array<int, 11> controls{{rows, columns, call_index, source[0], source[1],
        source[2], source[3], source[4], source[5], source[6], source[7]}};
    std::array<int, 11> agreed(controls);
    broadcast(context, owner, 11, agreed.data());
    bool valid = controls == agreed && rows > 0 && columns > 0 && call_index >= 0
        && source[0] == 1 && source[1] == context && source[2] == rows && source[3] == columns
        && source[4] > 0 && source[5] > 0
        && source[6] >= 0 && source[6] < grid_rows && source[7] >= 0 && source[7] < grid_columns;
    actual_map_defect_require_all(layout, valid, "Inconsistent replicated RT matrix metadata");
    const int maximum = std::numeric_limits<int>::max();
    valid = rows <= maximum / columns && source[4] <= maximum / grid_rows
        && source[5] <= maximum / grid_columns;
    actual_map_defect_require_all(layout, valid, "Replicated RT matrix extent exceeds integer interface");
    const int local_rows = numroc_(&rows, &source[4], &my_row, &source[6], &grid_rows);
    const int local_columns = numroc_(&columns, &source[5], &my_column, &source[7], &grid_columns);
    const int storage_columns = std::max(1, local_columns);
    valid = source[8] >= std::max(1, local_rows) && source[8] <= maximum / storage_columns;
    actual_map_defect_require_all(layout, valid, "Invalid replicated RT matrix local leading dimension");
    const std::size_t storage = static_cast<std::size_t>(source[8]) * storage_columns;
    const bool active = local_rows > 0 && local_columns > 0;
    valid = !active || local.size() >= storage;
    if (valid && active)
    {
        for (int col = 0; col < local_columns; ++col)
        {
            for (int row = 0; row < local_rows; ++row)
            {
                const std::size_t index = static_cast<std::size_t>(col) * source[8] + row;
                valid = valid && std::isfinite(local[index].real()) && std::isfinite(local[index].imag());
            }
        }
    }
    actual_map_defect_require_all(layout, valid, "Invalid replicated RT matrix active storage");
    const int count = rows * columns;
    Matrix result;
    Matrix scratch;
    int allocation_failed = 0;
    try
    {
        result.resize(count);
        scratch.resize(storage);
        if (active)
        {
            for (int col = 0; col < local_columns; ++col)
            {
                const std::size_t offset = static_cast<std::size_t>(col) * source[8];
                std::copy(local.begin() + offset, local.begin() + offset + local_rows, scratch.begin() + offset);
            }
        }
    }
    catch (...)
    {
        allocation_failed = 1;
    }
    actual_map_defect_require_all(layout, allocation_failed == 0, "Replicated RT matrix allocation failed");
    std::array<int, 9> dense{{1, context, rows, columns, rows, columns, 0, 0, rows}};
    std::array<int, 9> descriptor(source);
    Cpxgemr2d(rows, columns, scratch.data(), 1, 1, descriptor.data(), result.data(),
               1, 1, dense.data(), context);
    broadcast(context, owner, count, result.data());
    valid = true;
    for (const Complex& value : result)
    {
        valid = valid && std::isfinite(value.real()) && std::isfinite(value.imag());
    }
    actual_map_defect_require_all(layout, valid, "Nonfinite replicated RT matrix result");
    return result;
}

bool actual_map_defect_collective_enabled(const Parallel_Orbitals& layout, const bool enabled)
{
    const int present = enabled ? 1 : 0;
    const int absent = enabled ? 0 : 1;
    const int any_present = grid_max(layout.blacs_ctxt, present);
    const int any_absent = grid_max(layout.blacs_ctxt, absent);
    if (any_present != 0 && any_absent != 0)
    {
        throw std::invalid_argument("Actual-map caller enablement must agree across the BLACS grid");
    }
    return any_present != 0;
}

void validate_actual_map_defect_call(const Parallel_Orbitals& layout,
                                    const int band_count,
                                    const int basis_size,
                                    const bool supported,
                                    const bool has_midpoint,
                                    const int print_matrix,
                                    const std::vector<int>& selected,
                                    const std::vector<double>& weights,
                                    const double timestep_fs)
{
    const int context = layout.blacs_ctxt;
    const bool owner = actual_grid_owner(layout);
    const bool size_valid = selected.size() <= static_cast<std::size_t>(std::numeric_limits<int>::max());
    actual_map_defect_require_all(layout, size_valid, "Actual-map selection is too large");
    const int count = static_cast<int>(selected.size());
    const int midpoint = has_midpoint ? 1 : 0;
    std::array<int, 6> controls{{band_count, basis_size, count, midpoint, print_matrix, layout.nb}};
    double agreed_timestep = timestep_fs;
    broadcast(context, owner, 6, controls.data());
    broadcast(context, owner, 1, &agreed_timestep);
    const bool valid = supported && band_count > 0 && basis_size > 0 && count > 0
                       && count <= band_count && count <= basis_size
                       && controls[0] == band_count && controls[1] == basis_size
                       && controls[2] == count && controls[3] == midpoint
                       && controls[4] == print_matrix && controls[5] == layout.nb
                       && std::isfinite(timestep_fs) && timestep_fs > 0.0
                       && agreed_timestep == timestep_fs
                       && (weights.empty() || weights.size() == selected.size());
    actual_map_defect_require_all(layout, valid, "Unsupported or inconsistent actual-map caller controls");
    // Validate using the explicitly owned BLACS context before any borrowed
    // descriptor can select a communicator or any local length is copied.
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    Cblacs_gridinfo(context, &rows, &cols, &my_row, &my_col);
    const int max_count = std::numeric_limits<int>::max();
    bool layout_valid = rows > 0 && cols > 0 && my_row >= 0 && my_col >= 0
                        && layout.nb > 0 && layout.nb <= max_count / rows
                        && layout.nb <= max_count / cols
                        && layout.dim0 == rows && layout.dim1 == cols
                        && basis_size <= max_count / basis_size;
    const std::array<const int*, 2> descriptors{{layout.desc, layout.desc_wfc}};
    for (std::size_t index = 0; index < descriptors.size(); ++index)
    {
        const int* descriptor = descriptors[index];
        const int columns = index == 0 ? basis_size : band_count;
        layout_valid = layout_valid && descriptor[0] == 1 && descriptor[1] == context
                       && descriptor[2] == basis_size && descriptor[3] == columns
                       && descriptor[4] == layout.nb && descriptor[5] == layout.nb
                       && descriptor[6] == 0 && descriptor[7] == 0;
    }
    actual_map_defect_require_all(layout, layout_valid, "Invalid actual-map full basis or wavefunction descriptor");
    const int source = 0;
    const int local_rows = numroc_(&basis_size, &layout.nb, &my_row, &source, &rows);
    const int local_cols = numroc_(&basis_size, &layout.nb, &my_col, &source, &cols);
    const int local_bands = numroc_(&band_count, &layout.nb, &my_col, &source, &cols);
    // This CPU evolve path follows the legacy requirement of nonempty H/S
    // shards. Packed occupied RHS columns may still be empty on some ranks.
    layout_valid = local_rows > 0 && local_cols > 0
                   && layout.nrow == local_rows && layout.ncol == local_cols
                   && layout.desc[8] == local_rows && layout.desc_wfc[8] == local_rows
                   && layout.nrow_bands == local_rows && layout.ncol_bands == local_bands
                   && layout.nloc == static_cast<long>(local_rows) * local_cols
                   && layout.nloc_wfc == static_cast<long>(local_rows) * local_bands;
    actual_map_defect_require_all(layout, layout_valid, "Invalid actual-map full local storage metadata");
    std::vector<int> agreed_bands;
    std::vector<double> agreed_weights;
    bool prepared = true;
    try
    {
        agreed_bands = selected;
        agreed_weights.assign(count, 1.0);
        if (!weights.empty())
        {
            agreed_weights = weights;
        }
    }
    catch (...)
    {
        prepared = false;
    }
    actual_map_defect_require_all(layout, prepared, "Actual-map selection allocation failed");
    broadcast(context, owner, count, agreed_bands.data());
    broadcast(context, owner, count, agreed_weights.data());
    bool selection_valid = true;
    for (int i = 0; i < count; ++i)
    {
        const double weight = weights.empty() ? 1.0 : weights[i];
        if (selected[i] < 0 || selected[i] >= band_count || selected[i] != agreed_bands[i]
            || !std::isfinite(weight) || weight <= 0.0 || weight != agreed_weights[i]
            || weight != agreed_weights[0])
        {
            selection_valid = false;
        }
        for (int j = 0; j < i; ++j)
        {
            if (selected[i] == selected[j])
            {
                selection_valid = false;
            }
        }
    }
    actual_map_defect_require_all(layout, selection_valid,
        "Actual-map requires agreed selected columns and equal positive occupations");
}

void validate_actual_map_defect_stage(const Parallel_Orbitals& layout,
                                     const int basis_size,
                                     const ActualMapDefectStageMatrices& matrices,
                                     const double timestep_fs,
                                     const ActualMapDefectParallelInput* root_input)
{
    const int context = layout.blacs_ctxt;
    const bool owner = actual_grid_owner(layout);
    const std::array<const ModuleBase::MatrixBlock<Complex>*, 4> blocks{{
        &matrices.left_overlap, &matrices.stage_hamiltonian,
        &matrices.stage_overlap, &matrices.endpoint_overlap}};
    int agreed_basis = basis_size;
    double agreed_timestep = timestep_fs;
    broadcast(context, owner, 1, &agreed_basis);
    broadcast(context, owner, 1, &agreed_timestep);
    bool valid = basis_size > 0 && basis_size == agreed_basis
                 && std::isfinite(timestep_fs) && timestep_fs > 0.0 && timestep_fs == agreed_timestep
                 && layout.desc[1] == context && layout.desc[2] == basis_size
                 && layout.desc[3] == basis_size && layout.nrow > 0 && layout.ncol > 0
                 && layout.desc[8] == layout.nrow && owner == (root_input != nullptr);
    for (const auto* block : blocks)
    {
        valid = valid && block->p != nullptr && block->desc != nullptr
                && block->row == static_cast<std::size_t>(layout.nrow)
                && block->col == static_cast<std::size_t>(layout.ncol);
        if (block->desc != nullptr)
        {
            valid = valid && std::equal(block->desc, block->desc + 9, layout.desc);
        }
    }
    actual_map_defect_require_all(layout, valid, "Invalid actual-map caller stage descriptors");
    const int max_count = std::numeric_limits<int>::max();
    valid = basis_size <= max_count / basis_size;
    actual_map_defect_require_all(layout, valid, "Actual-map stage exceeds dense integer-count limits");
    std::array<Matrix, 4> gathered;
    bool allocated = true;
    try
    {
        const std::size_t dense_size = static_cast<std::size_t>(basis_size) * basis_size;
        const std::size_t storage = owner ? dense_size : 1;
        for (auto& matrix : gathered)
        {
            matrix.resize(storage);
        }
    }
    catch (...)
    {
        allocated = false;
    }
    actual_map_defect_require_all(layout, allocated, "Actual-map stage allocation failed");
    std::array<int, 9> descriptor{{1, context, basis_size, basis_size,
                                   basis_size, basis_size, 0, 0, basis_size}};
    for (std::size_t i = 0; i < blocks.size(); ++i)
    {
        int* source_descriptor = const_cast<int*>(blocks[i]->desc);
        Cpxgemr2d(basis_size, basis_size, blocks[i]->p, 1, 1, source_descriptor,
                  gathered[i].data(), 1, 1, descriptor.data(), context);
    }
    bool matched = true;
    if (owner)
    {
        try
        {
            const double tolerance = root_input->settings.frame_tolerance;
            const double timestep_ha = timestep_fs / ModuleBase::AU_to_FS;
            const double time_error = std::abs(root_input->timestep_ha - timestep_ha);
            const double roundoff = std::numeric_limits<double>::epsilon() * std::abs(timestep_ha);
            if (!std::isfinite(tolerance) || tolerance <= 0.0
                || !std::isfinite(timestep_ha) || timestep_ha <= 0.0
                || !std::isfinite(time_error) || !std::isfinite(roundoff)
                || !std::isfinite(root_input->timestep_ha) || time_error > roundoff)
            {
                throw std::invalid_argument("Invalid actual-map caller time units or frame tolerance");
            }
            const Matrix left = transform(basis_size, basis_size,
                root_input->frames.left_root, root_input->frames.left_root);
            const Matrix stage = transform(basis_size, basis_size,
                root_input->frames.stage_root, root_input->frames.stage_root);
            const Matrix right = transform(basis_size, basis_size,
                root_input->frames.right_root, root_input->frames.right_root);
            require_matching(left, gathered[0], tolerance);
            require_matching(stage, gathered[2], tolerance);
            require_matching(right, gathered[3], tolerance);
            const Matrix sl = transform(basis_size, basis_size,
                gathered[2], root_input->coefficient_generator);
            Matrix minus_ih(gathered[1]);
            for (Complex& value : minus_ih)
            {
                value *= Complex(0.0, -0.5);
            }
            require_matching(sl, minus_ih, tolerance);
        }
        catch (...)
        {
            matched = false;
        }
    }
    actual_map_defect_require_all(layout, matched,
        "Actual-map input does not match physical left/stage/endpoint matrices or timestep");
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

GramTangentCayleyParallelResult gram_tangent_cayley_packed_parallel(
    const Parallel_Orbitals& layout, const int n, const int m,
    const Matrix& left, const Matrix& midpoint, const Matrix& tangent,
    const int call_index, const double h, const GramTangentCayleySettings& settings)
{
    const bool owner = actual_grid_owner(layout);
    const int context = layout.blacs_ctxt;
    const PackedShape local = validate_frozen_layout(layout, n, m, left, midpoint, tangent, call_index, h, settings);
    GramTangentCayleyParallelResult result;
    std::array<Matrix, 3> dense;
    int failed = 0;
    try
    {
        result.endpoint.resize(local.storage);
        const std::size_t count = owner ? static_cast<std::size_t>(n) * m : 1;
        for (Matrix& values : dense) { values.resize(count); }
    }
    catch (...) { failed = 1; }
    if (grid_max(context, failed) != 0) { throw std::runtime_error("Frozen Cayley collective allocation failed"); }
    std::array<int, 9> dense_desc{{1, context, n, m, n, m, 0, 0, n}};
    Complex sentinel(0.0, 0.0);
    const bool empty = local.rows == 0 || local.cols == 0;
    const Matrix* inputs[] = {&left, &midpoint, &tangent};
    int* packed_desc = const_cast<int*>(layout.desc_wfc);
    for (int i = 0; i < 3; ++i)
    {
        const Complex* source = empty ? &sentinel : inputs[i]->data();
        Cpxgemr2d(n, m, const_cast<Complex*>(source), 1, 1, packed_desc,
                  dense[i].data(), 1, 1, dense_desc.data(), context);
    }
    if (owner)
    {
        try
        {
            const GramTangentCayleyResult solved = gram_tangent_cayley_step(n, m, m, dense[0], dense[1], dense[2], h, settings);
            dense[0] = solved.endpoint;
            result.report = solved.report;
        }
        catch (...) { failed = 1; }
    }
    if (grid_max(context, failed) != 0)
    {
        throw std::runtime_error("Frozen Cayley assembled validation or root solve failed");
    }
    share_frozen_report(context, owner, result.report);
    Cpxgemr2d(n, m, dense[0].data(), 1, 1, dense_desc.data(),
              result.endpoint.data(), 1, 1, packed_desc, context);
    return result;
}
}
#endif

namespace module_rt
{
namespace
{
void checked_work_sum(unsigned long long& sum, const unsigned long long value)
{
    const unsigned long long maximum = std::numeric_limits<unsigned long long>::max();
    if (value > maximum - sum) { throw std::overflow_error("Actual-map work summary counter overflow"); }
    sum += value;
}

void add_report_cost(unsigned long long& sum, const int count)
{
    const unsigned long long value = static_cast<unsigned long long>(count);
    checked_work_sum(sum, value);
}
}

void accumulate_actual_map_defect_report(ActualMapDefectWorkSummary& summary,
                                         const ActualMapDefectParallelReport& report)
{
    const std::array<int, 15> counts{{report.iterations, report.full_cn_factorizations,
        report.small_factorizations, report.root_cholesky_checks, report.map_evaluations,
        report.svd_factorizations, report.last_svd_rank, report.anderson_attempts,
        report.anderson_accepted, report.anderson_rejected, report.history_resets,
        report.damping_backtracks, report.fallback_steps, report.fresh_closure_failures,
        report.correction_retries}};
    for (const int count : counts)
    {
        if (count < 0) { throw std::invalid_argument("Negative actual-map report counter"); }
    }
    if (report.full_cn_factorizations < 1 || report.root_cholesky_checks != 3)
    {
        throw std::invalid_argument("Actual-map work summary requires a complete successful report");
    }
    const std::array<double, 7> residuals{{report.closure_residual, report.endpoint_gram_error,
        report.max_cn_backward_error, summary.max_closure_residual,
        summary.max_endpoint_gram_error, summary.max_cn_backward_error,
        report.correction_scale_used}};
    for (const double residual : residuals)
    {
        if (!std::isfinite(residual) || residual < 0.0)
        {
            throw std::invalid_argument("Invalid actual-map work summary residual");
        }
    }
    if (report.correction_scale_used <= 0.0 || report.correction_scale_used > 1.0
        || summary.min_correction_scale_used <= 0.0 || summary.min_correction_scale_used > 1.0)
    {
        throw std::invalid_argument("Invalid actual-map correction scale report");
    }
    if (summary.max_iterations < 0) { throw std::invalid_argument("Invalid actual-map work summary iterations"); }
    if (summary.max_correction_retries < 0)
    {
        throw std::invalid_argument("Invalid actual-map work summary correction retries");
    }
    ActualMapDefectWorkSummary candidate = summary;
    checked_work_sum(candidate.report_count, 1ULL);
    candidate.max_iterations = std::max(candidate.max_iterations, report.iterations);
    candidate.max_closure_residual = std::max(candidate.max_closure_residual, report.closure_residual);
    candidate.max_endpoint_gram_error = std::max(candidate.max_endpoint_gram_error, report.endpoint_gram_error);
    candidate.max_cn_backward_error = std::max(candidate.max_cn_backward_error, report.max_cn_backward_error);
    candidate.min_correction_scale_used = std::min(candidate.min_correction_scale_used,
                                                    report.correction_scale_used);
    candidate.max_correction_retries = std::max(candidate.max_correction_retries,
                                                report.correction_retries);
    add_report_cost(candidate.full_cn_factorizations, report.full_cn_factorizations);
    add_report_cost(candidate.small_factorizations, report.small_factorizations);
    add_report_cost(candidate.root_cholesky_checks, report.root_cholesky_checks);
    add_report_cost(candidate.map_evaluations, report.map_evaluations);
    add_report_cost(candidate.svd_factorizations, report.svd_factorizations);
    add_report_cost(candidate.anderson_attempts, report.anderson_attempts);
    add_report_cost(candidate.anderson_accepted, report.anderson_accepted);
    add_report_cost(candidate.anderson_rejected, report.anderson_rejected);
    add_report_cost(candidate.history_resets, report.history_resets);
    add_report_cost(candidate.damping_backtracks, report.damping_backtracks);
    add_report_cost(candidate.fallback_steps, report.fallback_steps);
    add_report_cost(candidate.fresh_closure_failures, report.fresh_closure_failures);
    summary = candidate;
}
}
