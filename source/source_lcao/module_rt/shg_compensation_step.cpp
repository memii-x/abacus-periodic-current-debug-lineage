#include "shg_compensation_step.h"

#include "accepted_curvature_time_folding.h"
#include "source_base/module_external/blas_connector.h"

#ifdef __MPI
#include "evolve_psi.h"
#include "middle_hamilt.h"
#include "source_base/constants.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

bool valid_base_settings(const ShgCompensationPreparationSettings& settings)
{
    const std::array<double, 10> positive{{settings.roots.eigenvalue_floor,
        settings.roots.hermitian_tolerance, settings.roots.residual_tolerance,
        settings.jet_tolerance, settings.solve.relative_tolerance,
        settings.solve.relaxation, settings.solve.gram_floor,
        settings.solve.gram_tolerance, settings.solve.frame_tolerance,
        settings.solve.linear_tolerance}};
    for (const double value : positive)
    {
        if (!std::isfinite(value) || value <= 0.0) { return false; }
    }
    return settings.solve.relaxation <= 1.0 && settings.solve.max_iterations > 0
        && settings.solve.max_iterations < std::numeric_limits<int>::max()
        && (settings.solve.solver == ActualMapDefectSolver::DenseReference
            || settings.solve.solver == ActualMapDefectSolver::LowRank)
        && (settings.solve.inner_solver == ActualMapDefectInnerSolver::RelaxedPicard
            || settings.solve.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson);
}

bool valid_anderson_settings(const ActualMapDefectAndersonSettings& settings)
{
    return settings.history_depth > 0 && settings.history_depth <= 8
        && settings.max_backtracks >= 0 && settings.max_backtracks <= 30
        && std::isfinite(settings.svd_relative_cutoff) && settings.svd_relative_cutoff > 0.0
        && settings.svd_relative_cutoff < 1.0
        && std::isfinite(settings.coefficient_l1_limit) && settings.coefficient_l1_limit > 0.0
        && std::isfinite(settings.step_limit) && settings.step_limit >= 1.0
        && std::isfinite(settings.sufficient_decrease) && settings.sufficient_decrease > 0.0
        && settings.sufficient_decrease < 1.0;
}

bool valid_settings(const ShgCompensationPreparationSettings& settings)
{
    if (!valid_base_settings(settings)) { return false; }
    if (settings.solve.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson)
    {
        return valid_anderson_settings(settings.solve.anderson);
    }
    // Unused AA controls, including NaNs, do not change the legacy path.
    return true;
}

bool valid_basis(const int n)
{
    const int maximum = std::numeric_limits<int>::max();
    return n > 0 && n <= maximum / 3 && n <= maximum / n;
}

bool finite_values(const Complex* values, const std::size_t size)
{
    if (values == nullptr) { return false; }
    for (std::size_t i = 0; i < size; ++i)
    {
        if (!std::isfinite(values[i].real()) || !std::isfinite(values[i].imag())) { return false; }
    }
    return true;
}

void validate_matrix(const Matrix& matrix, const std::size_t size)
{
    if (matrix.size() != size || !finite_values(matrix.data(), size))
    {
        throw std::invalid_argument("Invalid sHG compensation dense matrix");
    }
}

Matrix product(const int n, const Matrix& left, const Matrix& right)
{
    Matrix result(left.size());
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'N', n, n, n, one, left.data(), n,
                           right.data(), n, zero, result.data(), n);
    validate_matrix(result, left.size());
    return result;
}

MetricRootJet point_root(const int n, const Matrix& overlap, const MetricRootJetSettings& settings)
{
    std::array<Matrix, 4> constant_metric;
    constant_metric[0] = overlap;
    for (std::size_t order = 1; order < constant_metric.size(); ++order)
    {
        constant_metric[order].assign(overlap.size(), Complex(0.0, 0.0));
    }
    // Only the root value/inverse is consumed. These zero jets describe a
    // constant auxiliary matrix, not physical endpoint time derivatives.
    return metric_root_jet(n, constant_metric, settings);
}
}

ActualMapDefectParallelInput prepare_shg_compensation_dense(
    const int basis_size,
    const AcceptedCurvatureFoldedJets& dense_jets,
    const Matrix& left_s,
    const Matrix& stage_h_ry,
    const Matrix& stage_s,
    const Matrix& right_s,
    const double timestep_ha,
    const ShgCompensationPreparationSettings& settings)
{
    if (!valid_basis(basis_size) || !valid_settings(settings)
        || !std::isfinite(timestep_ha) || timestep_ha <= 0.0
        || !std::isfinite(timestep_ha * timestep_ha * timestep_ha))
    {
        throw std::invalid_argument("Invalid sHG compensation preparation controls");
    }
    const std::size_t square = static_cast<std::size_t>(basis_size) * basis_size;
    validate_matrix(left_s, square);
    validate_matrix(stage_h_ry, square);
    validate_matrix(stage_s, square);
    validate_matrix(right_s, square);
    const auto midpoint = metric_root_from_accepted_curvature(dense_jets, basis_size, settings.roots);
    const auto inverse_midpoint_s = product(basis_size, midpoint.inverse_root, midpoint.inverse_root);
    const auto stage_jet = common_phase_stage_from_accepted_curvature(
        dense_jets, inverse_midpoint_s, dense_jets.overlap.phase_shift,
        dense_jets.hamiltonian.phase_shift, dense_jets.hamiltonian.fixed_phase_second_derivative,
        basis_size, settings.jet_tolerance);
    const auto defect = actual_map_defect_from_accepted_curvature(
        dense_jets, midpoint, stage_jet.stage_quadratic_coefficient,
        basis_size, settings.jet_tolerance);

    auto left_root = point_root(basis_size, left_s, settings.roots);
    auto actual_stage_root = point_root(basis_size, stage_s, settings.roots);
    auto right_root = point_root(basis_size, right_s, settings.roots);
    const auto inverse_stage_s = product(basis_size, actual_stage_root.inverse_root, actual_stage_root.inverse_root);
    auto actual_lc = product(basis_size, inverse_stage_s, stage_h_ry);
    for (Complex& value : actual_lc) { value *= Complex(0.0, -0.5); }
    validate_matrix(actual_lc, square);

    ActualMapDefectParallelInput result;
    result.coefficient_generator = std::move(actual_lc);
    result.physical_defect = defect.defect;
    result.frames.left_root = std::move(left_root.derivatives[0]);
    result.frames.left_inverse_root = std::move(left_root.inverse_root);
    result.frames.stage_root = std::move(actual_stage_root.derivatives[0]);
    result.frames.stage_inverse_root = std::move(actual_stage_root.inverse_root);
    result.frames.right_root = std::move(right_root.derivatives[0]);
    result.frames.right_inverse_root = std::move(right_root.inverse_root);
    result.timestep_ha = timestep_ha;
    result.settings = settings.solve;
    return result;
}

#ifdef __MPI
namespace
{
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

bool validate_controls(const Parallel_Orbitals& layout, const int bands, const int n,
                       const double timestep_fs, const ShgCompensationPreparationSettings& settings)
{
    int rows = 0;
    int cols = 0;
    int my_row = 0;
    int my_col = 0;
    const int context = layout.blacs_ctxt;
    Cblacs_gridinfo(context, &rows, &cols, &my_row, &my_col);
    // A valid common BLACS context is a caller precondition: no collective
    // can recover a rank which is outside that communicator.
    if (rows <= 0 || cols <= 0 || my_row < 0 || my_col < 0)
    {
        throw std::invalid_argument("sHG compensation rank is outside its BLACS grid");
    }
    const bool owner = my_row == 0 && my_col == 0;
    const int solver = static_cast<int>(settings.solve.solver);
    const int inner_solver = static_cast<int>(settings.solve.inner_solver);
    const std::array<int, 6> controls{{bands, n, layout.nb, settings.solve.max_iterations, solver, inner_solver}};
    auto agreed_controls = controls;
    broadcast(context, owner, 6, agreed_controls.data());
    const std::array<double, 11> scalars{{timestep_fs, settings.roots.eigenvalue_floor,
        settings.roots.hermitian_tolerance, settings.roots.residual_tolerance,
        settings.jet_tolerance, settings.solve.relative_tolerance, settings.solve.relaxation,
        settings.solve.gram_floor, settings.solve.gram_tolerance,
        settings.solve.frame_tolerance, settings.solve.linear_tolerance}};
    auto agreed_scalars = scalars;
    broadcast(context, owner, 11, agreed_scalars.data());
    const int maximum = std::numeric_limits<int>::max();
    bool valid = controls == agreed_controls && scalars == agreed_scalars
        && valid_basis(n) && bands > 0 && bands <= n && valid_base_settings(settings)
        && std::isfinite(timestep_fs) && timestep_fs > 0.0
        && layout.dim0 == rows && layout.dim1 == cols
        && layout.get_coord_row() == my_row && layout.get_coord_col() == my_col
        && layout.nb > 0 && layout.nb <= maximum / rows && layout.nb <= maximum / cols;
    const int* desc = layout.desc;
    valid = valid && desc[0] == 1 && desc[1] == context && desc[2] == n && desc[3] == n
        && desc[4] == layout.nb && desc[5] == layout.nb && desc[6] == 0 && desc[7] == 0;
    actual_map_defect_require_all(layout, valid, "Inconsistent sHG compensation controls or descriptor");
    // The inner enum is valid and agreed before any rank chooses this branch.
    if (settings.solve.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson)
    {
        const auto& aa = settings.solve.anderson;
        const std::array<int, 2> aa_controls{{aa.history_depth, aa.max_backtracks}};
        auto agreed_aa_controls = aa_controls;
        const std::array<double, 4> aa_scalars{{aa.svd_relative_cutoff, aa.coefficient_l1_limit,
                                             aa.step_limit, aa.sufficient_decrease}};
        auto agreed_aa_scalars = aa_scalars;
        broadcast(context, owner, 2, agreed_aa_controls.data());
        broadcast(context, owner, 4, agreed_aa_scalars.data());
        valid = aa_controls == agreed_aa_controls && aa_scalars == agreed_aa_scalars
            && valid_anderson_settings(aa);
        actual_map_defect_require_all(layout, valid, "Inconsistent sHG Anderson controls");
    }
    const int source = 0;
    const int local_rows = numroc_(&n, &layout.nb, &my_row, &source, &rows);
    const int local_cols = numroc_(&n, &layout.nb, &my_col, &source, &cols);
    const std::size_t count = static_cast<std::size_t>(local_rows) * local_cols;
    valid = local_rows > 0 && local_cols > 0 && layout.nrow == local_rows && layout.ncol == local_cols
        && layout.nloc == count && desc[8] == local_rows && count <= Matrix().max_size();
    actual_map_defect_require_all(layout, valid, "sHG compensation requires nonempty unpadded H/S shards");
    return owner;
}

bool valid_block(const ModuleBase::MatrixBlock<Complex>& block, const Parallel_Orbitals& layout)
{
    return block.p != nullptr && block.desc != nullptr
        && block.row == static_cast<std::size_t>(layout.nrow)
        && block.col == static_cast<std::size_t>(layout.ncol)
        && std::equal(block.desc, block.desc + 9, layout.desc);
}
}

MidpointMatrices PreparedShgCompensationStep::midpoint(const Parallel_Orbitals& layout)
{
    const std::size_t rows = layout.nrow;
    const std::size_t cols = layout.ncol;
    MidpointMatrices result;
    result.h = {stage_h_ry.data(), rows, cols, layout.desc};
    result.s = {stage_s.data(), rows, cols, layout.desc};
    return result;
}

ActualMapDefectCallerContext PreparedShgCompensationStep::context(const Parallel_Orbitals& layout)
{
    const std::size_t rows = layout.nrow;
    const std::size_t cols = layout.ncol;
    ActualMapDefectCallerContext result;
    result.root_input = root_input.get();
    result.left_overlap = {left_s.data(), rows, cols, layout.desc};
    result.report = &report;
    return result;
}

PreparedShgCompensationStep prepare_shg_compensation_step(
    const Parallel_Orbitals& layout,
    const int band_count,
    const int basis_size,
    const AcceptedCurvatureFoldedJets& local_jets,
    const EndpointMatrices& current_common_phase,
    const Complex* previous_h,
    const Complex* previous_s,
    const ModuleBase::MatrixBlock<Complex>& physical_left_s,
    const ModuleBase::MatrixBlock<Complex>& physical_right_s,
    const double timestep_fs,
    const ShgCompensationPreparationSettings& settings,
    std::ofstream& log)
{
    const bool owner = validate_controls(layout, band_count, basis_size, timestep_fs, settings);
    const std::size_t local_size = layout.nloc;
    const std::array<const Matrix*, 10> jets{{&local_jets.hamiltonian.total_derivatives[0],
        &local_jets.hamiltonian.total_derivatives[1], &local_jets.hamiltonian.total_derivatives[2],
        &local_jets.overlap.total_derivatives[0], &local_jets.overlap.total_derivatives[1],
        &local_jets.overlap.total_derivatives[2], &local_jets.overlap_third.third_derivative,
        &local_jets.hamiltonian.fixed_phase_second_derivative,
        &local_jets.hamiltonian.phase_shift, &local_jets.overlap.phase_shift}};
    bool valid = valid_block(current_common_phase.h, layout) && valid_block(current_common_phase.s, layout)
        && valid_block(physical_left_s, layout) && valid_block(physical_right_s, layout)
        && finite_values(previous_h, local_size) && finite_values(previous_s, local_size);
    const std::array<const Complex*, 4> input_values{{current_common_phase.h.p, current_common_phase.s.p,
        physical_left_s.p, physical_right_s.p}};
    for (const auto* values : input_values) { valid = valid && finite_values(values, local_size); }
    for (const auto* jet : jets)
    {
        valid = valid && jet->size() == local_size && finite_values(jet->data(), local_size);
    }
    actual_map_defect_require_all(layout, valid, "Invalid sHG compensation local matrices or jets");
    const double timestep_ha = timestep_fs / ModuleBase::AU_to_FS;
    valid = std::isfinite(timestep_ha) && timestep_ha > 0.0
        && std::isfinite(timestep_ha * timestep_ha * timestep_ha);
    actual_map_defect_require_all(layout, valid, "Invalid sHG compensation atomic timestep");

    PreparedShgCompensationStep result;
    std::array<Matrix, 14> gathered;
    bool allocated = true;
    try
    {
        result.stage_h_ry.assign(current_common_phase.h.p, current_common_phase.h.p + local_size);
        result.stage_s.assign(current_common_phase.s.p, current_common_phase.s.p + local_size);
        result.left_s.assign(physical_left_s.p, physical_left_s.p + local_size);
        const std::size_t square = static_cast<std::size_t>(basis_size) * basis_size;
        const std::size_t storage = owner ? square : 1;
        for (auto& matrix : gathered) { matrix.resize(storage); }
    }
    catch (...) { allocated = false; }
    actual_map_defect_require_all(layout, allocated, "sHG compensation preparation allocation failed");
    bool stage_ready = true;
    try
    {
        const int print_matrix = 0;
        half_Hmatrix(&layout, band_count, basis_size, result.stage_h_ry.data(), result.stage_s.data(),
                       previous_h, previous_s, log, print_matrix);
    }
    catch (...) { stage_ready = false; }
    stage_ready = stage_ready && finite_values(result.stage_h_ry.data(), local_size)
        && finite_values(result.stage_s.data(), local_size);
    actual_map_defect_require_all(layout, stage_ready, "sHG compensation arithmetic stage failed");

    const int context = layout.blacs_ctxt;
    std::array<int, 9> dense_desc{{1, context, basis_size, basis_size,
        basis_size, basis_size, 0, 0, basis_size}};
    int* local_desc = const_cast<int*>(layout.desc);
    for (std::size_t index = 0; index < jets.size(); ++index)
    {
        Complex* values = const_cast<Complex*>(jets[index]->data());
        Cpxgemr2d(basis_size, basis_size, values, 1, 1, local_desc,
                  gathered[index].data(), 1, 1, dense_desc.data(), context);
    }
    const std::array<const Complex*, 4> stage_values{{result.left_s.data(), result.stage_h_ry.data(),
        result.stage_s.data(), physical_right_s.p}};
    for (std::size_t index = 0; index < stage_values.size(); ++index)
    {
        Complex* values = const_cast<Complex*>(stage_values[index]);
        Cpxgemr2d(basis_size, basis_size, values, 1, 1, local_desc,
                  gathered[index + jets.size()].data(), 1, 1, dense_desc.data(), context);
    }
    bool prepared = true;
    if (owner)
    {
        try
        {
            AcceptedCurvatureFoldedJets dense;
            for (std::size_t order = 0; order < 3; ++order)
            {
                dense.hamiltonian.total_derivatives[order] = std::move(gathered[order]);
                dense.overlap.total_derivatives[order] = std::move(gathered[order + 3]);
            }
            dense.overlap_third.third_derivative = std::move(gathered[6]);
            dense.hamiltonian.fixed_phase_second_derivative = std::move(gathered[7]);
            dense.hamiltonian.phase_shift = std::move(gathered[8]);
            dense.overlap.phase_shift = std::move(gathered[9]);
            auto input = prepare_shg_compensation_dense(basis_size, dense, gathered[10], gathered[11],
                gathered[12], gathered[13], timestep_ha, settings);
            result.root_input.reset(new ActualMapDefectParallelInput);
            *result.root_input = std::move(input);
        }
        catch (...) { prepared = false; }
    }
    actual_map_defect_require_all(layout, prepared, "sHG compensation root preparation failed");
    return result;
}
#endif
}
