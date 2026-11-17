#include "all_k_pt_midpoint.h"

#ifdef __MPI
#include "actual_map_defect_parallel.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/blas_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

extern "C" void dgesvd_(const char*, const char*, const int*, const int*, double*, const int*,
    double*, double*, const int*, double*, const int*, double*, const int*, int*);

namespace module_rt
{
namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

void require(const bool valid, const char* text)
{
    if (!valid) { throw std::runtime_error(text); }
}

bool finite(const Matrix& a)
{
    for (const Complex value : a)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) { return false; }
    }
    return true;
}

double norm(const Matrix& a)
{
    double value = 0.0;
    for (const Complex item : a) { value = std::hypot(value, std::abs(item)); }
    require(std::isfinite(value), "All-k midpoint norm overflow");
    return value;
}

void count(int& value, const int increment = 1)
{
    require(increment >= 0 && value <= std::numeric_limits<int>::max() - increment,
        "All-k midpoint work counter overflow");
    value += increment;
}

Matrix difference(const Matrix& a, const Matrix& b)
{
    Matrix result(a);
    for (std::size_t i = 0; i < result.size(); ++i) { result[i] -= b[i]; }
    require(finite(result), "Nonfinite all-k midpoint difference");
    return result;
}

int flag_max(const int context, int flag)
{
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    Cigamx2d(context, scope, topology, 1, 1, &flag, 1, &row, &col, -1, -1, -1);
    return flag;
}

void all_require(const Parallel_Orbitals& grid, const bool valid, const char* text)
{
    const int failure = valid ? 0 : 1;
    if (flag_max(grid.blacs_ctxt, failure) != 0) { throw std::runtime_error(text); }
}

template <typename T>
void broadcast(const Parallel_Orbitals& grid, const bool owner, T* values, const int size)
{
    char scope[] = "All";
    char topology[] = " ";
    if (owner) { Cxgebs2d(grid.blacs_ctxt, scope, topology, size, 1, values, size); }
    else { Cxgebr2d(grid.blacs_ctxt, scope, topology, size, 1, values, size, 0, 0); }
}

template <typename Action>
void root_task(const Parallel_Orbitals& grid, const bool owner, const Action& action, const char* text)
{
    bool valid = true;
    if (owner)
    {
        try { action(); }
        catch (...) { valid = false; }
    }
    all_require(grid, valid, text);
}

Matrix flatten(const AllKPtBlocks& blocks)
{
    Matrix result;
    for (const Matrix& block : blocks) { result.insert(result.end(), block.begin(), block.end()); }
    return result;
}

AllKPtBlocks unpack(const Matrix& flat, const int n, const std::vector<int>& m)
{
    AllKPtBlocks result(m.size());
    std::size_t offset = 0;
    for (std::size_t k = 0; k < m.size(); ++k)
    {
        const std::size_t size = static_cast<std::size_t>(n) * m[k];
        result[k].assign(flat.begin() + offset, flat.begin() + offset + size);
        offset += size;
    }
    return result;
}

AllKPtBlocks replicate(const Parallel_Orbitals& grid, const bool owner, const int n,
    const std::vector<int>& m, const AllKPtBlocks& root_values, AllKPtMidpointReport& report)
{
    AllKPtBlocks result;
    bool valid = true;
    try { result.resize(m.size()); }
    catch (...) { valid = false; }
    all_require(grid, valid, "All-k midpoint replication allocation failed");
    const Matrix empty;
    for (std::size_t k = 0; k < m.size(); ++k)
    {
        all_require(grid, report.replicated_blocks < std::numeric_limits<int>::max(), "All-k midpoint tag overflow");
        const Matrix* source = &empty;
        if (owner) { source = &root_values[k]; }
        const std::array<int,9> descriptor{{1,grid.blacs_ctxt,n,m[k],n,m[k],0,0,n}};
        result[k] = replicate_rt_matrix(grid,n,m[k],*source,descriptor,report.replicated_blocks);
        count(report.replicated_blocks);
    }
    return result;
}

Matrix gram(const int n, const int m, const Matrix& q)
{
    Matrix result(static_cast<std::size_t>(m) * m);
    const Complex one(1.0,0.0);
    const Complex zero(0.0,0.0);
    BlasConnector::gemm_cm('C','N',m,m,n,one,q.data(),n,q.data(),n,zero,result.data(),m);
    require(finite(result), "All-k midpoint Gram overflow");
    return result;
}

struct Evaluation
{
    AllKPtBlocks mapped;
    AllKPtBlocks velocity;
};

Matrix solver_residual(const AllKPtBlocks& left, const AllKPtBlocks& point,
    const Evaluation& evaluation, const double h, const bool original_equation)
{
    const Matrix flat_point = flatten(point);
    if (!original_equation)
    {
        const Matrix flat_mapped = flatten(evaluation.mapped);
        return difference(flat_mapped,flat_point);
    }
    const Matrix flat_left = flatten(left);
    Matrix result = difference(flat_left,flat_point);
    const Matrix velocity = flatten(evaluation.velocity);
    for (std::size_t i = 0; i < result.size(); ++i) { result[i] += h*velocity[i]; }
    return result;
}

void residual_metric(AllKPtResidual& result, const std::vector<double>& absolute,
                     const std::vector<double>& scale, const double joint_scale)
{
    require(std::isfinite(joint_scale), "All-k midpoint joint residual scale overflow");
    result.absolute = absolute;
    result.scaled.resize(absolute.size());
    result.joint_absolute = 0.0;
    result.max_scaled = 0.0;
    for (std::size_t k = 0; k < absolute.size(); ++k)
    {
        require(std::isfinite(scale[k]), "All-k midpoint per-k residual scale overflow");
        result.scaled[k] = absolute[k] / std::max(1.0,scale[k]);
        result.max_scaled = std::max(result.max_scaled,result.scaled[k]);
        result.joint_absolute = std::hypot(result.joint_absolute,absolute[k]);
    }
    require(std::isfinite(result.joint_absolute), "All-k midpoint residual overflow");
    result.joint_scaled = result.joint_absolute / std::max(1.0,joint_scale);
}

void measure(const int n, const std::vector<int>& m, const AllKPtBlocks& left,
    const AllKPtBlocks& endpoint, const Evaluation& evaluation, const double h,
    AllKPtMidpointReport& report, const bool complete)
{
    std::vector<double> map(m.size());
    std::vector<double> equation(m.size());
    std::vector<double> gram_error(m.size());
    std::vector<double> map_scale(m.size());
    std::vector<double> equation_scale(m.size());
    std::vector<double> gram_scale(m.size());
    double left_norm = 0.0;
    double endpoint_norm = 0.0;
    double velocity_norm = 0.0;
    double left_gram_norm = 0.0;
    for (std::size_t k = 0; k < m.size(); ++k)
    {
        map[k] = norm(difference(evaluation.mapped[k],endpoint[k]));
        const double l = norm(left[k]);
        const double e = norm(endpoint[k]);
        left_norm = std::hypot(left_norm,l);
        endpoint_norm = std::hypot(endpoint_norm,e);
        map_scale[k] = l + e;
        const double v = norm(evaluation.velocity[k]);
        velocity_norm = std::hypot(velocity_norm,v);
        Matrix residual = difference(endpoint[k],left[k]);
        for (std::size_t i = 0; i < residual.size(); ++i) { residual[i] -= h * evaluation.velocity[k][i]; }
        // Use the provider V directly, never its factor reconstruction X*mid.
        require(finite(residual), "All-k midpoint original equation overflow");
        equation[k] = norm(residual);
        equation_scale[k] = l + e + h*v;
        if (!complete) { continue; }
        const Matrix gleft = gram(n,m[k],left[k]);
        const Matrix gend = gram(n,m[k],endpoint[k]);
        gram_error[k] = norm(difference(gend,gleft));
        gram_scale[k] = norm(gleft);
        left_gram_norm = std::hypot(left_gram_norm,gram_scale[k]);
    }
    residual_metric(report.map,map,map_scale,left_norm+endpoint_norm);
    residual_metric(report.equation,equation,equation_scale,left_norm+endpoint_norm+h*velocity_norm);
    if (complete)
    {
        residual_metric(report.gram,gram_error,gram_scale,left_gram_norm);
    }
}

bool passes(const AllKPtResidual& residual, const double tolerance)
{
    return residual.max_scaled <= tolerance && residual.joint_scaled <= tolerance;
}

std::vector<double> least_squares(const std::vector<Matrix>& columns, const Matrix& residual,
    const ActualMapDefectAndersonSettings& settings, AllKPtMidpointReport& report)
{
    const int rows = static_cast<int>(2 * residual.size());
    const int count_columns = static_cast<int>(columns.size());
    const std::size_t storage = static_cast<std::size_t>(rows) * count_columns;
    require(rows > 0 && count_columns > 0 && count_columns <= rows
        && storage <= static_cast<std::size_t>(std::numeric_limits<int>::max()), "All-k AA SVD extent invalid");
    double scale = norm(residual);
    for (const Matrix& column : columns) { scale = std::max(scale,norm(column)); }
    require(std::isfinite(scale) && scale > 0.0, "All-k AA residual scale invalid");
    std::vector<double> a(storage);
    std::vector<double> rhs(rows);
    const auto fill = [&]() {
        for (int col = 0; col < count_columns; ++col)
        {
            for (std::size_t i = 0; i < residual.size(); ++i)
            {
                a[static_cast<std::size_t>(col)*rows+i] = columns[col][i].real()/scale;
                a[static_cast<std::size_t>(col)*rows+residual.size()+i] = columns[col][i].imag()/scale;
            }
        }
    };
    fill();
    for (std::size_t i = 0; i < residual.size(); ++i)
    {
        rhs[i] = residual[i].real()/scale;
        rhs[residual.size()+i] = residual[i].imag()/scale;
    }
    std::vector<double> singular(count_columns);
    std::vector<double> u(storage);
    std::vector<double> vt(static_cast<std::size_t>(count_columns)*count_columns);
    const char thin = 'S';
    int workspace_size = -1;
    double query = 0.0;
    int info = 0;
    dgesvd_(&thin,&thin,&rows,&count_columns,a.data(),&rows,singular.data(),u.data(),&rows,
        vt.data(),&count_columns,&query,&workspace_size,&info);
    require(info == 0 && std::isfinite(query) && query >= 1.0
        && query <= std::numeric_limits<int>::max(), "All-k AA SVD workspace query failed");
    workspace_size = static_cast<int>(std::ceil(query));
    std::vector<double> work(workspace_size);
    fill();
    count(report.svd_factorizations);
    dgesvd_(&thin,&thin,&rows,&count_columns,a.data(),&rows,singular.data(),u.data(),&rows,
        vt.data(),&count_columns,work.data(),&workspace_size,&info);
    require(info == 0, "All-k AA SVD failed");
    for (const double item : singular) { require(std::isfinite(item) && item >= 0.0,"All-k AA invalid singular value"); }
    for (const double item : u) { require(std::isfinite(item),"All-k AA invalid left singular vector"); }
    for (const double item : vt) { require(std::isfinite(item),"All-k AA invalid right singular vector"); }
    const double cutoff = settings.svd_relative_cutoff * singular.front();
    require(std::isfinite(cutoff), "All-k AA singular cutoff overflow");
    std::vector<double> coefficients(count_columns);
    report.last_svd_rank = 0;
    for (int mode = 0; mode < count_columns; ++mode)
    {
        if (singular[mode] <= cutoff) { continue; }
        double projection = 0.0;
        for (int i = 0; i < rows; ++i) { projection += u[i+mode*rows] * rhs[i]; }
        const double weight = projection / singular[mode];
        require(std::isfinite(weight), "All-k AA coefficient overflow");
        for (int col = 0; col < count_columns; ++col) { coefficients[col] += vt[mode+col*count_columns]*weight; }
        ++report.last_svd_rank;
    }
    return coefficients;
}

bool aa_proposal(const Matrix& point, const Matrix& residual, const double beta, const double old_step,
    const std::vector<Matrix>& points, const std::vector<Matrix>& residuals,
    const Matrix& base_step, const std::function<Matrix(const Matrix&)>& precondition,
    const ActualMapDefectAndersonSettings& settings, AllKPtMidpointReport& report, Matrix& proposal)
{
    std::vector<Matrix> ds;
    std::vector<Matrix> dr;
    for (std::size_t i = 1; i < points.size(); ++i)
    {
        ds.push_back(difference(points[i],points[i-1]));
        dr.push_back(difference(residuals[i],residuals[i-1]));
    }
    const auto gamma = least_squares(dr,residual,settings,report);
    double l1 = 0.0;
    for (const double coefficient : gamma) { l1 += std::abs(coefficient); }
    if (report.last_svd_rank == 0 || !std::isfinite(l1) || l1 > settings.coefficient_l1_limit) { return false; }
    proposal = point;
    if (precondition)
    {
        Matrix remainder = residual;
        for (std::size_t j = 0; j < gamma.size(); ++j)
        {
            for (std::size_t i = 0; i < remainder.size(); ++i) { remainder[i] -= gamma[j]*dr[j][i]; }
        }
        const Matrix mixed_step = precondition(remainder);
        for (std::size_t i = 0; i < point.size(); ++i)
        {
            proposal[i] += beta*mixed_step[i];
            for (std::size_t j = 0; j < gamma.size(); ++j) { proposal[i] -= gamma[j]*ds[j][i]; }
        }
    }
    else
    {
        for (std::size_t i = 0; i < point.size(); ++i)
        {
            proposal[i] += beta*residual[i];
            for (std::size_t j = 0; j < gamma.size(); ++j) { proposal[i] -= gamma[j]*(ds[j][i]+beta*dr[j][i]); }
        }
    }
    if (!finite(proposal)) { return false; }
    const double bound = settings.step_limit * std::max(beta*norm(base_step),old_step);
    return std::isfinite(bound) && norm(difference(proposal,point)) <= bound;
}

void share_report(const Parallel_Orbitals& grid, const bool owner, const std::size_t nk, AllKPtMidpointReport& report)
{
    std::array<int,21> integers{{report.iterations,report.stage_evaluations,report.fresh_evaluations,
        report.fresh_failures,report.svd_factorizations,report.last_svd_rank,report.anderson_attempts,
        report.anderson_accepted,report.anderson_rejected,report.history_resets,report.picard_steps,
        report.backtracks,report.input_gram_factorizations,report.cayley_gram_factorizations,
        report.cayley_small_factorizations,report.cayley_dense_factorizations,report.replicated_blocks,
        report.fresh_verified ? 1 : 0,report.provider_repeat_measured ? 1 : 0,
        report.preconditioner_enabled ? 1 : 0,report.preconditioner_evaluations}};
    broadcast(grid,owner,integers.data(),21);
    report.iterations=integers[0]; report.stage_evaluations=integers[1]; report.fresh_evaluations=integers[2];
    report.fresh_failures=integers[3]; report.svd_factorizations=integers[4]; report.last_svd_rank=integers[5];
    report.anderson_attempts=integers[6]; report.anderson_accepted=integers[7]; report.anderson_rejected=integers[8];
    report.history_resets=integers[9]; report.picard_steps=integers[10]; report.backtracks=integers[11];
    report.input_gram_factorizations=integers[12]; report.cayley_gram_factorizations=integers[13];
    report.cayley_small_factorizations=integers[14]; report.cayley_dense_factorizations=integers[15];
    report.replicated_blocks=integers[16]; report.fresh_verified=integers[17]!=0;
    report.provider_repeat_measured=integers[18]!=0;
    report.preconditioner_enabled=integers[19]!=0;
    report.preconditioner_evaluations=integers[20];
    const std::array<AllKPtResidual*,5> residuals{{&report.map,&report.equation,&report.gram,
        &report.provider_repeat_map,&report.provider_repeat_equation}};
    for (auto* residual : residuals)
    {
        bool valid = true;
        try { residual->absolute.resize(nk); residual->scaled.resize(nk); }
        catch (...) { valid = false; }
        all_require(grid,valid,"All-k midpoint report allocation failed");
        std::array<double,3> summary{{residual->joint_absolute,residual->joint_scaled,residual->max_scaled}};
        broadcast(grid,owner,summary.data(),3);
        broadcast(grid,owner,residual->absolute.data(),static_cast<int>(nk));
        broadcast(grid,owner,residual->scaled.data(),static_cast<int>(nk));
        residual->joint_absolute=summary[0]; residual->joint_scaled=summary[1]; residual->max_scaled=summary[2];
    }
}

std::string exhaustion_detail(const Parallel_Orbitals& grid, const bool owner, const std::size_t nk,
    AllKPtMidpointReport& report, std::array<double,4> trend,
    const AllKPtMidpointSettings& settings, const char* reason, const char* point)
{
    share_report(grid,owner,nk,report);
    broadcast(grid,owner,trend.data(),4);
    std::ostringstream out;
    out << std::setprecision(17) << reason << "; diagnostic_point=" << point
        << " iterations=" << report.iterations << " provider_evaluations=" << report.stage_evaluations
        << " fresh_evaluations=" << report.fresh_evaluations << " fresh_failures=" << report.fresh_failures
        << " fresh_verified=" << report.fresh_verified
        << " preconditioned=" << report.preconditioner_enabled
        << " preconditioner_evaluations=" << report.preconditioner_evaluations
        << " repeat_measured=" << report.provider_repeat_measured
        << " repeat_map_max=" << report.provider_repeat_map.max_scaled
        << " repeat_map_joint=" << report.provider_repeat_map.joint_scaled
        << " repeat_equation_max=" << report.provider_repeat_equation.max_scaled
        << " repeat_equation_joint=" << report.provider_repeat_equation.joint_scaled
        << " initial_map_max=" << trend[0] << " initial_map_joint=" << trend[1]
        << " best_checked_map_max=" << trend[2] << " best_checked_map_joint=" << trend[3]
        << " map_max=" << report.map.max_scaled << " map_joint=" << report.map.joint_scaled
        << " equation_max=" << report.equation.max_scaled << " equation_joint=" << report.equation.joint_scaled
        << " gram_max=" << report.gram.max_scaled << " gram_joint=" << report.gram.joint_scaled
        << " map_limit=" << settings.map_tolerance << " equation_limit=" << settings.equation_tolerance
        << " gram_limit=" << settings.gram_tolerance
        << " anderson_attempts=" << report.anderson_attempts << " anderson_accepted=" << report.anderson_accepted
        << " anderson_rejected=" << report.anderson_rejected << " picard_steps=" << report.picard_steps
        << " backtracks=" << report.backtracks;
    return out.str();
}
}

namespace
{
AllKPtMidpointResult solve_all_k_pt_midpoint_impl(const Parallel_Orbitals& grid, const int n,
    const std::vector<int>& m, const AllKPtBlocks& supplied_left,
    const AllKPtBlocks* initial_guess, const double h,
    const AllKPtStageCallback& provider, const AllKPtResidualPreconditioner& preconditioner,
    const AllKPtMidpointSettings& settings)
{
    int rows = 0;
    int columns = 0;
    int my_row = 0;
    int my_column = 0;
    Cblacs_gridinfo(grid.blacs_ctxt,&rows,&columns,&my_row,&my_column);
    require(rows > 0 && columns > 0 && my_row >= 0 && my_column >= 0,
        "All-k midpoint requires membership in an established valid BLACS grid");
    const bool owner = my_row == 0 && my_column == 0;
    bool valid = grid.dim0 == rows && grid.dim1 == columns
        && grid.get_coord_row() == my_row && grid.get_coord_col() == my_column;
    const int maximum = std::numeric_limits<int>::max();
    valid = valid && n > 0 && !m.empty() && m.size() <= static_cast<std::size_t>(maximum)
        && supplied_left.size() == m.size() && static_cast<bool>(provider)
        && (!initial_guess || initial_guess->size() == m.size())
        && settings.max_iterations > 0 && settings.max_iterations <= 100000
        && (settings.inner_solver == ActualMapDefectInnerSolver::RelaxedPicard
            || settings.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson)
        && (settings.cayley.solver == ActualMapDefectSolver::LowRank
            || settings.cayley.solver == ActualMapDefectSolver::DenseReference)
        && settings.anderson.history_depth > 0 && settings.anderson.history_depth <= 8
        && settings.anderson.max_backtracks >= 0 && settings.anderson.max_backtracks <= 30;
    const double controls[] = {h,settings.relaxation,settings.map_tolerance,settings.equation_tolerance,
        settings.gram_tolerance,settings.anderson.svd_relative_cutoff,settings.anderson.coefficient_l1_limit,
        settings.anderson.step_limit,settings.anderson.sufficient_decrease,settings.cayley.gram_floor,
        settings.cayley.tangent_tolerance,settings.cayley.factor_tolerance,
        settings.cayley.linear_tolerance,settings.cayley.gram_tolerance};
    for (const double value : controls) { valid = valid && std::isfinite(value) && value > 0.0; }
    valid = valid && settings.relaxation <= 1.0 && settings.map_tolerance < 1.0
        && settings.equation_tolerance < 1.0 && settings.gram_tolerance < 1.0
        && settings.anderson.svd_relative_cutoff < 1.0 && settings.anderson.step_limit >= 1.0
        && settings.anderson.sufficient_decrease < 1.0 && settings.cayley.tangent_tolerance < 1.0
        && settings.cayley.factor_tolerance < 1.0 && settings.cayley.linear_tolerance < 1.0
        && settings.cayley.gram_tolerance < 1.0;
    std::size_t packed = 0;
    if (valid)
    {
        for (std::size_t k = 0; k < m.size(); ++k)
        {
            valid = valid && m[k] > 0 && m[k] <= n && m[k] <= maximum/2;
            if (!valid) { break; }
            const std::size_t count_entries = static_cast<std::size_t>(n)*m[k];
            valid = count_entries <= static_cast<std::size_t>(maximum/2)
                && packed <= static_cast<std::size_t>(maximum/2)-count_entries
                && supplied_left[k].size() == count_entries && finite(supplied_left[k]);
            if (initial_guess)
            {
                valid = valid && (*initial_guess)[k].size() == count_entries && finite((*initial_guess)[k]);
            }
            if (!valid) { break; }
            packed += count_entries;
            const int rank = 2*m[k];
            valid = n <= maximum/rank && rank <= maximum/rank;
            if (settings.cayley.solver == ActualMapDefectSolver::DenseReference) { valid = valid && n <= maximum/n; }
        }
        if (valid)
        {
            const std::size_t real_rows = 2*packed;
            const std::size_t depth = std::min(static_cast<std::size_t>(settings.anderson.history_depth),real_rows);
            valid = depth > 0 && real_rows <= static_cast<std::size_t>(maximum)/depth;
        }
    }
    all_require(grid,valid,"Invalid all-k midpoint inputs/settings; provider not called");
    const int nk = static_cast<int>(m.size());
    const std::array<int,10> local_integers{{n,nk,settings.max_iterations,static_cast<int>(settings.inner_solver),
        settings.anderson.history_depth,settings.anderson.max_backtracks,static_cast<int>(settings.cayley.solver),
        settings.verify_provider_repeat ? 1 : 0,preconditioner ? 1 : 0,initial_guess ? 1 : 0}};
    auto agreed_integers = local_integers;
    const int integer_count = static_cast<int>(agreed_integers.size());
    broadcast(grid,owner,agreed_integers.data(),integer_count);
    std::array<double,14> agreed_controls;
    std::copy(controls,controls+14,agreed_controls.begin());
    broadcast(grid,owner,agreed_controls.data(),14);
    valid = agreed_integers == local_integers;
    for (int i = 0; i < 14; ++i) { valid = valid && controls[i] == agreed_controls[i]; }
    all_require(grid,valid,"All-k midpoint metadata differs across grid ranks; provider not called");
    std::vector<int> agreed_m;
    try { agreed_m = m; }
    catch (...) { valid = false; }
    all_require(grid,valid,"All-k midpoint metadata allocation failed");
    broadcast(grid,owner,agreed_m.data(),nk);
    all_require(grid,agreed_m == m,"All-k midpoint ragged dimensions differ; provider not called");
    AllKPtMidpointReport report;
    report.preconditioner_enabled = static_cast<bool>(preconditioner);
    const bool use_equation_residual = report.preconditioner_enabled;
    const AllKPtBlocks left = replicate(grid,owner,n,m,supplied_left,report);
    all_require(grid,left == supplied_left,"All-k midpoint accepted left differs across ranks; provider not called");
    root_task(grid,owner,[&]() {
        for (std::size_t k = 0; k < m.size(); ++k)
        {
            const Matrix zero(left[k].size());
            const auto checked = gram_tangent_cayley_step(n,m[k],m[k],left[k],left[k],zero,h,settings.cayley);
            count(report.input_gram_factorizations,checked.report.gram_factorizations);
        }
    },"All-k midpoint accepted left is outside the full-rank supported domain");

    const auto evaluate = [&](const AllKPtBlocks& point, const bool fresh) {
        AllKPtBlocks midpoint;
        bool allocation = true;
        try
        {
            midpoint.resize(m.size());
            for (std::size_t k = 0; k < m.size(); ++k)
            {
                midpoint[k].resize(left[k].size());
                for (std::size_t i = 0; i < left[k].size(); ++i)
                {
                    midpoint[k][i] = 0.5*left[k][i] + 0.5*point[k][i];
                }
                allocation = allocation && finite(midpoint[k]);
            }
        }
        catch (...) { allocation = false; }
        all_require(grid,allocation,"All-k midpoint candidate allocation/value failed before provider");
        all_require(grid,report.stage_evaluations < maximum,"All-k midpoint provider count overflow");
        count(report.stage_evaluations);
        if (fresh) { count(report.fresh_evaluations); }
        AllKPtStageResult stage;
        bool returned = true;
        // This callback is deliberately outside root_task and executes on ALL
        // ranks. Catching cannot repair arbitrary in-provider collective loss.
        try { stage = provider(midpoint); }
        catch (...) { returned = false; }
        all_require(grid,returned && stage.success,"All-k midpoint collective provider failed; nothing published");
        bool shape = stage.modified_velocity.size() == m.size();
        if (shape)
        {
            for (std::size_t k = 0; k < m.size(); ++k)
            {
                shape = shape && stage.modified_velocity[k].size() == left[k].size()
                    && finite(stage.modified_velocity[k]);
            }
        }
        all_require(grid,shape,"All-k midpoint provider returned invalid global velocities");
        Evaluation result;
        result.velocity = replicate(grid,owner,n,m,stage.modified_velocity,report);
        all_require(grid,result.velocity == stage.modified_velocity,"All-k midpoint velocity replicas differ");
        AllKPtBlocks mapped;
        root_task(grid,owner,[&]() {
            mapped.resize(m.size());
            for (std::size_t k = 0; k < m.size(); ++k)
            {
                const auto step = gram_tangent_cayley_step(n,m[k],m[k],left[k],midpoint[k],
                    result.velocity[k],h,settings.cayley);
                mapped[k] = step.endpoint;
                count(report.cayley_gram_factorizations,step.report.gram_factorizations);
                count(report.cayley_small_factorizations,step.report.small_factorizations);
                count(report.cayley_dense_factorizations,step.report.dense_factorizations);
            }
        },"All-k midpoint frozen Cayley validation/solve failed");
        result.mapped = replicate(grid,owner,n,m,mapped,report);
        return result;
    };

    AllKPtBlocks point;
    valid = true;
    if (initial_guess)
    {
        point = replicate(grid,owner,n,m,*initial_guess,report);
        all_require(grid,point == *initial_guess,"All-k midpoint initial guesses differ across ranks; provider not called");
    }
    else
    {
        try { point = left; }
        catch (...) { valid = false; }
        all_require(grid,valid,"All-k midpoint initial iterate allocation failed");
    }
    Evaluation current = evaluate(point,false);
    Matrix flat_point;
    Matrix residual;
    std::vector<Matrix> points;
    std::vector<Matrix> residuals;
    std::array<double,4> trend{{0,0,0,0}}; // Owner-only diagnostic scalars; never used by the solver.
    if (settings.verify_provider_repeat)
    {
        const Evaluation repeated = evaluate(point,false);
        int repeat_passed = 0;
        root_task(grid,owner,[&]() {
            std::vector<double> map_difference(m.size());
            std::vector<double> equation_difference(m.size());
            std::vector<double> map_scale(m.size());
            std::vector<double> equation_scale(m.size());
            double joint_left = 0.0;
            double joint_mapped = 0.0;
            double joint_velocity = 0.0;
            for (std::size_t k = 0; k < m.size(); ++k)
            {
                map_difference[k] = norm(difference(current.mapped[k],repeated.mapped[k]));
                equation_difference[k] = h*norm(difference(current.velocity[k],repeated.velocity[k]));
                const double l = norm(left[k]);
                const double e = norm(current.mapped[k]);
                const double v = norm(current.velocity[k]);
                map_scale[k] = l+e;
                equation_scale[k] = l+e+h*v;
                joint_left = std::hypot(joint_left,l);
                joint_mapped = std::hypot(joint_mapped,e);
                joint_velocity = std::hypot(joint_velocity,v);
            }
            residual_metric(report.provider_repeat_map,map_difference,map_scale,joint_left+joint_mapped);
            residual_metric(report.provider_repeat_equation,equation_difference,equation_scale,
                joint_left+joint_mapped+h*joint_velocity);
            report.provider_repeat_measured = true;
            repeat_passed = passes(report.provider_repeat_map,settings.map_tolerance)
                && passes(report.provider_repeat_equation,settings.equation_tolerance) ? 1 : 0;
        },"All-k midpoint repeated-provider measurement failed");
        broadcast(grid,owner,&repeat_passed,1);
        if (repeat_passed == 0)
        {
            root_task(grid,owner,[&]() {
                measure(n,m,left,point,current,h,report,true);
                trend = {{report.map.max_scaled,report.map.joint_scaled,
                          report.map.max_scaled,report.map.joint_scaled}};
            },"All-k midpoint repeat failure observation failed");
            const std::string detail = exhaustion_detail(grid,owner,m.size(),report,trend,settings,
                "All-k midpoint provider repeat mismatch; nothing published","initial_repeat_probe");
            throw std::runtime_error(detail);
        }
    }
    double beta = settings.relaxation;
    std::function<Matrix(const Matrix&)> precondition;
    root_task(grid,owner,[&]() {
        if (!preconditioner) { return; }
        precondition = [&](const Matrix& input) {
            const auto supplied = unpack(input,n,m);
            const auto output = preconditioner(supplied);
            require(output.size() == m.size(),"All-k midpoint preconditioner block count");
            for (std::size_t k = 0; k < m.size(); ++k)
            {
                require(output[k].size() == supplied[k].size() && finite(output[k]),
                    "All-k midpoint invalid preconditioner result");
            }
            count(report.preconditioner_evaluations);
            return flatten(output);
        };
    },"All-k midpoint preconditioner allocation failed");
    double previous_step = 0.0;
    const std::size_t retained = std::min(static_cast<std::size_t>(settings.anderson.history_depth),2*packed)+1;
    for (int iteration = 1; iteration <= settings.max_iterations; ++iteration)
    {
        int near = 0;
        root_task(grid,owner,[&]() {
            report.iterations = iteration;
            flat_point = flatten(point);
            residual = solver_residual(left,point,current,h,use_equation_residual);
            measure(n,m,left,point,current,h,report,false);
            if (iteration == 1)
            {
                trend = {{report.map.max_scaled,report.map.joint_scaled,
                          report.map.max_scaled,report.map.joint_scaled}};
            }
            else
            {
                trend[2] = std::min(trend[2],report.map.max_scaled);
                trend[3] = std::min(trend[3],report.map.joint_scaled);
            }
            near = passes(report.equation,settings.equation_tolerance) ? 1 : 0;
        },"All-k midpoint residual measurement failed");
        broadcast(grid,owner,&near,1);
        if (near != 0)
        {
            // Verify the actual preconditioned root iterate. An additional
            // undamped Picard step can amplify its small stiff-mode residual.
            const AllKPtBlocks& endpoint = preconditioner ? point : current.mapped;
            const Evaluation fresh = evaluate(endpoint,true);
            int accepted = 0;
            root_task(grid,owner,[&]() {
                measure(n,m,left,endpoint,fresh,h,report,true);
                // Map and Gram defects remain diagnostics; convergence uses
                // the original equation evaluated at this endpoint's midpoint.
                accepted = passes(report.equation,settings.equation_tolerance) ? 1 : 0;
                if (accepted != 0) { report.fresh_verified = true; }
                else { count(report.fresh_failures); }
            },"All-k midpoint fresh equation/Gram measurement failed");
            broadcast(grid,owner,&accepted,1);
            if (accepted != 0)
            {
                AllKPtMidpointResult result;
                valid = true;
                try { result.endpoint = endpoint; }
                catch (...) { valid = false; }
                all_require(grid,valid,"All-k midpoint accepted endpoint allocation failed");
                share_report(grid,owner,m.size(),report);
                result.report = std::move(report);
                return result;
            }
        }
        Matrix proposed_flat;
        AllKPtBlocks proposed;
        Evaluation proposed_evaluation;
        int guarded = 0;
        int accepted = 0;
        double residual_norm = 0.0;
        Matrix base_step;
        root_task(grid,owner,[&]() {
            residual_norm = norm(residual);
            base_step = precondition ? precondition(residual) : residual;
            if (points.size() == retained)
            {
                points.erase(points.begin());
                residuals.erase(residuals.begin());
            }
            points.push_back(flat_point);
            residuals.push_back(residual);
            if (settings.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson && points.size() > 1)
            {
                count(report.anderson_attempts);
                guarded = aa_proposal(flat_point,residual,beta,previous_step,points,residuals,
                    base_step,precondition,
                    settings.anderson,report,proposed_flat) ? 1 : 0;
            }
        },"All-k midpoint joint Anderson proposal failed");
        broadcast(grid,owner,&guarded,1);
        if (guarded != 0)
        {
            AllKPtBlocks root_proposed;
            root_task(grid,owner,[&]() { root_proposed = unpack(proposed_flat,n,m); },
                "All-k midpoint Anderson unpack failed");
            proposed = replicate(grid,owner,n,m,root_proposed,report);
            proposed_evaluation = evaluate(proposed,false);
            root_task(grid,owner,[&]() {
                const Matrix trial_residual = solver_residual(left,proposed,proposed_evaluation,h,
                    use_equation_residual);
                const double limit = (1.0-settings.anderson.sufficient_decrease)*residual_norm;
                accepted = norm(trial_residual) <= limit ? 1 : 0;
            },"All-k midpoint Anderson merit check failed");
            broadcast(grid,owner,&accepted,1);
        }
        root_task(grid,owner,[&]() {
            const bool attempted = settings.inner_solver == ActualMapDefectInnerSolver::SafeguardedAnderson
                && points.size() > 1;
            if (attempted)
            {
                if (accepted != 0) { count(report.anderson_accepted); }
                else
                {
                    count(report.anderson_rejected);
                    Matrix last_point = std::move(points.back());
                    Matrix last_residual = std::move(residuals.back());
                    points.clear(); residuals.clear();
                    points.push_back(std::move(last_point)); residuals.push_back(std::move(last_residual));
                    count(report.history_resets);
                }
            }
        },"All-k midpoint Anderson history update failed");
        if (accepted == 0)
        {
            for (int backtrack = 0; backtrack <= settings.anderson.max_backtracks; ++backtrack)
            {
                int finite_proposal = 0;
                AllKPtBlocks root_proposed;
                root_task(grid,owner,[&]() {
                    proposed_flat = flat_point;
                    for (std::size_t i = 0; i < proposed_flat.size(); ++i) { proposed_flat[i] += beta*base_step[i]; }
                    finite_proposal = finite(proposed_flat) ? 1 : 0;
                    if (finite_proposal != 0) { root_proposed = unpack(proposed_flat,n,m); }
                },"All-k midpoint damped proposal failed");
                broadcast(grid,owner,&finite_proposal,1);
                if (finite_proposal != 0)
                {
                    proposed = replicate(grid,owner,n,m,root_proposed,report);
                    proposed_evaluation = evaluate(proposed,false);
                    root_task(grid,owner,[&]() {
                        const Matrix trial_residual = solver_residual(left,proposed,proposed_evaluation,h,
                            use_equation_residual);
                        const double limit = (1.0-settings.anderson.sufficient_decrease*beta)*residual_norm;
                        accepted = norm(trial_residual) <= limit ? 1 : 0;
                    },"All-k midpoint damped merit check failed");
                    broadcast(grid,owner,&accepted,1);
                }
                if (accepted != 0)
                {
                    if (owner) { count(report.picard_steps); }
                    break;
                }
                if (backtrack == settings.anderson.max_backtracks)
                {
                    // Observe the current point with its already returned provider value.
                    // No extra provider call, fresh certificate or endpoint publication.
                    root_task(grid,owner,[&]() { measure(n,m,left,point,current,h,report,true); },
                        "All-k midpoint failure residual observation failed");
                    const std::string detail = exhaustion_detail(grid,owner,m.size(),report,trend,settings,
                        "All-k midpoint bounded backtracking exhausted; nothing published","current_before_rejected_proposal");
                    all_require(grid,false,detail.c_str());
                }
                all_require(grid,backtrack < settings.anderson.max_backtracks,
                    "All-k midpoint bounded backtracking exhausted; nothing published");
                root_task(grid,owner,[&]() {
                    beta *= 0.5;
                    require(std::isfinite(beta) && beta > 0.0,"All-k midpoint damping underflow");
                    count(report.backtracks);
                },"All-k midpoint damping control failed");
            }
        }
        root_task(grid,owner,[&]() { previous_step = norm(difference(proposed_flat,flat_point)); },
            "All-k midpoint accepted step norm failed");
        point = std::move(proposed);
        current = std::move(proposed_evaluation);
    }
    root_task(grid,owner,[&]() { measure(n,m,left,point,current,h,report,true); },
        "All-k midpoint failure residual observation failed");
    const std::string detail = exhaustion_detail(grid,owner,m.size(),report,trend,settings,
        "All-k midpoint maximum iterations exhausted; nothing published","last_proposed");
    throw std::runtime_error(detail);
}
}

std::vector<double> all_k_pt_real_least_squares(
    const AllKPtBlocks& columns, const Matrix& residual,
    const ActualMapDefectAndersonSettings& settings, AllKPtMidpointReport& report)
{
    const std::size_t maximum = static_cast<std::size_t>(std::numeric_limits<int>::max());
    require(!residual.empty() && residual.size() <= maximum/2 && finite(residual),
        "Invalid PT real least-squares residual");
    const std::size_t rows = 2*residual.size();
    require(!columns.empty() && columns.size() <= rows && columns.size() <= maximum/rows,
        "Invalid PT real least-squares extent");
    require(std::isfinite(settings.svd_relative_cutoff) && settings.svd_relative_cutoff > 0.0
        && settings.svd_relative_cutoff < 1.0,"Invalid PT real least-squares cutoff");
    for (const Matrix& column : columns)
    {
        require(column.size() == residual.size() && finite(column),
            "Invalid PT real least-squares column");
    }
    return least_squares(columns,residual,settings,report);
}

AllKPtMidpointResult solve_all_k_pt_midpoint(const Parallel_Orbitals& grid, const int n,
    const std::vector<int>& m, const AllKPtBlocks& left, const double h,
    const AllKPtStageCallback& provider, const AllKPtResidualPreconditioner& preconditioner,
    const AllKPtMidpointSettings& settings)
{
    return solve_all_k_pt_midpoint_impl(grid,n,m,left,nullptr,h,provider,preconditioner,settings);
}

AllKPtMidpointResult solve_all_k_pt_midpoint(const Parallel_Orbitals& grid, const int n,
    const std::vector<int>& m, const AllKPtBlocks& left, const double h,
    const AllKPtBlocks& initial_guess, const AllKPtStageCallback& provider,
    const AllKPtResidualPreconditioner& preconditioner, const AllKPtMidpointSettings& settings)
{
    return solve_all_k_pt_midpoint_impl(grid,n,m,left,&initial_guess,h,provider,preconditioner,settings);
}

AllKPtMidpointResult solve_all_k_pt_midpoint(const Parallel_Orbitals& grid, const int n,
    const std::vector<int>& m, const AllKPtBlocks& left, const double h,
    const AllKPtStageCallback& provider, const AllKPtMidpointSettings& settings)
{
    return solve_all_k_pt_midpoint(grid,n,m,left,h,provider,AllKPtResidualPreconditioner(),settings);
}
}
#endif
