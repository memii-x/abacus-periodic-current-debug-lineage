#include "../all_k_pt_midpoint.h"
#include "../actual_map_defect_parallel.h"
#include "../pt_affine_action_jet.h"
#include "../frozen_gap_preconditioner.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>

extern "C" void dgesv_(const int*,const int*,double*,const int*,int*,double*,const int*,int*);
extern "C" void zgesv_(const int*,const int*,std::complex<double>*,const int*,int*,std::complex<double>*,const int*,int*);

namespace
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using Blocks = module_rt::AllKPtBlocks;

class Grid
{
  public:
    explicit Grid(const bool rows)
    {
        Cblacs_pinfo(&rank,&size);
        Cblacs_get(-1,0,&context);
        std::vector<int> mapping(size);
        for (int i = 0; i < size; ++i) { mapping[i] = size-1-i; }
        const int nrows = rows ? size : 1;
        const int ncols = rows ? 1 : size;
        Cblacs_gridmap(&context,mapping.data(),nrows,nrows,ncols);
        layout.set(3,3,1,context);
    }
    ~Grid() { Cblacs_gridexit(context); }
    int rank = 0;
    int size = 0;
    int context = 0;
    Parallel_Orbitals layout;
};

void trace(const Grid& grid, const std::string& label, const int call, const Blocks& midpoint)
{
    std::ostringstream row;
    row << std::setprecision(17) << "ALL_K_PROVIDER_TRACE case=" << label
        << " rank=" << grid.rank << " call=" << call;
    for (std::size_t k = 0; k < midpoint.size(); ++k)
    {
        row << " k=" << k;
        for (const Complex value : midpoint[k]) { row << " (" << value.real() << ',' << value.imag() << ')'; }
    }
    row << '\n';
    const std::string text = row.str();
    std::fwrite(text.data(),1,text.size(),stderr);
}

double norm(const Matrix& a)
{
    double value = 0.0;
    for (const Complex item : a) { value = std::hypot(value,std::abs(item)); }
    return value;
}
Matrix add(const Matrix& a, const Matrix& b, const double weight)
{
    Matrix result(a);
    for (std::size_t i = 0; i < result.size(); ++i) { result[i] += weight*b[i]; }
    return result;
}
double distance(const Blocks& a, const Blocks& b)
{
    double value = 0.0;
    for (std::size_t k = 0; k < a.size(); ++k) { value = std::hypot(value,norm(add(a[k],b[k],-1.0))); }
    return value;
}
Matrix multiply(const int rows, const int columns, const int inner, const Matrix& a, const Matrix& b)
{
    Matrix out(static_cast<std::size_t>(rows)*columns);
    for (int j = 0; j < columns; ++j)
    {
        for (int i = 0; i < rows; ++i)
        {
            for (int k = 0; k < inner; ++k) { out[i+rows*j] += a[i+rows*k]*b[k+inner*j]; }
        }
    }
    return out;
}
Matrix cross(const int n, const int m, const Matrix& a, const Matrix& b)
{
    Matrix result(static_cast<std::size_t>(m)*m);
    for (int j = 0; j < m; ++j)
    {
        for (int i = 0; i < m; ++i)
        {
            for (int r = 0; r < n; ++r) { result[i+m*j] += std::conj(a[r+n*i])*b[r+n*j]; }
        }
    }
    return result;
}
Matrix inverse_small(const Matrix& a, const int m)
{
    if (m == 1) { return {1.0/a[0]}; }
    const Complex det = a[0]*a[3]-a[1]*a[2];
    return {a[3]/det,-a[1]/det,-a[2]/det,a[0]/det};
}

Blocks accepted_left()
{
    // Ragged m=(2,1), complex offdiagonal G and deliberately G!=I.
    return {{.8,Complex(0,.2),.1,Complex(.1,.05),.7,Complex(0,.2)},
            {.4,Complex(0,.6),Complex(.3,.1)}};
}

struct Model
{
    double coupling = .46;
    Matrix observable{.2,Complex(.1,.03),.04,Complex(.1,-.03),-.3,Complex(0,-.09),.04,Complex(0,.09),.5};
    Blocks operator()(const Blocks& q) const
    {
        const std::vector<int> m{2,1};
        std::vector<double> density(2);
        for (int k = 0; k < 2; ++k)
        {
            const Matrix mq = multiply(3,m[k],3,observable,q[k]);
            const Matrix value = cross(3,m[k],q[k],mq);
            for (int i = 0; i < m[k]; ++i) { density[k] += value[i+m[k]*i].real(); }
        }
        const double shared = density[0]+.7*density[1];
        Blocks velocity(2);
        for (int k = 0; k < 2; ++k)
        {
            Matrix h{-.4+.3*k,Complex(.12,-.07),.03,
                Complex(.12,.07),.2+.1*k,Complex(.05,.04),.03,Complex(.05,-.04),.8+.1*k};
            for (std::size_t i = 0; i < h.size(); ++i) { h[i] += coupling*(1.0-.2*k)*shared*observable[i]; }
            Matrix fq = multiply(3,m[k],3,h,q[k]);
            for (Complex& value : fq) { value *= Complex(0,-1); }
            const Matrix g = cross(3,m[k],q[k],q[k]);
            const Matrix inv = inverse_small(g,m[k]);
            const Matrix moment = cross(3,m[k],q[k],fq);
            const Matrix coefficient = multiply(m[k],m[k],m[k],inv,moment);
            const Matrix occupied = multiply(3,m[k],m[k],q[k],coefficient);
            velocity[k] = add(fq,occupied,-1.0);
        }
        return velocity;
    }
};

std::vector<double> real_pack(const Blocks& q)
{
    std::vector<double> out;
    for (const Matrix& block : q)
    {
        for (const Complex value : block) { out.push_back(value.real()); out.push_back(value.imag()); }
    }
    return out;
}
Blocks real_unpack(const std::vector<double>& values)
{
    Blocks q{Matrix(6),Matrix(3)};
    std::size_t index = 0;
    for (Matrix& block : q)
    {
        for (Complex& value : block) { value = Complex(values[index],values[index+1]); index += 2; }
    }
    return q;
}
std::vector<double> original_equation(const std::vector<double>& x, const Blocks& left, const Model& model, const double h)
{
    Blocks endpoint = real_unpack(x);
    Blocks midpoint(endpoint);
    for (std::size_t k = 0; k < left.size(); ++k)
    {
        for (std::size_t i = 0; i < left[k].size(); ++i) { midpoint[k][i] = .5*(left[k][i]+endpoint[k][i]); }
    }
    const Blocks velocity = model(midpoint);
    for (std::size_t k = 0; k < left.size(); ++k)
    {
        for (std::size_t i = 0; i < left[k].size(); ++i) { endpoint[k][i] -= left[k][i]+h*velocity[k][i]; }
    }
    return real_pack(endpoint);
}
double real_norm(const std::vector<double>& values)
{
    double result = 0.0;
    for (const double value : values) { result = std::hypot(result,value); }
    return result;
}

Blocks independent_newton(const Blocks& left, const Model& model, const double h)
{
    // Independent oracle: solve the ORIGINAL real 18-variable midpoint
    // equation directly, with fixed central FD Jacobian and pivoted dgesv.
    // No production driver/Cayley/AA call or production solution seed appears.
    std::vector<double> x = real_pack(left);
    const int n = static_cast<int>(x.size());
    const int one = 1;
    for (int iteration = 0; iteration < 30; ++iteration)
    {
        const auto residual = original_equation(x,left,model,h);
        const double before = real_norm(residual);
        if (before < 3e-14) { return real_unpack(x); }
        std::vector<double> jac(static_cast<std::size_t>(n)*n);
        const double epsilon = 1e-6;
        for (int col = 0; col < n; ++col)
        {
            auto plus = x;
            auto minus = x;
            plus[col] += epsilon;
            minus[col] -= epsilon;
            const auto fp = original_equation(plus,left,model,h);
            const auto fm = original_equation(minus,left,model,h);
            for (int row = 0; row < n; ++row) { jac[row+n*col] = (fp[row]-fm[row])/(2.0*epsilon); }
        }
        std::vector<double> change(residual);
        for (double& value : change) { value = -value; }
        std::vector<int> pivots(n);
        int info = 0;
        dgesv_(&n,&one,jac.data(),&n,pivots.data(),change.data(),&n,&info);
        if (info != 0) { throw std::runtime_error("Independent midpoint Newton pivot failure"); }
        bool accepted = false;
        double beta = 1.0;
        for (int backtrack = 0; backtrack < 10; ++backtrack)
        {
            auto trial = x;
            for (int i = 0; i < n; ++i) { trial[i] += beta*change[i]; }
            if (real_norm(original_equation(trial,left,model,h)) < before)
            {
                x = std::move(trial);
                accepted = true;
                break;
            }
            beta *= .5;
        }
        if (!accepted) { throw std::runtime_error("Independent midpoint Newton exhausted"); }
    }
    throw std::runtime_error("Independent midpoint Newton failed closure");
}

Matrix solve_linear(const int n, const int m, const Matrix& a, const Matrix& b)
{
    Matrix lhs(a);
    Matrix out(b);
    std::vector<int> pivots(n);
    int info = 0;
    zgesv_(&n,&m,lhs.data(),&n,pivots.data(),out.data(),&n,&info);
    EXPECT_EQ(info,0);
    return out;
}
}

TEST(AllKPtMidpoint, JointRaggedFeedbackMatchesIndependentOriginalEquationNewton)
{
    const Model model;
    const Blocks left = accepted_left();
    const Blocks original(left);
    const std::vector<int> counts{2,1};
    const double h = .4;
    const Blocks expected = independent_newton(left,model,h);
    auto changed = left;
    changed[1][0] += .2;
    EXPECT_GT(norm(add(model(changed)[0],model(left)[0],-1.0)),1e-4);
    changed = left;
    changed[0][1] += .2;
    EXPECT_GT(norm(add(model(changed)[1],model(left)[1],-1.0)),1e-4);
    Model separable = model;
    separable.coupling = 0.0;
    const Blocks wrong = independent_newton(left,separable,h);
    EXPECT_GT(distance(wrong,expected),.001);
    for (const bool row_grid : {false,true})
    {
        Grid grid(row_grid);
        int calls = 0;
        std::vector<Blocks> visited;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"All-rank test provider");
            ++calls;
            visited.push_back(midpoint);
            const std::string label = row_grid ? "joint_rows" : "joint_columns";
            trace(grid,label,calls,midpoint);
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = model(midpoint);
            return result;
        };
        module_rt::AllKPtMidpointSettings settings;
        const auto result = module_rt::solve_all_k_pt_midpoint(grid.layout,3,counts,left,h,provider,settings);
        EXPECT_LT(distance(result.endpoint,expected),2e-11);
        EXPECT_EQ(visited.front(),left); // raw G!=I midpoint, not normalized.
        EXPECT_EQ(calls,result.report.stage_evaluations);
        EXPECT_GE(result.report.fresh_evaluations,1);
        EXPECT_TRUE(result.report.fresh_verified);
        EXPECT_GT(result.report.svd_factorizations,0);
        EXPECT_GT(result.report.anderson_accepted,0);
        EXPECT_EQ(result.report.input_gram_factorizations,2);
        EXPECT_EQ(result.report.cayley_gram_factorizations,2*calls);
        EXPECT_EQ(result.report.cayley_small_factorizations,2*calls);
        EXPECT_LE(result.report.map.max_scaled,settings.map_tolerance);
        EXPECT_LE(result.report.equation.max_scaled,settings.equation_tolerance);
        EXPECT_LE(result.report.gram.max_scaled,settings.gram_tolerance);
        const auto residual = original_equation(real_pack(result.endpoint),left,model,h);
        EXPECT_LT(real_norm(residual),2e-12);
        EXPECT_EQ(left,original);
        std::ostringstream summary;
        summary << std::setprecision(17) << "ALL_K_PT rank=" << grid.rank << " rows=" << row_grid << " calls=" << calls
                << " Newton_diff=" << distance(result.endpoint,expected)
                << " original=" << real_norm(residual) << '\n';
        const std::string text = summary.str();
        std::fwrite(text.data(),1,text.size(),stderr);
    }
}

TEST(AllKPtMidpoint, MultiOccupiedSkewAndExternalNonorthogonalEndpointConversion)
{
    Grid grid(true);
    const int n = 2;
    const int m = 2;
    const Matrix rleft{1.2,Complex(.1,-.04),Complex(.1,.04),.95};
    const Matrix rright{1.1,Complex(-.07,.03),Complex(-.07,-.03),1.3};
    const Matrix qleft{.8,Complex(.1,.2),Complex(.15,-.05),1.1};
    const Matrix c_left = solve_linear(n,m,rleft,qleft);
    const Matrix actual_left = multiply(n,m,n,rleft,c_left);
    const Matrix f{Complex(0,.3),Complex(-.2,.11),Complex(.2,.11),Complex(0,-.4)};
    const double h = .4;
    Matrix lhs(4);
    Matrix rhs(4);
    for (int i = 0; i < 4; ++i) { lhs[i] = -.5*h*f[i]; rhs[i] = .5*h*f[i]; }
    lhs[0] += 1.0; lhs[3] += 1.0; rhs[0] += 1.0; rhs[3] += 1.0;
    const Matrix rhs_times_left = multiply(n,m,n,rhs,actual_left);
    const Matrix exact = solve_linear(n,m,lhs,rhs_times_left);
    for (const auto solver : {module_rt::ActualMapDefectSolver::LowRank,
                              module_rt::ActualMapDefectSolver::DenseReference})
    {
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Multioccupied callback all ranks");
            ++calls;
            const std::string label = "multioccupied_" + std::to_string(static_cast<int>(solver));
            trace(grid,label,calls,midpoint);
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = {multiply(n,m,n,f,midpoint[0])};
            EXPECT_GT(norm(cross(n,m,midpoint[0],result.modified_velocity[0])),.01);
            return result;
        };
        module_rt::AllKPtMidpointSettings settings;
        settings.cayley.solver = solver;
        const auto solved = module_rt::solve_all_k_pt_midpoint(grid.layout,n,{m},{actual_left},h,provider,settings);
        EXPECT_LT(norm(add(solved.endpoint[0],exact,-1.0)),3e-12);
        const Matrix c_right = solve_linear(n,m,rright,solved.endpoint[0]);
        const Matrix sq_right = multiply(n,n,n,rright,rright);
        const Matrix sc = multiply(n,m,n,sq_right,c_right);
        const Matrix endpoint_gram = cross(n,m,c_right,sc);
        const Matrix left_gram = cross(n,m,actual_left,actual_left);
        EXPECT_LT(norm(add(endpoint_gram,left_gram,-1.0)),3e-12);
        EXPECT_EQ(calls,solved.report.stage_evaluations);
    }
}

TEST(AllKPtMidpoint, PreProviderMismatchIsCollectiveAndTransactional)
{
    Grid grid(false);
    const Blocks original = accepted_left();
    for (int scenario = 0; scenario < 9; ++scenario)
    {
        auto left = original;
        std::vector<int> m{2,1};
        module_rt::AllKPtMidpointSettings settings;
        double h = .4;
        int calls = 0;
        const auto provider = [&](const Blocks&) { ++calls; return module_rt::AllKPtStageResult(); };
        if (grid.rank == 0)
        {
            if (scenario == 0) { left[0][0] = std::numeric_limits<double>::quiet_NaN(); }
            if (scenario == 1) { left[0].pop_back(); }
            if (scenario == 2) { settings.max_iterations = 0; }
            if (scenario == 3) { h = -.4; }
            if (scenario == 4) { left[0][0] += .01; }
            if (scenario == 5) { settings.relaxation = .6; }
            if (scenario == 6) { left.pop_back(); m.pop_back(); }
            if (scenario == 7) { left = {original[1],original[0]}; m = {1,2}; }
            if (scenario == 8) { settings.verify_provider_repeat = true; }
        }
        if (grid.size == 1 && scenario >= 4) { continue; }
        const auto left_before = left;
        module_rt::AllKPtMidpointResult published;
        published.endpoint = {{Complex(42,-7)}};
        bool caught = false;
        try { published = module_rt::solve_all_k_pt_midpoint(grid.layout,3,m,left,h,provider,settings); }
        catch (const std::exception& error)
        {
            caught = true;
            if (scenario == 7)
            {
                EXPECT_NE(std::string(error.what()).find("ragged dimensions"),std::string::npos);
            }
        }
        EXPECT_TRUE(caught);
        EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
        EXPECT_EQ(calls,0);
        if (scenario == 0 && grid.rank == 0)
        {
            EXPECT_TRUE(std::isnan(left[0][0].real()));
            auto actual = left;
            auto expected = left_before;
            actual[0][0] = 0.0;
            expected[0][0] = 0.0;
            EXPECT_EQ(actual,expected);
        }
        else { EXPECT_EQ(left,left_before); }
    }
}

TEST(AllKPtMidpoint, ProviderFailureAndExhaustionNeverPublishAndNextCallRecovers)
{
    Grid grid(false);
    const Blocks left = accepted_left();
    const std::vector<int> m{2,1};
    const Model model;
    for (int scenario = 0; scenario < 5; ++scenario)
    {
        int calls = 0;
        std::vector<Blocks> visited;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Failure callback all ranks");
            ++calls;
            visited.push_back(midpoint);
            const std::string label = "failure_" + std::to_string(scenario);
            trace(grid,label,calls,midpoint);
            module_rt::AllKPtStageResult result;
            result.success = !(scenario == 0 && grid.rank == 0);
            result.modified_velocity = model(midpoint);
            if (scenario == 1 && grid.rank == 0) { result.modified_velocity[1].pop_back(); }
            if (scenario == 2 && grid.rank == 0) { result.modified_velocity[0][0] += .01; }
            if (scenario == 4 && grid.rank == 0)
            {
                result.modified_velocity[0][0] = std::numeric_limits<double>::quiet_NaN();
            }
            return result;
        };
        module_rt::AllKPtMidpointSettings settings;
        if (scenario == 3) { settings.max_iterations = 1; }
        module_rt::AllKPtMidpointResult published;
        published.endpoint = {{Complex(42,-7)}};
        bool caught = false;
        try { published = module_rt::solve_all_k_pt_midpoint(grid.layout,3,m,left,.4,provider,settings); }
        catch (const std::exception& error)
        {
            caught = true;
            if (scenario == 1 || scenario == 4)
            {
                EXPECT_NE(std::string(error.what()).find("invalid global velocities"),std::string::npos);
            }
            if (scenario == 2 && grid.size > 1)
            {
                EXPECT_NE(std::string(error.what()).find("velocity replicas differ"),std::string::npos);
            }
        }
        EXPECT_TRUE(caught);
        EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
        EXPECT_EQ(calls,static_cast<int>(visited.size()));
        EXPECT_GE(calls,1);
        EXPECT_EQ(visited.front(),left);
        int recovery_calls = 0;
        const auto valid = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Recovery callback all ranks");
            ++recovery_calls;
            const std::string label = "recovery_" + std::to_string(scenario);
            trace(grid,label,recovery_calls,midpoint);
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = model(midpoint);
            return result;
        };
        const auto recovered = module_rt::solve_all_k_pt_midpoint(grid.layout,3,m,left,.4,valid,module_rt::AllKPtMidpointSettings());
        EXPECT_TRUE(recovered.report.fresh_verified);
        EXPECT_EQ(recovery_calls,recovered.report.stage_evaluations);
        std::ostringstream summary;
        summary << "ALL_K_FAILURE_COUNTS rank=" << grid.rank << " case=" << scenario
                << " failed_calls=" << calls << " recovery_calls=" << recovery_calls << '\n';
        const std::string text = summary.str();
        std::fwrite(text.data(),1,text.size(),stderr);
    }
}

TEST(AllKPtMidpoint, FreshProviderIsActuallyReevaluatedBeforeAcceptance)
{
    Grid grid(false);
    int calls = 0;
    const Blocks left{{1.0}};
    const auto provider = [&](const Blocks& midpoint) {
        module_rt::actual_map_defect_require_all(grid.layout,true,"Fresh callback all ranks");
        ++calls;
        trace(grid,"fresh_changed_provider",calls,midpoint);
        // Intentionally violates deterministic-provider contract: stale first
        // output must not be accepted without the mandatory fresh evaluation.
        module_rt::AllKPtStageResult result;
        result.success = true;
        result.modified_velocity = {{calls == 1 ? Complex(0,0) : Complex(0,.2)*midpoint[0][0]}};
        return result;
    };
    module_rt::AllKPtMidpointSettings settings;
    settings.max_iterations = 1;
    settings.anderson.max_backtracks = 2;
    module_rt::AllKPtMidpointResult published;
    published.endpoint = {{Complex(42,-7)}};
    EXPECT_THROW(published = module_rt::solve_all_k_pt_midpoint(grid.layout,1,{1},left,.4,provider,settings),std::exception);
    EXPECT_GE(calls,2);
    EXPECT_LE(calls,5);
    EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
    EXPECT_EQ(left,Blocks({{1.0}}));
}

namespace
{
double diagnostic_number(const std::string& text, const std::string& key)
{
    std::istringstream tokens(text);
    std::string token;
    const std::string prefix = key + '=';
    while (tokens >> token)
    {
        if (token.compare(0,prefix.size(),prefix) == 0)
        {
            return std::stod(token.substr(prefix.size()));
        }
    }
    throw std::runtime_error("Missing exhaustion diagnostic field: " + key);
}
}

TEST(AllKPtMidpoint, ExhaustionReportsActualEquationAndGramWithoutAnotherProviderCall)
{
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        const double omega = .2;
        const double h = .3;
        const Blocks left{{1.0,0.0,0.0}};
        Blocks last_midpoint;
        Blocks last_velocity;
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Failure diagnostic provider all ranks");
            ++calls;
            last_midpoint = midpoint;
            last_velocity = {{-omega*midpoint[0][1],omega*midpoint[0][0],0.0}};
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = last_velocity;
            return result;
        };
        module_rt::AllKPtMidpointSettings settings;
        settings.max_iterations = 1;
        module_rt::AllKPtMidpointResult published;
        published.endpoint = {{Complex(42,-7)}};
        std::string detail;
        try { published = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,h,provider,settings); }
        catch (const std::runtime_error& error) { detail = error.what(); }
        ASSERT_NE(detail.find("maximum iterations exhausted; nothing published"),std::string::npos);
        EXPECT_NE(detail.find("diagnostic_point=last_proposed"),std::string::npos);
        EXPECT_EQ(calls,2);
        EXPECT_EQ(diagnostic_number(detail,"provider_evaluations"),calls);
        EXPECT_EQ(diagnostic_number(detail,"iterations"),1);
        EXPECT_EQ(diagnostic_number(detail,"fresh_evaluations"),0);
        EXPECT_EQ(diagnostic_number(detail,"fresh_verified"),0);
        Matrix endpoint(3);
        for (int i = 0; i < 3; ++i) { endpoint[i] = 2.0*last_midpoint[0][i]-left[0][i]; }
        const Matrix delta = add(endpoint,left[0],-1.0);
        const Matrix equation = add(delta,last_velocity[0],-h);
        const double equation_scale = std::max(1.0,norm(left[0])+norm(endpoint)+h*norm(last_velocity[0]));
        const double expected_equation = norm(equation)/equation_scale;
        const Matrix endpoint_gram = cross(3,1,endpoint,endpoint);
        const double expected_gram = std::abs(endpoint_gram[0]-1.0);
        // Independent constant-rotation Cayley value, without invoking the map backend.
        const double q = .5*h*omega;
        const Matrix mapped{(1.0-q*q)/(1.0+q*q),2.0*q/(1.0+q*q),0.0};
        const Matrix map_delta = add(mapped,endpoint,-1.0);
        const double expected_map = norm(map_delta)/std::max(1.0,norm(left[0])+norm(endpoint));
        const Matrix first_delta = add(mapped,left[0],-1.0);
        const double initial_map = norm(first_delta)/2.0;
        EXPECT_NEAR(diagnostic_number(detail,"initial_map_max"),initial_map,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"best_checked_map_max"),initial_map,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"map_max"),expected_map,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"map_joint"),expected_map,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"equation_max"),expected_equation,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"equation_joint"),expected_equation,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"gram_max"),expected_gram,2e-14);
        EXPECT_NEAR(diagnostic_number(detail,"gram_joint"),expected_gram,2e-14);
        EXPECT_GT(expected_equation,settings.equation_tolerance);
        EXPECT_GT(expected_gram,settings.gram_tolerance);
        EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
        EXPECT_EQ(left,Blocks({{1.0,0.0,0.0}}));
        std::ostringstream row;
        row << "ALL_K_FAILURE_DIAGNOSTIC rank=" << grid.rank << " layout=" << rows << ' ' << detail << '\n';
        const std::string line = row.str();
        std::fwrite(line.data(),1,line.size(),stderr);
    }
}

TEST(AllKPtMidpoint, RepeatCheckMeasuresDeterministicAndChangedProvidersBeforePublication)
{
    for (const bool rows : {false,true})
    {
        for (const bool changed : {false,true})
        {
            Grid grid(rows);
            const double h = .3;
            const double first_omega = .2;
            const double increment = 1e-5;
            const Blocks left{{1.0,0.0,0.0}};
            int calls = 0;
            const auto provider = [&](const Blocks& midpoint) {
                module_rt::actual_map_defect_require_all(grid.layout,true,"Repeat-check provider all ranks");
                ++calls;
                const double omega = changed && calls > 1 ? first_omega+increment : first_omega;
                module_rt::AllKPtStageResult result;
                result.success = true;
                result.modified_velocity = {{-omega*midpoint[0][1],omega*midpoint[0][0],0.0}};
                return result;
            };
            module_rt::AllKPtMidpointSettings settings;
            settings.max_iterations = 1;
            settings.verify_provider_repeat = true;
            module_rt::AllKPtMidpointResult published;
            published.endpoint = {{Complex(42,-7)}};
            std::string detail;
            try { published = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,h,provider,settings); }
            catch (const std::runtime_error& error) { detail = error.what(); }
            const std::string reason = changed ? "provider repeat mismatch" : "maximum iterations exhausted";
            EXPECT_NE(detail.find(reason),std::string::npos);
            const int expected_calls = changed ? 2 : 3;
            EXPECT_EQ(calls,expected_calls);
            EXPECT_EQ(diagnostic_number(detail,"provider_evaluations"),expected_calls);
            EXPECT_EQ(diagnostic_number(detail,"repeat_measured"),1);
            EXPECT_EQ(diagnostic_number(detail,"fresh_verified"),0);
            double expected_map = 0.0;
            double expected_equation = 0.0;
            if (changed)
            {
                const double first_q = h*first_omega/2.0;
                const double second_q = h*(first_omega+increment)/2.0;
                const Matrix first_map{(1-first_q*first_q)/(1+first_q*first_q),2*first_q/(1+first_q*first_q)};
                const Matrix second_map{(1-second_q*second_q)/(1+second_q*second_q),2*second_q/(1+second_q*second_q)};
                const Matrix delta = add(first_map,second_map,-1.0);
                expected_map = norm(delta)/2.0;
                expected_equation = h*increment/(2.0+h*first_omega);
            }
            EXPECT_NEAR(diagnostic_number(detail,"repeat_map_max"),expected_map,2e-14);
            EXPECT_NEAR(diagnostic_number(detail,"repeat_equation_max"),expected_equation,2e-14);
            EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
            EXPECT_EQ(left,Blocks({{1.0,0.0,0.0}}));
        }
    }
}

TEST(AllKPtMidpoint, RepeatCheckRetainsTheConvergedJointEndpoint)
{
    Grid grid(true);
    const Blocks left = accepted_left();
    const Model model;
    const auto provider = [&](const Blocks& midpoint) {
        module_rt::actual_map_defect_require_all(grid.layout,true,"Repeat endpoint provider all ranks");
        module_rt::AllKPtStageResult result;
        result.success = true;
        result.modified_velocity = model(midpoint);
        return result;
    };
    module_rt::AllKPtMidpointSettings settings;
    const auto original = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{2,1},left,.2,provider,settings);
    settings.verify_provider_repeat = true;
    const auto checked = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{2,1},left,.2,provider,settings);
    EXPECT_LT(distance(original.endpoint,checked.endpoint),2e-14);
    EXPECT_TRUE(checked.report.fresh_verified);
    EXPECT_TRUE(checked.report.provider_repeat_measured);
    EXPECT_EQ(checked.report.stage_evaluations,original.report.stage_evaluations+1);
    EXPECT_EQ(checked.report.provider_repeat_map.max_scaled,0.0);
    EXPECT_EQ(checked.report.provider_repeat_equation.max_scaled,0.0);
}

TEST(AllKPtMidpoint, OriginalEquationGateRejectsMapZeroWithinFactorTolerance)
{
    Grid grid(false);
    int calls = 0;
    const double eta = 4e-13;
    const Blocks left{{1.0}};
    double observed_map = -1.0;
    double observed_equation = 0.0;
    const auto provider = [&](const Blocks& midpoint) {
        module_rt::actual_map_defect_require_all(grid.layout,true,"Original equation callback all ranks");
        ++calls;
        trace(grid,"original_equation",calls,midpoint);
        if (calls >= 2)
        {
            const Complex candidate = 2.0*midpoint[0][0]-left[0][0];
            observed_map = std::abs(candidate-left[0][0]); // exact scalar X=0 map.
            observed_equation = std::abs(candidate-left[0][0]-eta*midpoint[0][0]);
        }
        module_rt::AllKPtStageResult result;
        result.success = true;
        result.modified_velocity = {{eta*midpoint[0][0]}};
        return result;
    };
    // Deliberate approximate tangent: 2eta passes the primitive's 1e-12
    // tangent gate, eta passes factor tolerance; X=0 and map/Gram are zero.
    // Its ORIGINAL equation error eta must still fail the stricter outer gate.
    module_rt::AllKPtMidpointSettings settings;
    settings.max_iterations = 1;
    module_rt::AllKPtMidpointResult published;
    published.endpoint = {{Complex(42,-7)}};
    EXPECT_LT(2.0*eta,settings.cayley.tangent_tolerance);
    EXPECT_LT(eta,settings.cayley.factor_tolerance);
    EXPECT_GT(eta/3.0,settings.equation_tolerance);
    const Matrix v{eta};
    const auto frozen = module_rt::gram_tangent_cayley_step(1,1,1,left[0],left[0],v,1.0,settings.cayley);
    EXPECT_EQ(frozen.endpoint,left[0]);
    EXPECT_LT(frozen.report.factor_action_residual,settings.cayley.factor_tolerance);
    EXPECT_THROW(published = module_rt::solve_all_k_pt_midpoint(grid.layout,1,{1},left,1.0,provider,settings),std::exception);
    EXPECT_GE(calls,2);
    EXPECT_LE(calls,3);
    EXPECT_LE(observed_map,settings.map_tolerance);
    EXPECT_GT(observed_equation,1e-13);
    EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
    std::ostringstream summary;
    summary << std::setprecision(17) << "ALL_K_ORIGINAL_GATE rank=" << grid.rank << " calls=" << calls
            << " map=" << observed_map << " equation=" << observed_equation << '\n';
    const std::string text = summary.str();
    std::fwrite(text.data(),1,text.size(),stderr);
    calls = 0;
    const auto identity = [](const Blocks& residual) { return residual; };
    EXPECT_THROW(published=module_rt::solve_all_k_pt_midpoint(grid.layout,1,{1},left,1.0,
        provider,identity,settings),std::exception);
    EXPECT_GE(calls,2);
    EXPECT_GT(observed_equation,1e-13);
    EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
}

TEST(AllKPtMidpoint, PicardSolvesSameJointEquationAndZeroNeedsFreshCheck)
{
    Grid grid(true);
    const Blocks left = accepted_left();
    const Model model;
    const Blocks expected = independent_newton(left,model,.2);
    for (const bool zero : {false,true})
    {
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Picard callback all ranks");
            ++calls;
            const std::string label = zero ? "picard_zero" : "picard_joint";
            trace(grid,label,calls,midpoint);
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = model(midpoint);
            if (zero)
            {
                for (Matrix& block : result.modified_velocity) { std::fill(block.begin(),block.end(),Complex(0,0)); }
            }
            return result;
        };
        module_rt::AllKPtMidpointSettings settings;
        settings.inner_solver = module_rt::ActualMapDefectInnerSolver::RelaxedPicard;
        const auto solved = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{2,1},left,.2,provider,settings);
        EXPECT_TRUE(solved.report.fresh_verified);
        EXPECT_EQ(solved.report.svd_factorizations,0);
        EXPECT_EQ(calls,solved.report.stage_evaluations);
        if (zero)
        {
            EXPECT_EQ(solved.endpoint,left);
            EXPECT_EQ(calls,2);
            EXPECT_EQ(solved.report.fresh_evaluations,1);
            EXPECT_EQ(solved.report.cayley_small_factorizations,0);
        }
        else { EXPECT_LT(distance(solved.endpoint,expected),2e-11); }
    }
}

TEST(AllKPtMidpoint, GeneralAmbientCorrectedTrajectoriesMatchAnalyticNormalizedExponential)
{
    // A geometric counterexample with a strongly non-anti-Hermitian ambient
    // generator, not a physical Hamiltonian or a material-accuracy result.
    // For constant real diagonal F, the exact projected flow is exp(tF)q0
    // normalized to the original Gram. This reference uses no PT jets/Cayley.
    const Matrix initial{.7,Complex(0,.5),Complex(.4,.1)};
    const std::array<double,3> eigenvalues{{.7,-.5,.2}};
    const double initial_gram = std::pow(norm(initial),2);
    const double final_time = 1.28;
    const auto action = [&](const Matrix& q) {
        Matrix result(q);
        for (int row = 0; row < 3; ++row) { result[row] *= eigenvalues[row]; }
        return result;
    };
    const auto exact = [&](const double time) {
        Matrix result(initial);
        for (int row = 0; row < 3; ++row) { result[row] *= std::exp(time*eigenvalues[row]); }
        const double scale = std::sqrt(initial_gram)/norm(result);
        for (Complex& value : result) { value *= scale; }
        return result;
    };
    module_rt::PtAffineActionSettings strict;
    const Matrix initial_action = action(initial);
    EXPECT_THROW(module_rt::pt_affine_rhs(3,1,initial,initial_action,strict),std::invalid_argument);
    module_rt::PtAffineActionSettings general;
    general.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        for (const bool corrected : {false,true})
        {
            std::array<double,3> errors;
            for (int level = 0; level < 3; ++level)
            {
                const int steps = 8 << level;
                const double h = final_time/steps;
                Blocks state{initial};
                const auto provider = [&](const Blocks& midpoint) {
                    const Matrix a0 = action(midpoint[0]);
                    const auto rhs = module_rt::pt_affine_rhs(3,1,midpoint[0],a0,general);
                    Matrix velocity(rhs.value);
                    if (corrected)
                    {
                        const Matrix a1 = action(rhs.value);
                        const Matrix zero(3,Complex(0,0));
                        const auto clock = module_rt::pt_affine_second(3,1,midpoint[0],rhs.value,a0,a1,zero,general);
                        const Matrix fixed1 = action(clock.first);
                        const auto ja = module_rt::pt_affine_first(3,1,midpoint[0],clock.first,a0,fixed1,general);
                        const Matrix d = add(ja.first,clock.second,-.5);
                        velocity = add(velocity,d,-h*h/12.0);
                    }
                    module_rt::AllKPtStageResult result;
                    result.success = true;
                    result.modified_velocity = {velocity};
                    return result;
                };
                double max_error = 0;
                double max_gram = 0;
                module_rt::AllKPtMidpointSettings settings;
                for (int step = 1; step <= steps; ++step)
                {
                    const auto solved = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},state,h,
                                                                         provider,settings);
                    ASSERT_TRUE(solved.report.fresh_verified);
                    state = solved.endpoint;
                    const double time = step*h;
                    const double node_error = norm(add(state[0],exact(time),-1.0));
                    const double gram = std::abs(std::pow(norm(state[0]),2)-initial_gram);
                    max_error = std::max(max_error,node_error);
                    max_gram = std::max(max_gram,gram);
                    std::ostringstream node;
                    node << std::setprecision(17) << "ALL_K_GENERAL_NODE rank=" << grid.rank
                         << " rows=" << rows << " corrected=" << corrected << " h=" << h
                         << " time=" << time << " error=" << node_error << " gram=" << gram;
                    for (const Complex value : state[0]) { node << ' ' << value.real() << ' ' << value.imag(); }
                    node << '\n';
                    const std::string text = node.str();
                    std::fwrite(text.data(),1,text.size(),stderr);
                }
                errors[level] = max_error;
                EXPECT_LT(max_gram,2e-12);
                EXPECT_GT(max_error,1e-12); // Resolve the order above the endpoint-solve budget.
                std::ostringstream row;
                row << std::setprecision(17) << "ALL_K_GENERAL_ORDER rank=" << grid.rank
                    << " rows=" << rows << " corrected=" << corrected << " h=" << h
                    << " nodes=" << steps << " error=" << max_error << " gram=" << max_gram << '\n';
                const std::string text = row.str();
                std::fwrite(text.data(),1,text.size(),stderr);
            }
            for (int level = 1; level < 3; ++level)
            {
                const double order = std::log(errors[level-1]/errors[level])/std::log(2.0);
                const double minimum = corrected?3.7:1.85;
                const double maximum = corrected?4.3:2.15;
                EXPECT_GT(order,minimum);
                EXPECT_LT(order,maximum);
            }
        }
    }
}

TEST(AllKPtMidpoint, FrozenGapClosesStiffSpectrumWithFreshOriginalEquation)
{
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        const int nk = 8;
        const double h = 1.65;
        Blocks left(nk);
        Blocks energies(nk);
        std::vector<module_rt::FrozenGapPreconditioner> gaps;
        for (int k = 0; k < nk; ++k)
        {
            left[k] = {0.7+0.05*k,1e-11,Complex(0,1e-11*(1+0.1*k))};
            energies[k].resize(3);
            Matrix diagonal(9);
            for (int row = 1; row < 3; ++row)
            {
                const double gap = 8*(0.5+k+0.35*row)/(nk+0.2);
                energies[k][row] = gap*(1+h*h*gap*gap/12);
                // The preconditioner receives physical gaps and inserts its
                // cubic correction once. The provider uses the modified gaps.
                diagonal[row+3*row] = gap;
            }
            gaps.emplace_back(3,1,diagonal,left[k],h,1e-12,1e-11);
        }
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Stiff provider all ranks");
            ++calls;
            auto velocity = midpoint;
            for (int k = 0; k < nk; ++k)
            {
                double energy = 0.0;
                double gram = 0.0;
                for (int row = 0; row < 3; ++row)
                {
                    energy += energies[k][row].real()*std::norm(midpoint[k][row]);
                    gram += std::norm(midpoint[k][row]);
                }
                for (int row = 0; row < 3; ++row)
                {
                    velocity[k][row] = Complex(0,-1)*(energies[k][row].real()-energy/gram)*midpoint[k][row];
                }
            }
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = std::move(velocity);
            return result;
        };
        module_rt::AllKPtMidpointSettings settings;
        const std::vector<int> counts(nk,1);
        EXPECT_THROW(module_rt::solve_all_k_pt_midpoint(grid.layout,3,counts,left,h,provider,settings),std::runtime_error);
        EXPECT_GT(calls,200);
        calls = 0;
        int owner_calls = 0;
        const auto preconditioner = [&](const Blocks& residual) {
            EXPECT_EQ(grid.layout.get_coord_row(),0);
            EXPECT_EQ(grid.layout.get_coord_col(),0);
            ++owner_calls;
            Blocks output(nk);
            for (int k = 0; k < nk; ++k) { output[k] = gaps[k].apply(residual[k]); }
            return output;
        };
        const auto result = module_rt::solve_all_k_pt_midpoint(grid.layout,3,counts,left,h,provider,preconditioner,settings);
        EXPECT_TRUE(result.report.fresh_verified);
        EXPECT_TRUE(result.report.preconditioner_enabled);
        EXPECT_GT(result.report.preconditioner_evaluations,0);
        EXPECT_LT(calls,30);
        EXPECT_EQ(calls,result.report.stage_evaluations);
        EXPECT_LE(result.report.map.max_scaled,settings.map_tolerance);
        EXPECT_LE(result.report.equation.max_scaled,settings.equation_tolerance);
        EXPECT_LE(result.report.gram.max_scaled,settings.gram_tolerance);
        const bool owner = grid.layout.get_coord_row() == 0 && grid.layout.get_coord_col() == 0;
        EXPECT_EQ(owner_calls,owner ? result.report.preconditioner_evaluations : 0);
    }
}

TEST(AllKPtMidpoint, PreconditionerActsOnOriginalEquationForFiniteRotation)
{
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        const double gap = 10.0;
        const double h = 1.0;
        const double modified_gap = gap*(1+h*h*gap*gap/12);
        const double initial_norm = std::sqrt(0.7);
        const Blocks left{{initial_norm,0.0}};
        const Matrix physical_h{0.0,Complex(0,gap),Complex(0,-gap),0.0};
        module_rt::FrozenGapPreconditioner frozen(2,1,physical_h,left[0],h,1e-12,1e-11);
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Finite rotation all ranks");
            ++calls;
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = {{-modified_gap*midpoint[0][1],modified_gap*midpoint[0][0]}};
            return result;
        };
        const auto preconditioner = [&](const Blocks& residual) {
            const Matrix step = frozen.apply(residual[0]);
            return Blocks{step};
        };
        module_rt::AllKPtMidpointSettings settings;
        settings.inner_solver = module_rt::ActualMapDefectInnerSolver::RelaxedPicard;
        settings.relaxation = 1.0;
        settings.max_iterations = 4;
        const auto result = module_rt::solve_all_k_pt_midpoint(grid.layout,2,{1},left,h,
            provider,preconditioner,settings);
        const double phase = h*modified_gap/2;
        const Matrix expected{initial_norm*(1-phase*phase)/(1+phase*phase),
            initial_norm*2*phase/(1+phase*phase)};
        const Matrix error = add(result.endpoint[0],expected,-1);
        EXPECT_LT(norm(error),1e-12);
        EXPECT_LE(calls,4);
        EXPECT_EQ(calls,result.report.stage_evaluations);
        EXPECT_TRUE(result.report.fresh_verified);
        EXPECT_LE(result.report.map.max_scaled,settings.map_tolerance);
        EXPECT_LE(result.report.equation.max_scaled,settings.equation_tolerance);
        EXPECT_LE(result.report.gram.max_scaled,settings.gram_tolerance);
        std::ostringstream summary;
        summary << std::setprecision(17) << "ALL_K_ORIGINAL_RESIDUAL rank=" << grid.rank
            << " rows=" << rows << " provider_evaluations=" << calls
            << " equation=" << result.report.equation.max_scaled
            << " gram=" << result.report.gram.max_scaled << '\n';
        const std::string text = summary.str();
        std::fwrite(text.data(),1,text.size(),stderr);
    }
}

TEST(AllKPtMidpoint, ExplicitGuessNeedsFreshEvaluationAndChangedProviderIsResolved)
{
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        const Blocks left{{1.0,0.0,0.0}};
        const double h = 0.5;
        double frequency = 0.2;
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Explicit guess provider all ranks");
            ++calls;
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = {{-frequency*midpoint[0][1],frequency*midpoint[0][0],0.0}};
            return result;
        };
        const auto identity = [](const Blocks& residual) { return residual; };
        module_rt::AllKPtMidpointSettings settings;
        const auto cold = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,h,
            provider,identity,settings);
        const int cold_calls = calls;
        calls = 0;
        const auto warm = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,h,
            cold.endpoint,provider,identity,settings);
        EXPECT_EQ(calls,2);
        EXPECT_GT(cold_calls,calls);
        EXPECT_TRUE(warm.report.fresh_verified);
        EXPECT_EQ(warm.report.fresh_evaluations,1);
        EXPECT_LT(distance(warm.endpoint,cold.endpoint),1e-13);
        frequency = 0.3;
        calls = 0;
        const auto changed = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,h,
            cold.endpoint,provider,identity,settings);
        const double phase = h*frequency/2;
        const Matrix expected{(1-phase*phase)/(1+phase*phase),2*phase/(1+phase*phase),0.0};
        const Matrix error = add(changed.endpoint[0],expected,-1);
        EXPECT_GT(calls,2);
        EXPECT_LT(norm(error),1e-12);
        EXPECT_TRUE(changed.report.fresh_verified);
        EXPECT_LE(changed.report.map.max_scaled,settings.map_tolerance);
        EXPECT_LE(changed.report.equation.max_scaled,settings.equation_tolerance);
        EXPECT_LE(changed.report.gram.max_scaled,settings.gram_tolerance);
        EXPECT_EQ(left,Blocks({{1.0,0.0,0.0}}));
    }
}

TEST(AllKPtMidpoint, EquationConvergenceKeepsMapAndGramAsDiagnostics)
{
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        const Blocks left{{1.0,0.0,0.0}};
        const Blocks guess{{1.0+1e-8,0.0,0.0}};
        int calls = 0;
        const auto provider = [&](const Blocks&) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Equation-only provider all ranks");
            ++calls;
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = {{0.0,0.0,0.0}};
            return result;
        };
        const auto identity = [](const Blocks& residual) { return residual; };
        module_rt::AllKPtMidpointSettings settings;
        settings.max_iterations = 1;
        settings.equation_tolerance = 1e-7;
        settings.map_tolerance = 1e-14;
        settings.gram_tolerance = 1e-14;
        const auto solved = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,0.5,
            guess,provider,identity,settings);
        EXPECT_TRUE(solved.report.fresh_verified);
        EXPECT_EQ(calls,2);
        EXPECT_EQ(solved.report.iterations,1);
        EXPECT_LE(solved.report.equation.max_scaled,settings.equation_tolerance);
        EXPECT_LE(solved.report.equation.joint_scaled,settings.equation_tolerance);
        EXPECT_GT(solved.report.map.max_scaled,settings.map_tolerance);
        EXPECT_GT(solved.report.gram.max_scaled,settings.gram_tolerance);
        EXPECT_EQ(solved.endpoint,guess);
        EXPECT_EQ(left,Blocks({{1.0,0.0,0.0}}));
    }
}

TEST(AllKPtMidpoint, TinyDampedUpdateDoesNotReplaceEquationConvergence)
{
    Grid grid(true);
    const Blocks left{{1.0,0.0,0.0}};
    Blocks first_midpoint;
    Blocks last_midpoint;
    int calls = 0;
    const auto provider = [&](const Blocks& midpoint) {
        module_rt::actual_map_defect_require_all(grid.layout,true,"Damped-update provider all ranks");
        ++calls;
        if (calls == 1) { first_midpoint = midpoint; }
        last_midpoint = midpoint;
        module_rt::AllKPtStageResult result;
        result.success = true;
        result.modified_velocity = {{-0.2*midpoint[0][1],0.2*midpoint[0][0],0.0}};
        return result;
    };
    const auto tiny_inverse = [](const Blocks& residual) {
        Blocks step = residual;
        for (Matrix& block : step)
        {
            for (Complex& value : block) { value *= 1e-12; }
        }
        return step;
    };
    module_rt::AllKPtMidpointSettings settings;
    settings.max_iterations = 1;
    settings.anderson.max_backtracks = 0;
    settings.equation_tolerance = 1e-10;
    module_rt::AllKPtMidpointResult published;
    published.endpoint = {{Complex(42,-7)}};
    std::string failure;
    try
    {
        published = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,1.0,
            provider,tiny_inverse,settings);
    }
    catch (const std::exception& error) { failure = error.what(); }
    ASSERT_FALSE(failure.empty());
    EXPECT_GE(calls,2);
    EXPECT_LT(distance(first_midpoint,last_midpoint),1e-12);
    EXPECT_GT(diagnostic_number(failure,"equation_max"),settings.equation_tolerance);
    EXPECT_EQ(published.endpoint,Blocks({{Complex(42,-7)}}));
    EXPECT_EQ(left,Blocks({{1.0,0.0,0.0}}));
}

TEST(AllKPtMidpoint, ExplicitGuessInvalidityIsCollectiveBeforeProvider)
{
    Grid grid(true);
    const Blocks left{{1.0,0.0,0.0}};
    for (int scenario = 0; scenario < 4; ++scenario)
    {
        if (scenario == 3 && grid.size == 1) { continue; }
        Blocks guess = left;
        if (scenario == 0) { guess.clear(); }
        if (scenario == 1) { guess[0].pop_back(); }
        if (scenario == 2) { guess[0][1] = std::numeric_limits<double>::quiet_NaN(); }
        if (scenario == 3 && grid.rank == 0) { guess[0][1] = 1e-8; }
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            ++calls;
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = midpoint;
            return result;
        };
        const auto identity = [](const Blocks& residual) { return residual; };
        module_rt::AllKPtMidpointSettings settings;
        EXPECT_THROW(module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,0.5,
            guess,provider,identity,settings),std::exception);
        EXPECT_EQ(calls,0);
    }
}

TEST(AllKPtMidpoint, PreconditionedRaggedFeedbackMatchesIndependentRootAndEndpointMetrics)
{
    Grid grid(true);
    const Blocks left = accepted_left();
    const Model model;
    const auto expected = independent_newton(left,model,.2);
    const Matrix hamiltonian{0.0,0.0,0.0,0.0,.3,0.0,0.0,0.0,.8};
    std::vector<module_rt::FrozenGapPreconditioner> gaps;
    gaps.emplace_back(3,2,hamiltonian,left[0],.2,1e-12,1e-11);
    gaps.emplace_back(3,1,hamiltonian,left[1],.2,1e-12,1e-11);
    const auto provider = [&](const Blocks& midpoint) {
        module_rt::actual_map_defect_require_all(grid.layout,true,"Preconditioned joint provider all ranks");
        module_rt::AllKPtStageResult result;
        result.success = true;
        result.modified_velocity = model(midpoint);
        return result;
    };
    const auto preconditioner = [&](const Blocks& residual) {
        return Blocks{gaps[0].apply(residual[0]),gaps[1].apply(residual[1])};
    };
    module_rt::AllKPtMidpointSettings settings;
    const auto result = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{2,1},left,.2,provider,preconditioner,settings);
    EXPECT_LT(distance(result.endpoint,expected),2e-12);
    EXPECT_TRUE(result.report.fresh_verified);
    EXPECT_TRUE(result.report.preconditioner_enabled);
    const Matrix root_right{1.1,Complex(.03,.02),0.0,Complex(.03,-.02),.8,0.0,0.0,0.0,1.3};
    for (int k = 0; k < 2; ++k)
    {
        const int m = k == 0 ? 2 : 1;
        const auto coefficients = solve_linear(3,m,root_right,result.endpoint[k]);
        const auto metric = multiply(3,3,3,root_right,root_right);
        const auto sc = multiply(3,m,3,metric,coefficients);
        EXPECT_LT(norm(add(cross(3,m,coefficients,sc),cross(3,m,left[k],left[k]),-1)),2e-12);
    }
}

TEST(AllKPtMidpoint, InvalidPreconditionersFailCollectivelyBeforePublishing)
{
    Grid grid(false);
    const Blocks left = accepted_left();
    const Model model;
    for (int scenario = 0; scenario < 4; ++scenario)
    {
        if (scenario == 3 && grid.size == 1) { continue; }
        int calls = 0;
        const auto provider = [&](const Blocks& midpoint) {
            module_rt::actual_map_defect_require_all(grid.layout,true,"Invalid-preconditioner provider all ranks");
            ++calls;
            module_rt::AllKPtStageResult result;
            result.success = true;
            result.modified_velocity = model(midpoint);
            return result;
        };
        module_rt::AllKPtResidualPreconditioner preconditioner;
        if (scenario != 3 || grid.rank == 0)
        {
            preconditioner = [&](const Blocks& residual) {
                Blocks output = residual;
                if (scenario == 0) { output.pop_back(); }
                if (scenario == 1) { output[0][0] = std::numeric_limits<double>::quiet_NaN(); }
                if (scenario == 2) { throw std::runtime_error("Injected preconditioner failure"); }
                return output;
            };
        }
        module_rt::AllKPtMidpointResult published;
        published.endpoint = {{42.0}};
        module_rt::AllKPtMidpointSettings settings;
        EXPECT_THROW(published=module_rt::solve_all_k_pt_midpoint(grid.layout,3,{2,1},left,.2,
            provider,preconditioner,settings),std::exception);
        EXPECT_EQ(calls,scenario == 3 ? 0 : 1);
        EXPECT_EQ(published.endpoint,Blocks({{42.0}}));
        EXPECT_EQ(left,accepted_left());
    }
}

TEST(AllKPtMidpoint, FreshChecksTheConvergedPreconditionedIterate)
{
    Grid grid(true);
    const Blocks left{{1.0,1e-16,0.0}};
    const auto velocity = [](const Blocks& midpoint) {
        const Matrix& q = midpoint[0];
        const double gram = std::pow(norm(q),2);
        const double rayleigh = 100*std::norm(q[1])/gram;
        return Blocks{{Complex(0,rayleigh)*q[0],Complex(0,rayleigh-100)*q[1],0.0}};
    };
    module_rt::AllKPtMidpointSettings settings;
    settings.max_iterations = 1;
    const auto vleft = velocity(left);
    const auto mapped = module_rt::gram_tangent_cayley_step(3,1,1,left[0],left[0],vleft[0],1.0,settings.cayley);
    const Blocks mapped_midpoint{{(left[0][0]+mapped.endpoint[0])/2.0,
        (left[0][1]+mapped.endpoint[1])/2.0,0.0}};
    Matrix mapped_equation = add(mapped.endpoint,left[0],-1);
    mapped_equation = add(mapped_equation,velocity(mapped_midpoint)[0],-1);
    const double mapped_error = norm(mapped_equation)/2;
    EXPECT_GT(mapped_error,1e-13);
    int calls = 0;
    const auto provider = [&](const Blocks& midpoint) {
        module_rt::actual_map_defect_require_all(grid.layout,true,"Fresh-iterate provider all ranks");
        ++calls;
        module_rt::AllKPtStageResult result;
        result.success = true;
        result.modified_velocity = velocity(midpoint);
        return result;
    };
    EXPECT_THROW(module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,1.0,provider,settings),std::exception);
    calls = 0;
    const auto identity = [](const Blocks& residual) { return residual; };
    const auto solved = module_rt::solve_all_k_pt_midpoint(grid.layout,3,{1},left,1.0,provider,identity,settings);
    EXPECT_EQ(solved.endpoint,left);
    EXPECT_EQ(calls,2);
    EXPECT_EQ(solved.report.fresh_evaluations,1);
    EXPECT_TRUE(solved.report.fresh_verified);
    EXPECT_LE(solved.report.map.max_scaled,settings.map_tolerance);
    EXPECT_LE(solved.report.equation.max_scaled,settings.equation_tolerance);
    EXPECT_LE(solved.report.gram.max_scaled,settings.gram_tolerance);
    std::ostringstream summary;
    summary << std::setprecision(17) << "ALL_K_FRESH_ITERATE rank=" << grid.rank
        << " projected_equation=" << mapped_error << " verified_equation=" << solved.report.equation.max_scaled
        << " provider_evaluations=" << calls << " fresh_evaluations=" << solved.report.fresh_evaluations << '\n';
    const std::string text = summary.str();
    std::fwrite(text.data(),1,text.size(),stderr);
}

TEST(AllKPtMidpoint, GeometrySplitRecoversTheExactStationaryMultioccupiedRoot)
{
    const int n = 8;
    const int m = 6;
    const double h = 4.13;
    const std::vector<double> energy{-3.0,-2.5,-1.3,0.7,3.0,9.0,13.0,23.0};
    Matrix physical_h(n*n);
    Matrix qleft(n*m);
    Matrix guess(n*m);
    for (int row = 0; row < n; ++row) { physical_h[row+n*row] = energy[row]; }
    for (int column = 0; column < m; ++column)
    {
        qleft[column+n*column] = 1.0;
        for (int row = 0; row < m; ++row)
        {
            guess[row+n*column] = 0.02/(1.0+row+column);
        }
        guess[column+n*column] += 1.0;
    }
    for (const bool rows : {false,true})
    {
        Grid grid(rows);
        grid.layout.set(n,n,1,grid.context);
        const module_rt::FrozenGapPreconditioner gap(n,m,physical_h,qleft,h,1e-12,1e-11);
        for (const bool split : {false,true})
        {
            int calls = 0;
            const auto provider = [&](const Blocks& midpoint) {
                module_rt::actual_map_defect_require_all(grid.layout,true,"Stationary multioccupied provider all ranks");
                ++calls;
                Matrix action = midpoint[0];
                for (int column = 0; column < m; ++column)
                {
                    for (int row = 0; row < n; ++row)
                    {
                        action[row+n*column] *= Complex(0,-energy[row]);
                    }
                }
                module_rt::PtAffineActionSettings affine;
                affine.action_policy = module_rt::PtAffineActionPolicy::GeneralAmbient;
                const auto rhs = module_rt::pt_affine_rhs(n,m,midpoint[0],action,affine);
                module_rt::AllKPtStageResult result;
                result.success = true;
                result.modified_velocity = {rhs.value};
                return result;
            };
            const auto inverse = [&](const Blocks& residual) {
                Blocks output(1);
                if (split) { output[0] = gap.apply_geometry_split(residual[0]); }
                else { output[0] = gap.apply(residual[0]); }
                return output;
            };
            module_rt::AllKPtMidpointSettings settings;
            settings.max_iterations = 80;
            settings.equation_tolerance = 1e-11;
            module_rt::AllKPtMidpointResult solved;
            std::string failure;
            try
            {
                solved = module_rt::solve_all_k_pt_midpoint(grid.layout,n,{m},{qleft},h,
                    {guess},provider,inverse,settings);
            }
            catch (const std::exception& error) { failure = error.what(); }
            if (split)
            {
                ASSERT_TRUE(failure.empty()) << failure;
                EXPECT_TRUE(solved.report.fresh_verified);
                EXPECT_LE(solved.report.iterations,5);
                EXPECT_LT(distance(solved.endpoint,Blocks({qleft})),1e-9);
            }
            else if (failure.empty())
            {
                EXPECT_LT(distance(solved.endpoint,Blocks({qleft})),1e-9);
            }
            std::ostringstream row;
            row << "ALL_K_GEOMETRY_SPLIT rank=" << grid.rank << " rows=" << rows
                << " split=" << split << " success=" << failure.empty() << " calls=" << calls;
            if (failure.empty())
            {
                row << " iterations=" << solved.report.iterations
                    << " equation=" << solved.report.equation.max_scaled;
            }
            row << '\n';
            const std::string text = row.str();
            std::fwrite(text.data(),1,text.size(),stderr);
        }
    }
}

TEST(AllKPtMidpoint, SharedRealLeastSquaresUsesBothComplexComponentsAndTruncatesRank)
{
    const Matrix first{Complex(1,2),Complex(-.5,.3)};
    const Matrix second{Complex(.2,-.4),Complex(.7,.8)};
    Matrix residual(first.size());
    for(std::size_t i=0;i<residual.size();++i)
    {
        residual[i]=1.3*first[i]-.6*second[i];
    }
    const Blocks columns{first,second};
    const module_rt::ActualMapDefectAndersonSettings settings;
    module_rt::AllKPtMidpointReport report;
    const std::vector<double> coefficients=module_rt::all_k_pt_real_least_squares(columns,residual,settings,report);
    ASSERT_EQ(coefficients.size(),2u);
    EXPECT_NEAR(coefficients[0],1.3,1e-14);
    EXPECT_NEAR(coefficients[1],-.6,1e-14);
    EXPECT_EQ(report.svd_factorizations,1);
    EXPECT_EQ(report.last_svd_rank,2);
    const Blocks dependent{first,first};
    const std::vector<double> rank_one=module_rt::all_k_pt_real_least_squares(dependent,first,settings,report);
    EXPECT_EQ(report.last_svd_rank,1);
    EXPECT_NEAR(rank_one[0]+rank_one[1],1.0,1e-14);
}

TEST(AllKPtMidpoint, SharedRealLeastSquaresRejectsBadInputBeforeFactorization)
{
    const Matrix residual{Complex(1,.2),Complex(.3,-.4)};
    const Blocks columns{residual};
    module_rt::ActualMapDefectAndersonSettings settings;
    module_rt::AllKPtMidpointReport report;
    const Blocks empty;
    const Blocks wrong{{1.0}};
    EXPECT_THROW(module_rt::all_k_pt_real_least_squares(empty,residual,settings,report),std::exception);
    EXPECT_THROW(module_rt::all_k_pt_real_least_squares(wrong,residual,settings,report),std::exception);
    Matrix invalid(residual);
    invalid[0]=std::numeric_limits<double>::infinity();
    EXPECT_THROW(module_rt::all_k_pt_real_least_squares(columns,invalid,settings,report),std::exception);
    settings.svd_relative_cutoff=0.0;
    EXPECT_THROW(module_rt::all_k_pt_real_least_squares(columns,residual,settings,report),std::exception);
    EXPECT_EQ(report.svd_factorizations,0);
}
