#include "source_lcao/module_rt/force_rt_overlap_kernel.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/klist.h"
#include "source_estate/module_dm/dm_holder.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/hamilt.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <string>
#include <memory>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using Dense = std::array<Complex,4>;

Dense multiply(const Dense& a, const Dense& b)
{
    Dense result = {};
    for (int col = 0; col < 2; ++col)
    { for (int row = 0; row < 2; ++row)
    { for (int mid = 0; mid < 2; ++mid) { result[row+2*col] += a[row+2*mid]*b[mid+2*col]; } } }
    return result;
}

std::vector<Complex> local_block(const Dense& dense, const Parallel_Orbitals& layout)
{
    std::vector<Complex> result(std::max<std::size_t>(1,layout.get_local_size()),0.0);
    for (int col = 0; col < layout.get_col_size(); ++col)
    { for (int row = 0; row < layout.get_row_size(); ++row)
    { result[row+col*layout.get_row_size()] = dense[layout.local2global_row(row)+2*layout.local2global_col(col)]; } }
    return result;
}

class Endpoint : public hamilt::Hamilt<Complex>
{
public:
    explicit Endpoint(const Parallel_Orbitals& layout) : layout_(layout) {}
    void append(const Dense& h, const Dense& s)
    {
        h_.push_back(local_block(h,layout_));
        s_.push_back(local_block(s,layout_));
    }
    void updateHk(const int k) override { active_ = k; }
    void matrix(hamilt::MatrixBlock<Complex>& h, hamilt::MatrixBlock<Complex>& s) override
    {
        h.p = h_.at(active_).data();
        s.p = s_.at(active_).data();
        h.row = layout_.get_row_size();
        s.row = layout_.get_row_size();
        h.col = layout_.get_col_size();
        s.col = layout_.get_col_size();
        h.desc = layout_.desc;
        s.desc = layout_.desc;
    }
private:
    const Parallel_Orbitals& layout_;
    std::vector<std::vector<Complex>> h_;
    std::vector<std::vector<Complex>> s_;
    int active_ = 0;
};

void check_overlap_force(const int channels, const bool distribute_rows, const bool spinor)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank,&size);
    ASSERT_TRUE(size == 1 || size == 2 || size == 4);
    int context = 0;
    Cblacs_get(-1,0,&context);
    std::vector<int> ranks(size);
    for (int i = 0; i < size; ++i) { ranks[i] = size-1-i; }
    const int grid_rows = distribute_rows ? size : 1;
    const int grid_cols = size/grid_rows;
    Cblacs_gridmap(&context,ranks.data(),grid_rows,grid_rows,grid_cols);
    {
        Parallel_Orbitals layout;
        layout.set(2,2,1,context);
        EXPECT_EQ(layout.get_coord_row(), (size-1-rank)%grid_rows);
        EXPECT_EQ(layout.get_coord_col(), (size-1-rank)/grid_rows);
        if (size == 4)
        {
            if (distribute_rows)
            {
                EXPECT_EQ(layout.nrow, rank < 2 ? 0 : 1);
                EXPECT_EQ(layout.ncol, 2);
            }
            else
            {
                EXPECT_EQ(layout.nrow, 2);
                EXPECT_EQ(layout.ncol, rank < 2 ? 0 : 1);
            }
        }
        const int trace[1] = {0};
        layout.set_atomic_trace(trace,1,2);
        UnitCell cell;
        Atom atom;
        cell.atoms = &atom;
        cell.ntype = 1;
        cell.nat = 1;
        cell.lat0 = 2.0;
        cell.latvec = ModuleBase::Matrix3(1.0,0.2,0.3,0,1.1,0,0,0,1.5);
        cell.a1 = {1.0,0.2,0.3};
        cell.a2 = {0,1.1,0};
        cell.a3 = {0,0,1.5};
        cell.st.iat2it = new int[1]{0};
        cell.st.iat2ia = new int[1]{0};
        atom.na = 1;
        atom.nw = spinor ? 1 : 2;
        const int npol = spinor ? 2 : 1;
        cell.set_iat2iwt_for_test({0}, npol);
        atom.tau = {{0.2,0.3,0.1}};
        Dense s = {1.4,Complex(0.2,0.1),Complex(0.2,-0.1),1.1};
        if (spinor) { s = {1.4,0.0,0.0,1.4}; }
        const Complex determinant = s[0]*s[3]-s[1]*s[2];
        const Dense inverse = {s[3]/determinant,-s[1]/determinant,-s[2]/determinant,s[0]/determinant};
        const int translations[3] = {-1,0,1};
        std::vector<std::unique_ptr<hamilt::HContainer<double>>> owners;
        std::vector<hamilt::HContainer<double>*> derivatives;
        for (int dir = 0; dir < 3; ++dir)
        {
            std::unique_ptr<hamilt::HContainer<double>> block(new hamilt::HContainer<double>(&layout));
            if (!layout.is_invalid_atom_pair(0,0))
            {
                for (const int r : translations)
                {
                    hamilt::AtomPair<double> pair(0,0,r,0,0,&layout);
                    pair.allocate(nullptr,true);
                    for (int row = 0; row < layout.get_row_size(); ++row)
                    { for (int col = 0; col < layout.get_col_size(); ++col)
                    {
                        const int gr = layout.local2global_row(row);
                        const int gc = layout.local2global_col(col);
                        double value = (dir+1)*0.07*(1+gr+2*gc)*(r+2);
                        if (spinor) { value = gr == gc ? (dir+1)*0.07*(r+2) : 0.0; }
                        pair.get_pointer(0)[row*layout.get_col_size()+col] = value;
                    } }
                    block->insert_pair(pair);
                }
            }
            derivatives.push_back(block.get());
            owners.push_back(std::move(block));
        }
        const ModuleBase::Vector3<double> electric_ry(0.08,-0.03,0.04);
        for (int frame = 0; frame < 3; ++frame)
        {
            const ModuleBase::Vector3<double> a(0.17*(frame+1),-0.09,0.06);
            const double a_dot_r = 2.0*(a.x+0.2*a.y+0.3*a.z);
            const double e_dot_r = 2.0*(electric_ry.x+0.2*electric_ry.y+0.3*electric_ry.z);
            std::map<ModuleBase::Vector3<int>,Complex> phase;
            for (const int r : translations) { phase[{r,0,0}] = std::polar(1.0,a_dot_r*r); }
            K_Vectors points;
            points.set_nks(2*channels);
            points.para_k.kpar = 1;
            for (int spin = 0; spin < channels; ++spin)
            {
                points.kvec_d.push_back({0.13,0.07,0});
                points.kvec_d.push_back({-0.13,0.07,0});
                points.isk.push_back(spin);
                points.isk.push_back(spin);
            }
            module_dm::Setup_DM<Complex> density;
            const int nspin = spinor ? 4 : channels;
            density.dm = new module_dm::DensityMatrix<Complex,double>(&layout,channels,points.kvec_d,2,nspin);
            Endpoint endpoint(layout);
            double expected[3] = {};
            std::vector<double> expected_terms;
            std::vector<Dense> expected_h;
            std::vector<Dense> expected_q;
            std::vector<Dense> expected_b;
            std::vector<Dense> expected_y;
            for (int k = 0; k < points.get_nks(); ++k)
            {
                const double scale = 1.0+0.2*k+0.1*frame;
                Dense h = {0.8,Complex(0.13,0.07),Complex(0.11,-0.09),1.6};
                Dense q = {0.6,Complex(0.07,0.04),Complex(0.07,-0.04),0.25};
                for (int i = 0; i < 4; ++i) { h[i] *= scale; q[i] *= 0.5*scale; }
                expected_h.push_back(h);
                expected_q.push_back(q);
                endpoint.append(h,s);
                auto local = local_block(q,layout);
                local.resize(layout.get_local_size());
                density.dm->get_dmk_vec()[k] = local;
                const Dense qt = {q[0],q[2],q[1],q[3]};
                const Dense hd = {std::conj(h[0]),std::conj(h[2]),std::conj(h[1]),std::conj(h[3])};
                const auto qh = multiply(qt,hd);
                const auto qhs = multiply(qh,inverse);
                for (int dir = 0; dir < 3; ++dir)
                {
                    Dense d = {};
                    Dense dot = {};
                    for (const int r : translations)
                    {
                        const Complex factor = std::polar(1.0,(ModuleBase::TWO_PI*points.kvec_d[k].x+a_dot_r)*r);
                        for (int col = 0; col < 2; ++col)
                        { for (int row = 0; row < 2; ++row)
                        {
                            double value = (dir+1)*0.07*(1+row+2*col)*(r+2);
                            if (spinor) { value = row == col ? (dir+1)*0.07*(r+2) : 0.0; }
                            d[row+2*col] += factor*value;
                            dot[row+2*col] += factor*(value*e_dot_r*r);
                        } }
                    }
                    const auto first = multiply(qhs,d);
                    const auto second = multiply(qt,dot);
                    expected_b.push_back(d);
                    expected_y.push_back(dot);
                    const double term = (2.0*(first[0]+first[3])-second[0]-second[3]).real();
                    expected[dir] += term;
                    expected_terms.push_back(term);
                }
            }
            const auto before = density.dm->get_dmk_vec();
            ModuleBase::matrix force(1,3);
            const module_rt::OverlapForceObserver no_observer;
            int observed = 0;
            const module_rt::OverlapForceObserver observer = [&](const module_rt::OverlapForceView& v) {
                EXPECT_EQ(v.ik*3+v.direction, observed++);
                EXPECT_EQ(v.nks, points.get_nks());
                EXPECT_EQ(v.spin, points.isk[v.ik]);
                EXPECT_EQ(v.local_size, static_cast<std::size_t>(layout.get_local_size()));
                EXPECT_EQ(&v.layout, &layout);
                for (int d = 0; d < 3; ++d)
                {
                    EXPECT_DOUBLE_EQ(v.a_ha[d], a[d]);
                    EXPECT_DOUBLE_EQ(v.electric_field_ry[d], electric_ry[d]);
                    EXPECT_DOUBLE_EQ(v.kvec_d[d], points.kvec_d[v.ik][d]);
                }
                const Dense* dense[] = {&expected_h[v.ik], &s, &expected_q[v.ik],
                    &expected_b[v.ik*3+v.direction], &expected_y[v.ik*3+v.direction]};
                const Complex* actual[] = {v.h, v.s, v.dmk, v.b, v.y};
                for (int m = 0; m < 5; ++m)
                {
                    const auto wanted = local_block(*dense[m], layout);
                    for (std::size_t i = 0; i < v.local_size; ++i)
                    { EXPECT_NEAR(std::abs(actual[m][i]-wanted[i]), 0.0, 1e-14); }
                }
            };
            std::vector<double> terms(expected_terms.size(), 0.0);
            module_rt::OverlapForcePath path;
            path.increments = &terms;
            module_rt::force_rt_overlap_kernel(force, density, endpoint, points, layout, cell,
                                              derivatives, phase, a, electric_ry, observer, path);
            const int count = static_cast<int>(terms.size());
            Parallel_Reduce::reduce_comm_in_place(terms.data(), count, MPI_SUM, layout.comm());
            for (int i = 0; i < count; ++i)
            {
                EXPECT_NEAR(terms[i], expected_terms[i], 2.e-13);
            }
            EXPECT_EQ(observed, 3*points.get_nks());
            ModuleBase::matrix unobserved(1,3);
            module_rt::force_rt_overlap_kernel(unobserved,density,endpoint,points,layout,cell,derivatives,phase,a,electric_ry,no_observer);
            for (int dir = 0; dir < 3; ++dir)
            {
                EXPECT_GT(std::abs(expected[dir]),0.01);
                EXPECT_NEAR(force(0,dir),expected[dir],2e-13);
                EXPECT_DOUBLE_EQ(force(0,dir),unobserved(0,dir));
            }
            EXPECT_EQ(density.dm->get_dmk_vec(),before);
            if (frame == 0)
            {
                auto invalid_e = electric_ry;
                if (rank == 0) { invalid_e.y = std::numeric_limits<double>::quiet_NaN(); }
                ModuleBase::matrix untouched(1,3);
                EXPECT_THROW(module_rt::force_rt_overlap_kernel(untouched,density,endpoint,points,
                    layout,cell,derivatives,phase,a,invalid_e,no_observer),std::invalid_argument);
                for (int dir = 0; dir < 3; ++dir) { EXPECT_DOUBLE_EQ(untouched(0,dir),0.0); }
                Endpoint singular(layout);
                const Dense singular_s = {1.0,0.0,0.0,0.0};
                const Dense simple_h = {0.8,0.0,0.0,1.6};
                for (int k = 0; k < points.get_nks(); ++k) { singular.append(simple_h,singular_s); }
                EXPECT_THROW(module_rt::force_rt_overlap_kernel(untouched,density,singular,points,
                    layout,cell,derivatives,phase,a,electric_ry,no_observer),std::runtime_error);
                for (int dir = 0; dir < 3; ++dir) { EXPECT_DOUBLE_EQ(untouched(0,dir),0.0); }
                auto wrong_phase = phase;
                if (layout.get_coord_col() == 0) { wrong_phase[{1,0,0}] *= Complex(0,1); }
                EXPECT_THROW(module_rt::force_rt_overlap_kernel(untouched,density,endpoint,points,
                    layout,cell,derivatives,wrong_phase,a,electric_ry,no_observer),std::invalid_argument);
                for (int dir = 0; dir < 3; ++dir) { EXPECT_DOUBLE_EQ(untouched(0,dir),0.0); }
                const module_rt::OverlapForceObserver failing = [&](const module_rt::OverlapForceView&) {
                    if (rank == 0) { throw std::runtime_error("one rank writer failed"); }
                };
                EXPECT_THROW(module_rt::force_rt_overlap_kernel(untouched,density,endpoint,points,
                    layout,cell,derivatives,phase,a,electric_ry,failing),std::runtime_error);
                for (int dir = 0; dir < 3; ++dir) { EXPECT_DOUBLE_EQ(untouched(0,dir),0.0); }
            }
        }
    }
    Cblacs_gridexit(context);
}

// At E=0 the native kernel uses X=D H S^-1, not its Hermitian part.
// Only when B is anti-Hermitian does the net contraction reduce to
// Re Tr[(X-X^dagger) B]. Test both premises independently.
void check_zero_field_stationarity(const bool stationary, const bool antisymmetric_gradient)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank,&size);
    ASSERT_TRUE(size == 1 || size == 2 || size == 4);
    int context = 0;
    Cblacs_get(-1,0,&context);
    std::vector<int> ranks(size);
    for (int i = 0; i < size; ++i) { ranks[i] = size-1-i; }
    const int grid_rows = 1;
    Cblacs_gridmap(&context,ranks.data(),grid_rows,grid_rows,size);
    {
        Parallel_Orbitals layout;
        layout.set(2,2,1,context);
        const int trace[1] = {0};
        layout.set_atomic_trace(trace,1,2);
        UnitCell cell;
        Atom atom;
        cell.atoms = &atom;
        cell.ntype = 1;
        cell.nat = 1;
        cell.lat0 = 1.0;
        cell.latvec = ModuleBase::Matrix3(1,0,0,0,1,0,0,0,1);
        cell.a1 = {1,0,0};
        cell.a2 = {0,1,0};
        cell.a3 = {0,0,1};
        cell.st.iat2it = new int[1]{0};
        cell.st.iat2ia = new int[1]{0};
        atom.na = 1;
        atom.nw = 2;
        atom.tau = {{0,0,0}};
        const Dense s = {1.4,Complex(0.2,0.1),Complex(0.2,-0.1),1.1};
        const Complex determinant = s[0]*s[3]-s[1]*s[2];
        const Dense inverse = {s[3]/determinant,-s[1]/determinant,-s[2]/determinant,s[0]/determinant};
        const double energy = 0.8;
        // C=(1/sqrt(S00),0), with a full-k occupation weight of 0.37.
        // This is a rank-one S-normalized occupied state, not D=identity.
        const double weight = 0.37;
        const Dense d = {weight/s[0],0.0,0.0,0.0};
        const Dense q = {d[0],d[2],d[1],d[3]};
        Dense h = {energy*s[0],energy*s[1],energy*s[2],1.7};
        if (!stationary)
        {
            const Complex defect(0.11,0.07);
            h[1] += defect;
            h[2] += std::conj(defect);
        }
        const Dense dh = multiply(d,h);
        const Dense x = multiply(dh,inverse);
        const Dense xd = {std::conj(x[0]),std::conj(x[2]),std::conj(x[1]),std::conj(x[3])};
        Dense anti_x = {};
        double stationarity_residual = 0.0;
        for (int i = 0; i < 4; ++i)
        {
            anti_x[i] = x[i]-xd[i];
            stationarity_residual = std::max(stationarity_residual,std::abs(anti_x[i]));
        }
        if (stationary) { EXPECT_LT(stationarity_residual,1e-14); }
        else { EXPECT_GT(stationarity_residual,1e-2); }
        K_Vectors points;
        points.set_nks(1);
        points.para_k.kpar = 1;
        points.kvec_d.push_back({0.23,0.07,0.0});
        module_dm::Setup_DM<Complex> density;
        density.dm = new module_dm::DensityMatrix<Complex,double>(&layout,1,points.kvec_d,1,1);
        auto local = local_block(q,layout);
        local.resize(layout.get_local_size());
        density.dm->get_dmk_vec()[0] = local;
        Endpoint endpoint(layout);
        endpoint.append(h,s);
        std::vector<std::unique_ptr<hamilt::HContainer<double>>> owners;
        std::vector<hamilt::HContainer<double>*> derivatives;
        double expected[3] = {};
        for (int dir = 0; dir < 3; ++dir)
        {
            const double b = 0.07*(dir+1);
            Dense gradient = {0.0,-b,b,0.0};
            if (!antisymmetric_gradient) { gradient[0] = 0.03*(dir+1); }
            const Dense contraction = multiply(x,gradient);
            const Dense diagnostic = multiply(anti_x,gradient);
            expected[dir] = 2.0*(contraction[0]+contraction[3]).real();
            const double anti_prediction = (diagnostic[0]+diagnostic[3]).real();
            if (antisymmetric_gradient) { EXPECT_NEAR(expected[dir],anti_prediction,1e-14); }
            else { EXPECT_GT(std::abs(expected[dir]-anti_prediction),1e-3); }
            std::unique_ptr<hamilt::HContainer<double>> block(new hamilt::HContainer<double>(&layout));
            if (!layout.is_invalid_atom_pair(0,0))
            {
                hamilt::AtomPair<double> pair(0,0,0,0,0,&layout);
                pair.allocate(nullptr,true);
                for (int row = 0; row < layout.get_row_size(); ++row)
                {
                    for (int col = 0; col < layout.get_col_size(); ++col)
                    {
                        const int gr = layout.local2global_row(row);
                        const int gc = layout.local2global_col(col);
                        pair.get_pointer(0)[row*layout.get_col_size()+col] = gradient[gr+2*gc].real();
                    }
                }
                block->insert_pair(pair);
            }
            derivatives.push_back(block.get());
            owners.push_back(std::move(block));
        }
        const ModuleBase::Vector3<double> zero(0,0,0);
        std::map<ModuleBase::Vector3<int>,Complex> phase;
        phase[{0,0,0}] = 1.0;
        const auto before = density.dm->get_dmk_vec();
        ModuleBase::matrix force(1,3);
        const module_rt::OverlapForceObserver no_observer;
        module_rt::force_rt_overlap_kernel(force,density,endpoint,points,layout,cell,derivatives,phase,zero,zero,no_observer);
        for (int dir = 0; dir < 3; ++dir)
        {
            EXPECT_NEAR(force(0,dir),expected[dir],2e-13);
            if (stationary && antisymmetric_gradient) { EXPECT_NEAR(force(0,dir),0.0,2e-13); }
            else { EXPECT_GT(std::abs(force(0,dir)),1e-3); }
        }
        EXPECT_EQ(density.dm->get_dmk_vec(),before);
    }
    Cblacs_gridexit(context);
}
}

TEST(ForceRtOverlapKernel, ZeroFieldStationaryStateHasZeroNetOverlap)
{
    check_zero_field_stationarity(true,true);
}
TEST(ForceRtOverlapKernel, ZeroFieldNonstationaryStateMatchesAntiHermitianContraction)
{
    check_zero_field_stationarity(false,true);
}
TEST(ForceRtOverlapKernel, ZeroFieldGradientDefectIsNotAStationarityDefect)
{
    check_zero_field_stationarity(true,false);
}
TEST(ForceRtOverlapKernel, FiniteEndpointDenseOracleAndEmptyColumns) { check_overlap_force(1,false,false); }
TEST(ForceRtOverlapKernel, SpinChannelsSummedExactlyOnce) { check_overlap_force(2,false,false); }
TEST(ForceRtOverlapKernel, FiniteEndpointDenseOracleAndEmptyRows) { check_overlap_force(1,true,false); }
TEST(ForceRtOverlapKernel, SpinChannelsWithEmptyRows) { check_overlap_force(2,true,false); }

TEST(ForceRtOverlapKernel, SpinorCoherencesFinitePhaseAndEmptyColumns)
{
    check_overlap_force(1, false, true);
}
TEST(ForceRtOverlapKernel, SpinorCoherencesFinitePhaseAndEmptyRows)
{
    check_overlap_force(1, true, true);
}

namespace
{
class ForceMode
{
public:
    ForceMode()
    {
        const char* prior = std::getenv("ABACUS_RT_FORCE");
        if (prior)
        {
            saved_ = prior;
            present_ = true;
        }
    }

    ~ForceMode()
    {
        if (present_)
        {
            set(saved_.c_str());
        }
        else
        {
            set(nullptr);
        }
    }

    void set(const char* mode) const
    {
#ifdef _WIN32
        const char* value = mode ? mode : "";
        EXPECT_EQ(0, _putenv_s("ABACUS_RT_FORCE", value));
#else
        if (mode)
        {
            EXPECT_EQ(0, setenv("ABACUS_RT_FORCE", mode, 1));
        }
        else
        {
            EXPECT_EQ(0, unsetenv("ABACUS_RT_FORCE"));
        }
#endif
    }

private:
    std::string saved_;
    bool present_ = false;
};
} // namespace

TEST(ForceRtOverlapKernel, DiagonalSpinChannelsObserverAndFailure)
{
    ForceMode mode;
    mode.set("diagonal");
    check_overlap_force(1, false, false);
    check_overlap_force(2, true, false);
    check_overlap_force(1, false, true);
}

TEST(ForceRtOverlapKernel, DiagonalTwoAtomsReversedGrid)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    ASSERT_TRUE(size == 1 || size == 2 || size == 4);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> ranks(size);
    for (int i = 0; i < size; ++i)
    {
        ranks[i] = size - 1 - i;
    }
    const int rows = size == 4 ? 2 : 1;
    const int columns = size / rows;
    Cblacs_gridmap(&context, ranks.data(), rows, rows, columns);
    {
        Parallel_Orbitals layout;
        layout.set(2, 2, 1, context);
        const int trace[2] = {0, 1};
        layout.set_atomic_trace(trace, 2, 2);
        UnitCell cell;
        Atom atom;
        cell.atoms = &atom;
        cell.ntype = 1;
        cell.nat = 2;
        cell.lat0 = 1.0;
        cell.latvec = ModuleBase::Matrix3(1,0,0,0,1,0,0,0,1);
        cell.a1 = {1,0,0};
        cell.a2 = {0,1,0};
        cell.a3 = {0,0,1};
        cell.st.iat2it = new int[2]{0,0};
        cell.st.iat2ia = new int[2]{0,1};
        atom.na = 2;
        atom.nw = 1;
        atom.tau = {{0,0,0},{0.31,0.2,0.1}};
        cell.set_iat2iwt_for_test({0,1}, 1);

        K_Vectors points;
        points.set_nks(1);
        points.para_k.kpar = 1;
        points.kvec_d.push_back({0.17,0.04,0});
        points.isk.push_back(0);
        const Dense h = {0.8,Complex(0.11,0.17),Complex(-0.08,0.09),1.25};
        const Dense s = {1.4,Complex(0.2,0.1),Complex(0.2,-0.1),1.1};
        const Dense d = {0.5,Complex(-0.08,0.04),Complex(-0.08,-0.04),0.25};
        Endpoint endpoint(layout);
        endpoint.append(h, s);
        module_dm::Setup_DM<Complex> density;
        density.dm = new module_dm::DensityMatrix<Complex,double>(&layout, 1, points.kvec_d, 1, 1);
        density.dm->get_dmk_vec()[0] = local_block(d, layout);

        // In a 2x2 grid the off-diagonal force contributions live on ranks
        // without a diagonal element. A total trace alone misses swapped atoms.
        hamilt::HContainer<double> derivative(&layout);
        for (int i = 0; i < 2; ++i)
        {
            for (int j = 0; j < 2; ++j)
            {
                if (!layout.is_invalid_atom_pair(i, j))
                {
                    hamilt::AtomPair<double> pair(i, j, 1, 0, 0, &layout);
                    pair.allocate(nullptr, true);
                    pair.get_pointer(0)[0] = 0.12 + 0.03 * i + 0.14 * j;
                    derivative.insert_pair(pair);
                }
            }
        }
        const std::vector<hamilt::HContainer<double>*> axes(3, &derivative);
        const ModuleBase::Vector3<double> a(0.21,0,0);
        const ModuleBase::Vector3<double> electric(0.13,0,0);
        std::map<ModuleBase::Vector3<int>, Complex> phase;
        phase[{1,0,0}] = std::polar(1.0,a.x);
        const module_rt::OverlapForceObserver observer;
        ForceMode mode;
        mode.set(nullptr);
        ModuleBase::matrix reference(2,3);
        module_rt::force_rt_overlap_kernel(reference, density, endpoint, points, layout, cell,
                                          axes, phase, a, electric, observer);
        EXPECT_GT(std::abs(reference(0,0) - reference(1,0)), 1.e-4);
        if (size > 1)
        {
            const char* choice = rank == 0 ? "diagonal" : "off";
            mode.set(choice);
            ModuleBase::matrix rejected(2,3);
            EXPECT_THROW(module_rt::force_rt_overlap_kernel(rejected, density, endpoint, points, layout, cell,
                                                          axes, phase, a, electric, observer), std::invalid_argument);
        }
        mode.set("diagonal");
        ModuleBase::matrix actual(2,3);
        module_rt::force_rt_overlap_kernel(actual, density, endpoint, points, layout, cell,
                                          axes, phase, a, electric, observer);
        for (int i = 0; i < 6; ++i)
        {
            EXPECT_NEAR(actual.c[i], reference.c[i], 2.e-13);
        }
    }
    Cblacs_gridexit(context);
}
