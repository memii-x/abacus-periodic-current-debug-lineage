#include "source_io/module_current/td_current_io.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cmath>

TEST(CurrentCommutator, AcceptedPhaseAndDistinctSpinHamiltonians)
{
    using C = std::complex<double>;
    Parallel_Orbitals pv;
    const int n = 4;
    ASSERT_EQ(pv.init(n, n, 1, MPI_COMM_WORLD), 0);
    const int trace[] = {0};
    pv.set_atomic_trace(trace, 1, n);
    hamilt::HContainer<C> up(&pv);
    for (int r = -1; r <= 1; ++r)
    {
        const ModuleBase::Vector3<int> vector(r, 0, 0);
        hamilt::AtomPair<C> pair(0, 0, vector, &pv);
        up.insert_pair(pair);
    }
    up.allocate(nullptr, true);
    hamilt::HContainer<C> down(up);
    hamilt::HContainer<C> overlap(up);
    for (int r = -1; r <= 1; ++r)
    {
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            for (int col = 0; col < pv.get_col_size(); ++col)
            {
                const int i = pv.local2global_row(row);
                const bool diagonal = i == pv.local2global_col(col);
                const double hu = r == 0 ? 0.8 + 0.1*i : 0.2 + 0.03*i;
                const double hd = r == 0 ? 1.6 + 0.2*i : 0.4 + 0.06*i;
                const double sv = r == 0 ? 1.1 + 0.1*i : 0.02 + 0.01*i;
                up.find_matrix(0, 0, r, 0, 0)->get_value(row, col) = diagonal ? hu : 0.0;
                down.find_matrix(0, 0, r, 0, 0)->get_value(row, col) = diagonal ? hd : 0.0;
                overlap.find_matrix(0, 0, r, 0, 0)->get_value(row, col) = diagonal ? sv : 0.0;
            }
        }
    }
    hamilt::HContainer<double> rx(&pv);
    const ModuleBase::Vector3<int> origin(0, 0, 0);
    hamilt::AtomPair<double> pair(0, 0, origin, &pv);
    rx.insert_pair(pair);
    rx.allocate(nullptr, true);
    hamilt::HContainer<double> ry(rx);
    hamilt::HContainer<double> rz(rx);
    const ModuleBase::Vector3<hamilt::HContainer<double>*> positions(&rx, &ry, &rz);
    UnitCell cell;
    cell.lat0 = 2.3;
    cell.latvec = ModuleBase::Matrix3(1,0,0, 0,1,0, 0,0,1);
    K_Vectors kv;
    kv.set_nks(4);
    kv.kvec_d = {{0.125,0,0}, {-0.125,0,0}, {0.125,0,0}, {-0.125,0,0}};
    kv.isk = {0,0,1,1};
    const ModuleBase::Vector3<double> a(0.23, 0, 0);
    std::map<ModuleBase::Vector3<int>, C> phase;
    for (int r = -1; r <= 1; ++r)
    {
        const ModuleBase::Vector3<int> vector(r, 0, 0);
        phase[vector] = std::exp(C(0, a.x*cell.lat0*r));
    }
    std::vector<std::array<std::vector<C>,3>> buffers(4);
    std::vector<ModuleBase::Vector3<C*>> velocity(4);
    for (int k = 0; k < 4; ++k)
    {
        for (int dir = 0; dir < 3; ++dir)
        {
            buffers[k][dir].resize(pv.get_local_size());
            velocity[k][dir] = buffers[k][dir].data();
        }
    }
    const std::vector<const hamilt::HContainer<C>*> spins = {&up, &down};
    const bool hybrid = true;
    ModuleIO::cal_velocity_basis_k_with_phase(cell, &pv, kv, positions, overlap,
                                             spins, hybrid, a, phase, velocity);
    for (int k = 0; k < 4; ++k)
    {
        const double theta = ModuleBase::TWO_PI*kv.kvec_d[k].x + a.x*cell.lat0;
        const double scale = kv.isk[k] + 1.0;
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            for (int col = 0; col < pv.get_col_size(); ++col)
            {
                const int i = pv.local2global_row(row);
                const bool diagonal = i == pv.local2global_col(col);
                const double h = scale*(0.8 + 0.1*i + 2*(0.2 + 0.03*i)*std::cos(theta));
                const double s = 1.1 + 0.1*i + 2*(0.02 + 0.01*i)*std::cos(theta);
                const double dh = -2*scale*(0.2 + 0.03*i)*std::sin(theta)*cell.lat0;
                const double ds = -2*(0.02 + 0.01*i)*std::sin(theta)*cell.lat0;
                const double expected = diagonal ? dh - h*ds/s : 0.0;
                const int index = row + col*pv.get_row_size();
                EXPECT_NEAR(std::abs(buffers[k][0][index] - expected), 0.0, 2e-13);
                EXPECT_NEAR(std::abs(buffers[k][1][index]), 0.0, 2e-13);
                EXPECT_NEAR(std::abs(buffers[k][2][index]), 0.0, 2e-13);
            }
        }
    }
    // A rank-local invalid spin must reject collectively before ScaLAPACK.
    if (pv.get_coord_row() == 0 && pv.get_coord_col() == 0) { kv.isk[3] = 2; }
    EXPECT_THROW(ModuleIO::cal_velocity_basis_k_with_phase(cell, &pv, kv, positions,
        overlap, spins, hybrid, a, phase, velocity), std::invalid_argument);
}
