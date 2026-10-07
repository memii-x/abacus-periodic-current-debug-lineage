#include "source_io/module_current/td_current_io.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cmath>
#include <fstream>
#include <stdexcept>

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

TEST(CurrentCommutator, NoncommutingPositionToWeightedCurrent)
{
    using C = std::complex<double>;
    const int n = 4;
    const int bands = 2;
    Parallel_Orbitals pv;
    ASSERT_EQ(pv.init(n, n, 1, MPI_COMM_WORLD), 0);
    const int trace[] = {0};
    pv.set_atomic_trace(trace, 1, n);
    std::ofstream unused;
    ASSERT_EQ(pv.set_nloc_wfc_Eij(bands, unused, unused), 0);
    const int lld = pv.get_row_size();
    pv.set_desc_wfc_Eij(n, bands, lld);
    hamilt::HContainer<C> up(&pv);
    const ModuleBase::Vector3<int> origin(0,0,0);
    hamilt::AtomPair<C> pair(0,0,origin,&pv);
    up.insert_pair(pair);
    up.allocate(nullptr, true);
    hamilt::HContainer<C> down(up);
    hamilt::HContainer<C> overlap(up);
    hamilt::HContainer<double> rx(&pv);
    hamilt::AtomPair<double> rpair(0,0,origin,&pv);
    rx.insert_pair(rpair);
    rx.allocate(nullptr, true);
    hamilt::HContainer<double> ry(rx);
    hamilt::HContainer<double> rz(rx);
    const double det = 1.2*1.4 - 0.1*0.1;
    const double h2[] = {0.8,0.2,0.2,1.6};
    const double s2[] = {1.2,0.1,0.1,1.4};
    const double r2[] = {0.3,0.07,0.07,-0.2};
    const double inv2[] = {1.4/det,-0.1/det,-0.1/det,1.2/det};
    C oracle[n*n] = {};
    for (int row = 0; row < n; ++row)
    {
        for (int col = 0; col < n; ++col)
        {
            if (row/2 != col/2) { continue; }
            const int i = row%2;
            const int j = col%2;
            double commutator = 0;
            for (int a = 0; a < 2; ++a)
            {
                for (int b = 0; b < 2; ++b)
                {
                    commutator += h2[i*2+a]*inv2[a*2+b]*r2[b*2+j]
                                  - r2[i*2+a]*inv2[a*2+b]*h2[b*2+j];
                }
            }
            oracle[row*n+col] = C(0,commutator);
        }
    }
    for (int row = 0; row < pv.get_row_size(); ++row)
    {
        for (int col = 0; col < pv.get_col_size(); ++col)
        {
            const int i = pv.local2global_row(row);
            const int j = pv.local2global_col(col);
            const bool same_block = i/2 == j/2;
            const int index = (i%2)*2 + j%2;
            up.find_matrix(0,0,0,0,0)->get_value(row,col) = same_block ? h2[index] : 0;
            down.find_matrix(0,0,0,0,0)->get_value(row,col) = same_block ? 2*h2[index] : 0;
            overlap.find_matrix(0,0,0,0,0)->get_value(row,col) = same_block ? s2[index] : 0;
            rx.find_matrix(0,0,0,0,0)->get_value(row,col) = same_block ? r2[index] : 0;
        }
    }
    UnitCell cell;
    cell.lat0 = 2.3;
    cell.latvec = ModuleBase::Matrix3(1,0,0,0,1,0,0,0,1);
    K_Vectors kv;
    kv.set_nks(2);
    kv.kvec_d = {{0.125,0,0},{0.125,0,0}};
    kv.isk = {0,1};
    const std::vector<const hamilt::HContainer<C>*> spins = {&up,&down};
    const ModuleBase::Vector3<hamilt::HContainer<double>*> positions(&rx,&ry,&rz);
    const ModuleBase::Vector3<double> a(0.23,0,0);
    const std::map<ModuleBase::Vector3<int>,C> phase = {{origin,C(1,0)}};
    const bool hybrid = true;
    std::vector<std::array<std::vector<C>,3>> buffers(2);
    std::vector<ModuleBase::Vector3<C*>> velocity(2);
    for (int k = 0; k < 2; ++k)
    {
        for (int dir = 0; dir < 3; ++dir)
        {
            buffers[k][dir].resize(pv.get_local_size());
            velocity[k][dir] = buffers[k][dir].data();
        }
    }
    ModuleIO::cal_velocity_basis_k_with_phase(cell,&pv,kv,positions,overlap,spins,hybrid,a,phase,velocity);
    for (int k = 0; k < 2; ++k)
    {
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            for (int col = 0; col < pv.get_col_size(); ++col)
            {
                const int i = pv.local2global_row(row);
                const int j = pv.local2global_col(col);
                const int index = row+col*pv.get_row_size();
                EXPECT_NEAR(std::abs(buffers[k][0][index] - (k+1.0)*oracle[i*n+j]),0,2e-13);
            }
        }
    }
    // Complex coefficients give a nonzero expectation of the imaginary
    // commutator. Two bands with four orbitals exercise distinct WFC/Eij sizes.
    const C coeff[] = {C(1,0),C(0,1),C(.2,0),C(0,.1),
                       C(.3,0),C(0,-.4),C(1,0),C(0,-.2)};
    psi::Psi<C> states(2,pv.ncol_bands,pv.nrow,pv.nrow,true);
    for (int k = 0; k < 2; ++k)
    {
        states.fix_k(k);
        for (int col = 0; col < pv.ncol_bands; ++col)
        {
            const int band = pv.local2global_col(col);
            for (int row = 0; row < pv.nrow; ++row)
            {
                states.get_pointer()[row+col*pv.nrow] = coeff[band*n+pv.local2global_row(row)];
            }
        }
    }
    std::vector<std::array<ModuleBase::ComplexMatrix,3>> band_velocity(2);
    for (auto& matrices : band_velocity)
    {
        for (auto& matrix : matrices) { matrix.create(bands,bands); }
    }
    ModuleIO::cal_velocity_matrix(&states,&pv,kv,velocity,band_velocity);
    ModuleBase::matrix weights(2,bands);
    weights(0,0)=0.4;
    weights(0,1)=0.1;
    weights(1,0)=0.2;
    weights(1,1)=0.3;
    double expected[2] = {};
    for (int k = 0; k < 2; ++k)
    {
        for (int b = 0; b < bands; ++b)
        {
            C value = 0;
            for (int i = 0; i < n; ++i)
            {
                for (int j = 0; j < n; ++j)
                {
                    value += std::conj(coeff[b*n+i])*(k+1.0)*oracle[i*n+j]*coeff[b*n+j];
                }
            }
            expected[k] -= weights(k,b)*value.real()/2.0;
        }
    }
    ASSERT_GT(std::abs(expected[0]),1e-3);
    std::vector<ModuleBase::Vector3<double>> current(2);
    ModuleIO::contract_current_comm_weights(weights,band_velocity,current);
    for (int k = 0; k < 2; ++k)
    {
        EXPECT_NEAR(current[k].x,expected[k],2e-13);
        EXPECT_NEAR(current[k].y,0,2e-13);
        EXPECT_NEAR(current[k].z,0,2e-13);
    }
}
