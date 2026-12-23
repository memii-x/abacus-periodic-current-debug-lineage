#include "source_io/module_current/td_current_io.h"
#include "source_lcao/module_rt/accepted.h"
#include "source_lcao/module_rt/endpoint_banks.h"
#include "source_lcao/module_rt/zone_readout.h"
#include "source_lcao/module_rt/zone_current.h"
#include "source_base/constants.h"
#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <fstream>
#include <stdexcept>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>
#include <sys/stat.h>
#ifdef _OPENMP
#include <omp.h>
#include <iterator>
#include <string>
#endif
#include "source_base/parallel_reduce.h"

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
    kv.isk[3] = 1;
    overlap.set_zero();
    EXPECT_THROW(ModuleIO::cal_velocity_basis_k_with_phase(cell,&pv,kv,positions,
        overlap,spins,hybrid,a,phase,velocity),std::runtime_error);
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
            ry.find_matrix(0,0,0,0,0)->get_value(row,col) = same_block ? -0.5*r2[index] : 0;
            rz.find_matrix(0,0,0,0,0)->get_value(row,col) = same_block ? 2.0*r2[index] : 0;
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
                EXPECT_NEAR(std::abs(buffers[k][1][index] + 0.5*(k+1.0)*oracle[i*n+j]),0,2e-13);
                EXPECT_NEAR(std::abs(buffers[k][2][index] - 2.0*(k+1.0)*oracle[i*n+j]),0,2e-13);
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
        EXPECT_NEAR(current[k].y,-0.5*expected[k],2e-13);
        EXPECT_NEAR(current[k].z,2.0*expected[k],2e-13);
    }

    // Scalar LCAO stores S(R) as real. The two equal k coordinates use
    // different H, and a different number of nonzero weights per channel.
    hamilt::HContainer<double> real_overlap(rx);
    const auto* source = overlap.get_wrapper();
    auto* target = real_overlap.get_wrapper();
    for (std::size_t i = 0; i < real_overlap.get_nnr(); ++i)
    {
        target[i] = source[i].real();
    }
    cell.a1 = {1., 0., 0.};
    cell.a2 = {0., 1., 0.};
    cell.a3 = {0., 0., 1.};
    const module_rt::ZoneWave group(pv, 2, bands, bands);
    module_rt::EndpointColumns accepted;
    accepted.layout = &pv;
    accepted.first = group.first();
    accepted.bands = bands;
    accepted.arrival = a;
    accepted.values = group.gather(states);
    const auto original = accepted.values;
    for (int i = 0; i < group.count(); ++i)
    {
        accepted.points.push_back(kv.kvec_d[group.first() + i]);
    }
    const std::vector<const hamilt::HContainer<C>*> scalar_h{&up};
    const std::vector<int> scalar_spin(2, 0);
    module_rt::CollinearReadout<double> scalar{pv, states, kv.kvec_d, weights, scalar_spin,
                                              scalar_h, real_overlap, positions, cell, a, &accepted};
    std::vector<module_rt::ZoneVector> local;
    std::vector<module_rt::ZoneVector> host;
    const auto hit = module_rt::collinear_readout(scalar, local);
    EXPECT_NE(hit.find("wave_gather=0"), std::string::npos);
    EXPECT_EQ(original, accepted.values);
    // One disagreeing owner must send the whole group through gather.
    if (group.first() == 0) { accepted.arrival.x += 1.; }
    const auto miss = module_rt::collinear_readout(scalar, host);
    EXPECT_NE(miss.find("wave_gather=1"), std::string::npos);
    for (int k = 0; k < 2; ++k)
    {
        EXPECT_NEAR(local[k].x, host[k].x, 2.e-13);
    }
    accepted.arrival = a;
    weights(0, 1) = 0.;
    // A positive column at k=1 sets the redistribution width. Its
    // unoccupied counterpart at k=0 may contain stale coefficients.
    states.fix_k(0);
    const double inactive = std::numeric_limits<double>::quiet_NaN();
    for (int col = 0; col < pv.ncol_bands; ++col)
    {
        if (pv.local2global_col(col) != 1) { continue; }
        for (int row = 0; row < pv.nrow; ++row)
        {
            states.get_pointer()[row + col * pv.nrow] = C(inactive, inactive);
        }
    }
    const module_rt::CollinearReadout<double> endpoint{pv, states, kv.kvec_d, weights, kv.isk,
                                                       spins, real_overlap, positions, cell, a, nullptr};
    std::vector<module_rt::ZoneVector> actual;
    module_rt::collinear_readout(endpoint, actual);
    states.fix_k(0);
    for (int col = 0; col < pv.ncol_bands; ++col)
    {
        if (pv.local2global_col(col) != 1) { continue; }
        for (int row = 0; row < pv.nrow; ++row)
        {
            EXPECT_TRUE(std::isnan(states.get_pointer()[row + col * pv.nrow].real()));
        }
    }
    std::vector<module_rt::ZoneVector> reference(2);
    ModuleIO::contract_current_comm_weights(weights, band_velocity, reference);
    ASSERT_EQ(reference.size(), actual.size());
    for (int k = 0; k < 2; ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(reference[k][d], actual[k][d], 2.e-13);
        }
    }
}

TEST(CurrentCommutator, OutputFilesPreserveSpinOrderUnitsAndSampleIndex)
{
    Parallel_Orbitals pv;
    ASSERT_EQ(pv.init(4,4,1,MPI_COMM_WORLD),0);
    const int writer_rank = pv.get_coord_row() == 0 && pv.get_coord_col() == 0 ? 0 : 1;
    char pattern[] = "/tmp/abacus-current-comm-XXXXXX";
    char* folder = mkdtemp(pattern);
    int failed = folder == nullptr;
    Parallel_Reduce::reduce_all(failed);
    ASSERT_EQ(failed,0);
    const std::string directory = std::string(folder) + "/";
    K_Vectors kv;
    kv.set_nks(4);
    kv.isk = {0,1,0,1};
    const std::vector<ModuleBase::Vector3<double>> values = {{1,2,3},{4,-1,2},{-.5,.5,1},{2,0,-2}};
    const int channels = 2;
    const bool each = true;
    const bool total_only = false;
    const double volume = 5;
    ModuleIO::write_current_comm_values(directory,writer_rank,2,volume,kv,values,channels,each);
    ModuleIO::write_current_comm_values(directory,writer_rank,3,volume,kv,values,channels,total_only);
    const double invalid_volume = 0;
    EXPECT_THROW(ModuleIO::write_current_comm_values(directory,writer_rank,4,invalid_volume,
        kv,values,channels,each),std::invalid_argument);
    const std::string unavailable = directory + "missing/";
    EXPECT_THROW(ModuleIO::write_current_comm_values(unavailable,writer_rank,4,volume,
        kv,values,channels,total_only),std::runtime_error);
    const std::string total_name = directory + "current_tot_comm.txt";
    std::ifstream total(total_name);
    EXPECT_EQ(total.good(),writer_rank == 0);
    if (writer_rank == 0)
    {
        for (int frame = 0; frame < 2; ++frame)
        {
            int sample = -1;
            double x = 0;
            double y = 0;
            double z = 0;
            total >> sample >> x >> y >> z;
            EXPECT_EQ(sample,frame+3);
            EXPECT_DOUBLE_EQ(x,1.3);
            EXPECT_DOUBLE_EQ(y,.3);
            EXPECT_DOUBLE_EQ(z,.8);
        }
        int extra = 0;
        EXPECT_FALSE(static_cast<bool>(total >> extra));
    }
    total.close();
    const char* names[] = {"current_s1k1_comm.txt","current_s2k1_comm.txt",
                           "current_s1k2_comm.txt","current_s2k2_comm.txt"};
    for (int k = 0; k < 4; ++k)
    {
        const std::string filename = directory + names[k];
        std::ifstream file(filename);
        EXPECT_EQ(file.good(),writer_rank == 0);
        if (writer_rank == 0)
        {
            int sample = -1;
            double x = 0;
            double y = 0;
            double z = 0;
            file >> sample >> x >> y >> z;
            EXPECT_EQ(sample,3);
            EXPECT_DOUBLE_EQ(x,values[k].x/volume);
            EXPECT_DOUBLE_EQ(y,values[k].y/volume);
            EXPECT_DOUBLE_EQ(z,values[k].z/volume);
            int extra = 0;
            EXPECT_FALSE(static_cast<bool>(file >> extra));
        }
        file.close();
        if (writer_rank == 0) { EXPECT_EQ(std::remove(filename.c_str()),0); }
    }
    if (writer_rank == 0) { EXPECT_EQ(std::remove(total_name.c_str()),0); }
    EXPECT_EQ(rmdir(folder),0);
}

#ifdef _OPENMP
TEST(CurrentCommutator, ThreadedAppendAndSingleFileFailure)
{
    Parallel_Orbitals pv;
    ASSERT_EQ(pv.init(4,4,1,MPI_COMM_WORLD),0);
    const bool root = pv.get_coord_row() == 0 && pv.get_coord_col() == 0;
    const int rank = root ? 0 : 1;
    char pattern[] = "/tmp/abacus-comm-threads-XXXXXX";
    const char* folder = mkdtemp(pattern);
    int failed = !folder;
    Parallel_Reduce::reduce_all(failed);
    ASSERT_EQ(failed,0);
    const std::string dir = std::string(folder) + "/";
    K_Vectors kv;
    kv.set_nks(4);
    kv.isk = {0,1,0,1};
    const std::vector<ModuleBase::Vector3<double>> values = {{1.e16,2,3},{1,-1,2},{-1.e16,.5,1},{1,0,-2}};
    const std::string files[] = {dir+"current_s1k1_comm.txt", dir+"current_s2k1_comm.txt",
                                 dir+"current_s1k2_comm.txt", dir+"current_s2k2_comm.txt",
                                 dir+"current_tot_comm.txt"};
    const auto read = [](const std::string& name) -> std::string {
        std::ifstream file(name, std::ios::binary);
        return std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>());
    };
    const auto write = [&](int step) {
        ModuleIO::write_current_comm_values(dir, rank, step, 2., kv, values, 2, true);
    };
    const char* prior = std::getenv("ABACUS_RT_IO");
    const bool had_mode = prior != nullptr;
    const std::string saved = had_mode ? prior : "";
    const int threads = omp_get_max_threads();
    EXPECT_EQ(setenv("ABACUS_RT_IO", "off", 1), 0);
    EXPECT_NO_THROW(write(2));
    std::string first[5];
    for (int i = 0; i < 5; ++i)
    {
        first[i] = read(files[i]);
        EXPECT_EQ(first[i].empty(), !root);
    }
    EXPECT_EQ(setenv("ABACUS_RT_IO", "threads", 1), 0);
    omp_set_num_threads(4);
    EXPECT_NO_THROW(write(3));
    for (int i = 0; i < 5; ++i)
    {
        auto next = first[i];
        if (!next.empty()) { next[0] = '4'; }
        EXPECT_EQ(read(files[i]), first[i] + next);
    }
    // Keep the total writable. Only one of the four independent appends must fail.
    const auto before = read(files[4]);
    if (root)
    {
        EXPECT_EQ(std::remove(files[2].c_str()), 0);
        EXPECT_EQ(mkdir(files[2].c_str(), 0700), 0);
    }
    EXPECT_THROW(write(4), std::runtime_error);
    EXPECT_EQ(read(files[4]), before);
    omp_set_num_threads(threads);
    if (had_mode) { EXPECT_EQ(setenv("ABACUS_RT_IO", saved.c_str(), 1), 0); }
    else { EXPECT_EQ(unsetenv("ABACUS_RT_IO"), 0); }
    if (root)
    {
        EXPECT_EQ(rmdir(files[2].c_str()), 0);
        for (int i : {0,1,3,4}) { EXPECT_EQ(std::remove(files[i].c_str()), 0); }
    }
    EXPECT_EQ(rmdir(folder), 0);
}
#endif

#ifdef __MPI
TEST(CurrentCommutator, TeamOwnsEachFileAndPropagatesRemoteFailure)
{
    int ranks = 0, rank = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, ranks, rank);
    char pattern[] = "/tmp/abacus-comm-team-XXXXXX";
    // Separate per-rank directories expose the physical writer of each file.
    const char* folder = mkdtemp(pattern);
    int failed = !folder;
    Parallel_Reduce::reduce_all(failed);
    ASSERT_EQ(failed, 0);
    const std::string dir = std::string(folder) + "/";
    const auto filename = [&](int k) { return dir + "current_s1k" + std::to_string(k + 1) + "_comm.txt"; };
    const std::string total = dir + "current_tot_comm.txt";
    K_Vectors kv;
    const int n = 2 * ranks + 1;
    kv.set_nks(n);
    kv.set_nkstot(n);
    kv.isk.assign(n, 0);
    const std::vector<ModuleBase::Vector3<double>> values(n, {1., 2., 3.});
    const auto write = [&](int q) {
        ModuleIO::write_current_comm_values(dir, rank, q, 1., kv, values, 1, true);
    };
    const char* old = std::getenv("ABACUS_RT_IO");
    const bool restore = old != nullptr;
    const std::string saved = old ? old : "";
    EXPECT_EQ(setenv("ABACUS_RT_IO", "team", 1), 0);
    EXPECT_NO_THROW(write(0));
    for (int k = 0; k < n; ++k)
    {
        EXPECT_EQ(std::ifstream(filename(k)).good(), k % ranks == rank);
    }
    const int bad = ranks - 1;
    if (rank == bad)
    {
        EXPECT_EQ(std::remove(filename(bad).c_str()), 0);
        EXPECT_EQ(mkdir(filename(bad).c_str(), 0700), 0);
    }
    EXPECT_THROW(write(1), std::runtime_error);
    if (restore) { EXPECT_EQ(setenv("ABACUS_RT_IO", saved.c_str(), 1), 0); }
    else { EXPECT_EQ(unsetenv("ABACUS_RT_IO"), 0); }
    if (rank == 0)
    {
        std::ifstream stream(total);
        std::string line;
        EXPECT_TRUE(std::getline(stream, line));
        EXPECT_FALSE(std::getline(stream, line));
        EXPECT_EQ(std::remove(total.c_str()), 0);
    }
    if (rank == bad) { EXPECT_EQ(rmdir(filename(bad).c_str()), 0); }
    for (int k = rank; k < n; k += ranks)
    {
        if (k != bad) { EXPECT_EQ(std::remove(filename(k).c_str()), 0); }
    }
    EXPECT_EQ(rmdir(folder), 0);
}

TEST(CurrentCommutator, HybridElectricFieldStrippedFromCommutatorCurrent)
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

    // Use a non-orthogonal lattice and multi-axis translations (Rx, Ry, Rz)
    // to exercise full E_Ry . R_bohr dot products across all three axes.
    UnitCell cell;
    cell.lat0 = 2.5;
    cell.omega = 15.625;
    cell.latvec = ModuleBase::Matrix3(1.0, 0.2, 0.0, -0.15, 1.0, 0.1, 0.05, -0.1, 1.0);
    cell.a1 = {1.0, 0.2, 0.0};
    cell.a2 = {-0.15, 1.0, 0.1};
    cell.a3 = {0.05, -0.1, 1.0};

    const std::vector<ModuleBase::Vector3<int>> images = {
        {0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}
    };
    hamilt::HContainer<C> h0(&pv);
    hamilt::HContainer<double> rx(&pv);
    for (const auto& vec : images)
    {
        hamilt::AtomPair<C> cpair(0, 0, vec, &pv);
        h0.insert_pair(cpair);
        hamilt::AtomPair<double> dpair(0, 0, vec, &pv);
        rx.insert_pair(dpair);
    }
    h0.allocate(nullptr, true);
    rx.allocate(nullptr, true);
    hamilt::HContainer<C> heff(h0);
    hamilt::HContainer<C> h0_soc(h0);
    hamilt::HContainer<C> heff_soc(h0);
    hamilt::HContainer<C> sc(h0);
    hamilt::HContainer<double> sr(rx);
    hamilt::HContainer<double> heff_real(rx);
    hamilt::HContainer<double> ry(rx);
    hamilt::HContainer<double> rz(rx);

    const double h_on[4] = {0.75, 0.18, 0.18, 1.35};
    const double h_hop[4] = {-0.14, 0.05, -0.03, -0.11};
    const double s_on[4] = {1.05, 0.09, 0.09, 1.15};
    const double s_hop[4] = {0.06, 0.015, -0.01, 0.04};
    const double rx_on[4] = {0.22, 0.11, 0.11, -0.17};
    const double rx_hop[4] = {0.08, 0.03, -0.02, -0.04};
    const double ry_on[4] = {-0.15, 0.08, 0.08, 0.24};
    const double ry_hop[4] = {0.03, -0.05, 0.04, 0.02};
    const double rz_on[4] = {0.05, -0.04, -0.04, 0.12};
    const double rz_hop[4] = {-0.02, 0.03, 0.01, -0.03};
    const ModuleBase::Vector3<double> e_ry(0.14, -0.09, 0.06);

    for (const auto& img : images)
    {
        const bool origin = img.x == 0 && img.y == 0 && img.z == 0;
        const bool neg = (img.x + img.y + img.z) < 0;
        const double axis_scale = img.x != 0 ? 1.0 : (img.y != 0 ? 0.7 : 0.5);
        const ModuleBase::Vector3<double> direct(img.x, img.y, img.z);
        const ModuleBase::Vector3<double> cart = direct * cell.latvec * cell.lat0;
        const double e_dot_r = cart * e_ry;
        for (int row = 0; row < pv.get_row_size(); ++row)
        {
            for (int col = 0; col < pv.get_col_size(); ++col)
            {
                const int gi = pv.local2global_row(row);
                const int gj = pv.local2global_col(col);
                if (gi % 2 != gj % 2)
                {
                    // Complex spin-off-diagonal SOC coupling on the onsite block.
                    if (origin)
                    {
                        const C soc_v = gi < gj ? C(0.03, -0.04) : C(0.03, 0.04);
                        h0_soc.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = soc_v;
                        heff_soc.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = soc_v;
                    }
                    continue;
                }
                const int oi = gi / 2;
                const int oj = gj / 2;
                const int idx = neg ? (oj * 2 + oi) : (oi * 2 + oj);
                const double hval = origin ? h_on[idx] : axis_scale * h_hop[idx];
                const double sval = origin ? s_on[idx] : axis_scale * s_hop[idx];
                const double rxv = origin ? rx_on[idx] : (axis_scale * rx_hop[idx] + 0.5 * cart.x * sval);
                const double ryv = origin ? ry_on[idx] : (axis_scale * ry_hop[idx] + 0.5 * cart.y * sval);
                const double rzv = origin ? rz_on[idx] : (axis_scale * rz_hop[idx] + 0.5 * cart.z * sval);
                const double hyb = e_ry.x * rxv + e_ry.y * ryv + e_ry.z * rzv - e_dot_r * sval;
                h0.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = C(hval, 0.0);
                heff.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = C(hval + hyb, 0.0);
                h0_soc.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = C(hval, 0.0);
                heff_soc.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = C(hval + hyb, 0.0);
                heff_real.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = hval + hyb;
                sc.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = C(sval, 0.0);
                sr.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = sval;
                rx.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = rxv;
                ry.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = ryv;
                rz.find_matrix(0, 0, img.x, img.y, img.z)->get_value(row, col) = rzv;
            }
        }
    }

    const ModuleBase::Vector3<hamilt::HContainer<double>*> positions(&rx, &ry, &rz);
    K_Vectors kv;
    kv.set_nks(2);
    kv.kvec_d = {{0.125, -0.0625, 0.1875}, {0.3125, 0.25, -0.125}};
    kv.isk = {0, 0};
    const ModuleBase::Vector3<double> a_ha(0.11, -0.05, 0.07);
    std::map<ModuleBase::Vector3<int>, C> phase;
    for (const auto& img : images)
    {
        const ModuleBase::Vector3<double> direct(img.x, img.y, img.z);
        const ModuleBase::Vector3<double> cart = direct * cell.latvec * cell.lat0;
        phase[img] = std::exp(C(0.0, a_ha * cart));
    }

    const C coeff[n * bands] = {
        C(0.85, 0.12), C(-0.15, 0.30), C(0.25, -0.40), C(0.10, 0.22),
        C(-0.20, 0.35), C(0.75, -0.18), C(-0.12, 0.16), C(0.32, -0.28)
    };
    psi::Psi<C> states(2, pv.ncol_bands, pv.nrow, pv.nrow, true);
    for (int k = 0; k < 2; ++k)
    {
        states.fix_k(k);
        for (int col = 0; col < pv.ncol_bands; ++col)
        {
            const int band = pv.local2global_col(col);
            for (int row = 0; row < pv.nrow; ++row)
            {
                const int gi = pv.local2global_row(row);
                states.get_pointer()[row + col * pv.nrow] = coeff[band * n + gi] * std::polar(1.0, 0.17 * k * gi);
            }
        }
    }
    ModuleBase::matrix weights(2, bands);
    weights(0, 0) = 0.6;
    weights(0, 1) = 0.4;
    weights(1, 0) = 0.5;
    weights(1, 1) = 0.5;

    const auto eval_ref = [&](const hamilt::HContainer<C>& hmat) {
        std::vector<std::array<std::vector<C>, 3>> vbuf(2);
        std::vector<ModuleBase::Vector3<C*>> vptr(2);
        for (int k = 0; k < 2; ++k)
        {
            for (int d = 0; d < 3; ++d)
            {
                vbuf[k][d].resize(pv.get_local_size());
                vptr[k][d] = vbuf[k][d].data();
            }
        }
        const std::vector<const hamilt::HContainer<C>*> spins = {&hmat};
        ModuleIO::cal_velocity_basis_k_with_phase(cell, &pv, kv, positions, sc, spins, true, a_ha, phase, vptr);
        std::vector<std::array<ModuleBase::ComplexMatrix, 3>> band_v(2);
        for (auto& m : band_v)
        {
            for (auto& d : m) { d.create(bands, bands); }
        }
        ModuleIO::cal_velocity_matrix(&states, &pv, kv, vptr, band_v);
        std::vector<ModuleBase::Vector3<double>> cur(2);
        ModuleIO::contract_current_comm_weights(weights, band_v, cur);
        return cur;
    };

    const auto j_h0 = eval_ref(h0);
    const auto j_heff_raw = eval_ref(heff);
    double spurious_diff = 0.0;
    for (int k = 0; k < 2; ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            spurious_diff = std::max(spurious_diff, std::abs(j_heff_raw[k][d] - j_h0[k][d]));
        }
    }
    ASSERT_GT(spurious_diff, 1e-3);

    // 1. Host strip_hybrid_potential_hr restores exact physical H_0 current.
    hamilt::HContainer<C> stripped(heff);
    stripped.add(heff);
    ModuleIO::strip_hybrid_potential_hr(cell, sc, positions, e_ry, stripped);
    const auto j_stripped = eval_ref(stripped);
    for (int k = 0; k < 2; ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(j_stripped[k][d], j_h0[k][d], 2e-13);
        }
    }

    // 2. Collinear readout strips H_hyb (both direct and EndpointBanks reuse)
    // and leaves EndpointBanks::Kind::H storing unstripped H_eff.
    const std::vector<const hamilt::HContainer<C>*> eff_spins = {&heff};
    const module_rt::CollinearReadout<double> col_ep{
        pv, states, kv.kvec_d, weights, kv.isk, eff_spins, sr, positions, cell, a_ha, nullptr, e_ry};
    std::vector<module_rt::ZoneVector> j_col;
    module_rt::collinear_readout(col_ep, j_col);
    for (int k = 0; k < 2; ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(j_col[k][d], j_h0[k][d], 2e-13);
        }
    }
    {
        module_rt::EndpointBanks banks(true);
        module_rt::ZoneLayout<double> h_scalar_map(heff_real, pv, module_rt::ZoneBasis::Scalar);
        std::vector<module_rt::ZoneScalar> cached_h;
        h_scalar_map.gather(heff_real, cached_h);
        const auto expected_cached = cached_h;
        banks.save(module_rt::EndpointBanks::Kind::H, h_scalar_map, cached_h, 1);
        std::vector<module_rt::ZoneVector> j_col_cached;
        module_rt::collinear_readout(col_ep, j_col_cached);
        for (int k = 0; k < 2; ++k)
        {
            for (int d = 0; d < 3; ++d)
            {
                EXPECT_NEAR(j_col_cached[k][d], j_h0[k][d], 2e-13);
            }
        }
        module_rt::CurrentBank check_h;
        EXPECT_TRUE(module_rt::EndpointBanks::take(
            module_rt::EndpointBanks::Kind::H, module_rt::EndpointBanks::Use::Force, heff_real, pv, check_h));
        EXPECT_EQ(check_h.values, expected_cached);
    }

    // 3. Spinor zone_readout with complex SOC H_0 and Handoff::Fast strips H_hyb
    // on both first call (axes_set=false) and second call (axes_set=true) while
    // returning unstripped H_eff to handoff for the next CN propagation step.
    const auto j_h0_soc = eval_ref(h0_soc);
    ac::Result handoff;
    module_rt::zone_sampling::Policy pol;
    pol.handoff = module_rt::zone_sampling::Handoff::Fast;
    pol.read_current = true;
    const module_rt::ZoneWave wave(pv, 2, bands, bands);
    module_rt::ZoneLayout<C> hmap(heff_soc, pv);
    std::vector<C> heff_soc_values;
    hmap.gather(heff_soc, heff_soc_values);
    const auto expected_heff_values = heff_soc_values;
    module_rt::ZoneLayout<C> smap(sc, pv);
    std::vector<C> sc_values;
    smap.gather(sc, sc_values);
    for (int step = 1; step <= 2; ++step)
    {
        handoff.start(step, pol, true);
        handoff.accept();
        handoff.first = wave.first();
        handoff.count = wave.count();
        handoff.bands = bands;
        handoff.c = wave.gather(states);
        handoff.h.values = expected_heff_values;
        handoff.h.pairs = hmap.graph().pairs();
        handoff.s.values = sc_values;
        handoff.s.pairs = smap.graph().pairs();
        if (step == 2) { ASSERT_TRUE(handoff.axes_set); }
        const module_rt::ZoneReadout spinor_ep{
            pv, states, kv.kvec_d, weights, heff_soc, sc, positions, cell, a_ha, &handoff, e_ry};
        std::vector<module_rt::ZoneVector> j_spinor;
        module_rt::zone_readout(spinor_ep, j_spinor, nullptr);
        for (int k = 0; k < 2; ++k)
        {
            for (int d = 0; d < 3; ++d)
            {
                EXPECT_NEAR(j_spinor[k][d], j_h0_soc[k][d], 2e-13);
            }
        }
        EXPECT_EQ(handoff.h.values, expected_heff_values);
    }
}
#endif
