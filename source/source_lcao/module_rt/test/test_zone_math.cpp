#include "source_lcao/module_rt/zone_math.h"
#include "source_lcao/module_rt/zone_wave.h"
#include "source_base/parallel_global.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace
{
using module_rt::ZoneMap;
using module_rt::ZoneScalar;
using module_rt::ZoneBlocks;

TEST(ZoneMap, RankOrderAndEmptySource)
{
    // Row 1 first, one empty rank, then row 0, at a negative translation.
    const std::vector<int> records = {
        2,1, 0,0,1,2,1, 1,0,1, -1,0,0,
        0,0,
        2,1, 0,0,1,2,1, 0,0,1, -1,0,0};
    const ZoneMap map(2, records, 0);
    ZoneBlocks full;
    map.unpack({3,4,1,2}, full);
    const ZoneBlocks expected{1,2,3,4};
    EXPECT_EQ(full, expected);
    std::vector<double> local;
    map.extract({7,8,9,10}, local);
    EXPECT_EQ(local, (std::vector<double>{9,10}));
    ZoneMap(2, records, 1).extract({7,8,9,10}, local);
    EXPECT_TRUE(local.empty());
    EXPECT_THROW(map.unpack({3,4,1}, full), std::invalid_argument);
}

TEST(ZoneMap, DuplicateSlotAndMissingImage)
{
    const std::vector<int> duplicate = {4,1, 0,0,2,2,1, 0,1,0,0, 0,0,0};
    EXPECT_THROW(ZoneMap(2, duplicate, 0), std::invalid_argument);
    const std::vector<int> missing = {2,1, 0,0,1,2,1, 0,0,1, 0,0,0};
    EXPECT_THROW(ZoneMap(2, missing, 0), std::invalid_argument);
}

#ifndef MKL_ILP64
TEST(ZoneMath, DifferentLeftMetricPauliSignAndTileTail)
{
    const std::vector<int> one = {4,1, 0,0,2,2,1, 0,1,0,1, 0,0,0};
    const std::vector<int> two = {8,1, 0,0,2,2,2, 0,1,0,1, 0,0,0, 1,0,0};
    const ZoneMap history(2, one, 0);
    const ZoneMap live(2, two, 0);
    const ZoneBlocks s{1,0,0,1};
    const ZoneBlocks old_s{2,0,0,2};
    const ZoneBlocks old_h{4,0,0,4};
    const ZoneBlocks h(8);
    const module_rt::ZoneOperators op{h, s, old_h, old_s};
    const module_rt::ZoneGeometry graphs{live, history, history, history, live};
    const module_rt::ZoneVector zero(0,0,0);
    const double pi = std::acos(-1.0);
    const module_rt::ZonePhases fields{{1,0,0},{0,1,0},{0,0,1},1,zero,{pi,0,0}};
    const int nk = 17;
    module_rt::ZoneDimensions size{2,1,0,0.2,{},{}};
    ZoneBlocks previous;
    for (int k = 0; k < nk; ++k)
    {
        size.points.push_back(zero);
        size.weights.push_back(1.0 / nk);
        previous.emplace_back(0.5);
        previous.emplace_back(0.0,0.5);
    }
    module_rt::ZoneMath math(size, graphs, fields);
    module_rt::ZoneTrial out;
    math.propose(op, previous, out);
    const ZoneScalar phase = ZoneScalar(1.5, -0.1) / ZoneScalar(1.5, 0.1);
    const double r = std::sqrt(0.5);
    ASSERT_EQ(out.coefficients.size(), 2 * nk);
    for (int k = 0; k < nk; ++k)
    {
        EXPECT_NEAR(std::abs(out.coefficients[2*k] - r * phase), 0.0, 1e-13);
        EXPECT_NEAR(std::abs(out.coefficients[2*k+1] - ZoneScalar(0,r) * phase), 0.0, 1e-13);
        EXPECT_NEAR(out.energies[k], 0.0, 1e-13);
    }
    const double expected[] = {1,0,1,0,-1,0,-1,0};
    ASSERT_EQ(out.pauli.size(), 8u);
    for (int j = 0; j < 8; ++j)
    {
        EXPECT_NEAR(out.pauli[j], expected[j], 1e-13);
    }
    EXPECT_THROW(math.propose(op, {}, out), std::invalid_argument);
}
#endif

#ifdef __MPI
TEST(ZoneWave, OccupiedOnlyReorderedBlacsAndEmptyKOwner)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> order(size);
    for (int i = 0; i < size; ++i)
    {
        order[i] = size - 1 - i;
    }
    Cblacs_gridmap(&context, order.data(), 1, 1, size);
    {
        const int n = std::max(size, 8);
        const int nk = 3;
        Parallel_Orbitals ao;
        ao.set(n, n, 1, context);
        ao.nbands = n;
        ao.ncol_bands = ao.ncol;
        ao.nrow_bands = ao.nrow;
        ao.nloc_wfc = ao.nloc;
        ao.nloc_Eij = ao.nloc;
        ao.set_desc_wfc_Eij(n, n, ao.nrow);
        const std::vector<int> ngk(nk,ao.nrow);
        module_rt::ZoneWave::Wave psi(nk,ao.ncol,ao.nrow,ngk,true);
        for (int k = 0; k < nk; ++k)
        {
            psi.fix_k(k);
            for (int j = 0; j < ao.ncol; ++j)
            {
                for (int i = 0; i < n; ++i)
                {
                    psi.get_pointer()[j*n+i] = ZoneScalar(10*k + i, ao.local2global_col(j));
                }
            }
        }
        const auto bias = psi.get_psi_bias();
        module_rt::ZoneWave exchange(ao, nk, n, 2);
        ZoneBlocks owned = exchange.gather(psi);
        ASSERT_EQ(owned.size(), std::size_t(exchange.count()) * 2 * n);
        for (int k = 0; k < exchange.count(); ++k)
        {
            const int global = exchange.first() + k;
            for (int j = 0; j < 2; ++j)
            {
                for (int i = 0; i < n; ++i)
                {
                    const ZoneScalar ref(10 * global + i, j);
                    EXPECT_EQ(owned[(2*k+j)*n+i], ref);
                }
            }
        }
        EXPECT_NEAR(exchange.return_columns(owned, psi, true), 0.0, 1e-14);
        for (auto& x : owned)
        {
            x += 0.125;
        }
        EXPECT_NEAR(exchange.return_columns(owned, psi, true), 0.125, 1e-14);
        exchange.return_columns(owned, psi, false);
        EXPECT_EQ(psi.get_psi_bias(), bias);
        for (int k = 0; k < nk; ++k)
        {
            psi.fix_k(k);
            for (int j = 0; j < ao.ncol; ++j)
            {
                const int band = ao.local2global_col(j);
                const double increment = band < 2 ? 0.125 : 0.0;
                for (int i = 0; i < n; ++i)
                {
                    const ZoneScalar ref(10*k+i+increment,band);
                    EXPECT_EQ(psi.get_pointer()[j*n+i], ref);
                }
            }
        }
    }
    Cblacs_gridexit(context);
}
#endif
} // namespace

#ifdef __MPI
int main(int argc, char** argv)
{
    int process_count = 0;
    int threads_per_process = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc,argv,process_count,threads_per_process,rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc,argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
#endif
