#include "source_lcao/module_rt/k_owner.h"
#include "source_lcao/module_rt/k_owner_dense.h"
#include "source_lcao/module_rt/propagation_endpoint.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;
using module_rt::KOwnerBatch;
using module_rt::KOwnerMode;
using module_rt::EndpointMatrices;

TEST(KOwner, ExplicitMode)
{
    EXPECT_EQ(module_rt::k_owner_mode(nullptr), KOwnerMode::Off);
    EXPECT_EQ(module_rt::k_owner_mode("off"), KOwnerMode::Off);
    EXPECT_EQ(module_rt::k_owner_mode("check"), KOwnerMode::Check);
    EXPECT_EQ(module_rt::k_owner_mode("whole"), KOwnerMode::Whole);
    EXPECT_EQ(module_rt::k_owner_mode("dense"), KOwnerMode::Dense);
    EXPECT_EQ(module_rt::k_owner_mode("dense_check"), KOwnerMode::DenseCheck);
    EXPECT_EQ(module_rt::k_owner_mode("other"), KOwnerMode::Invalid);
}

#ifndef MKL_ILP64
TEST(KOwner, DenseMidpointEndpointAndSingularSolve)
{
    module_rt::DenseKWorkspace ws(1, 1);
    const double dt = 0.41341373336561366;
    ws.input = {3.0, 5.0, 7.0, 4.0, 1.0, 1.0, 1.0};
    double energy = -10.0;
    ws.propagate(dt, &energy);
    const double angle = -2.0 * std::atan(dt / 6.0);
    const Complex expected = std::polar(0.5, angle);
    EXPECT_NEAR(std::abs(ws.result[0] - expected), 0.0, 1e-13);
    EXPECT_NEAR(energy, 1.75, 1e-13);
    ws.input = {-1.0, -1.0, 7.0, 4.0, 1.0, 1.0, 1.0};
    EXPECT_THROW(ws.propagate(dt, &energy), std::runtime_error);
    EXPECT_NEAR(energy, 1.75, 1e-13);
}
#endif

TEST(KOwner, ReorderedGridEmptyColumnsAndShortTail)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> map(size);
    for (int i = 0; i < size; ++i)
    {
        map[i] = size - 1 - i;
    }
    Cblacs_gridmap(&context, map.data(), 1, 1, size);
    {
        const int n = std::max(5, size);
        const int nk = 8 * size + 1;
        const int bands = 3;
        Parallel_Orbitals ao;
        ao.set(n, n, 1, context);
        Parallel_2D wfc;
        wfc.set(n, bands, 1, context);
        ao.nbands = bands;
        ao.ncol_bands = wfc.ncol;
        ao.nrow_bands = ao.nrow;
        ao.nloc_wfc = wfc.get_local_size();
        ao.nloc_Eij = ao.nloc;
        ao.set_desc_wfc_Eij(n, bands, ao.nrow);
        const auto rows = static_cast<std::size_t>(ao.nrow);
        const auto cols = static_cast<std::size_t>(ao.ncol);
        const int extent = std::max<long>(1, ao.nloc_wfc);
        const Complex sentinel(8, -3);
        std::vector<Complex> c(extent, 0.0);
        std::vector<Complex> out(nk * extent, sentinel);
        std::vector<double> energies(nk * bands, -7.0);
        std::vector<Complex> zero(ao.nloc);
        std::vector<Complex> s(ao.nloc);
        std::vector<Complex> h(ao.nloc);
        for (int j = 0; j < ao.ncol; ++j)
        {
            const int row = ao.local2global_col(j);
            s[j * n + row] = 1;
        }
        for (int j = 0; j < wfc.ncol; ++j)
        {
            const int row = wfc.local2global_col(j);
            c[j * n + row] = 1;
        }
        EndpointMatrices stage{{zero.data(), rows, cols, ao.desc}, {s.data(), rows, cols, ao.desc}};
        EndpointMatrices endpoint{{h.data(), rows, cols, ao.desc}, {s.data(), rows, cols, ao.desc}};
        std::vector<std::vector<int>> selected(nk, {0, 1});
        const std::vector<std::vector<double>> weights(nk, {0.25, 0.25});
        std::ofstream log;
        std::vector<KOwnerMode> modes{KOwnerMode::Whole, KOwnerMode::Check};
#ifndef MKL_ILP64
        modes.push_back(KOwnerMode::Dense);
        modes.push_back(KOwnerMode::DenseCheck);
#endif
        for (const auto mode : modes)
        {
            KOwnerBatch batch(ao, n, bands, nk, selected, weights, mode, 0.01, true, log);
            for (int k = 0; k < nk; ++k)
            {
                for (int j = 0; j < ao.ncol; ++j)
                {
                    const int row = ao.local2global_col(j);
                    h[j * n + row] = 1 + 3 * k + row;
                }
                batch.push(k, stage, endpoint, zero.data(), s.data(), c.data(),
                           out.data() + k * extent, energies.data() + k * bands);
            }
            batch.report(0, 1);
            for (int k = 0; k < nk; ++k)
            {
                EXPECT_NEAR(energies[k * bands], 1 + 3 * k, 1e-12);
                EXPECT_NEAR(energies[k * bands + 1], 2 + 3 * k, 1e-12);
                EXPECT_EQ(energies[k * bands + 2], -7);
                for (int j = 0; j < wfc.ncol; ++j)
                {
                    const int col = wfc.local2global_col(j);
                    for (int i = 0; i < n; ++i)
                    {
                        const Complex expected = col == 2 ? sentinel : c[j * n + i];
                        EXPECT_NEAR(std::abs(out[k * extent + j * n + i] - expected), 0.0, 1e-12);
                    }
                }
            }
        }
#ifndef MKL_ILP64
        // A singular last k must not publish results from the first batch.
        std::vector<Complex> trial(nk * extent, sentinel);
        std::vector<double> rejected(nk * bands, -9.0);
        KOwnerBatch fail(ao, n, bands, nk, selected, weights, KOwnerMode::Dense, 0.01, true, log);
        for (int k = 0; k + 1 < nk; ++k)
        {
            fail.push(k, stage, endpoint, zero.data(), s.data(), c.data(),
                      trial.data() + k * extent, rejected.data() + k * bands);
        }
        EndpointMatrices singular = stage;
        singular.s.p = zero.data();
        const int last = nk - 1;
        EXPECT_THROW(fail.push(last, singular, endpoint, zero.data(), zero.data(), c.data(),
                               trial.data() + last * extent, rejected.data() + last * bands),
                     std::runtime_error);
        for (const auto& value : trial)
        {
            EXPECT_EQ(value, sentinel);
        }
        for (double value : rejected)
        {
            EXPECT_EQ(value, -9.0);
        }
#endif
        // Corrupt exactly one rank's reference. The check must fail on all
        // ranks and leave that reference untouched.
        if (rank == 0)
        {
            energies[0] += 1;
        }
        const std::vector<double> saved = energies;
        KOwnerBatch check(ao, n, bands, nk, selected, weights, KOwnerMode::Check, 0.01, true, log);
        for (int k = 0; k < nk; ++k)
        {
            for (int j = 0; j < ao.ncol; ++j)
            {
                const int row = ao.local2global_col(j);
                h[j * n + row] = 1 + 3 * k + row;
            }
            check.push(k, stage, endpoint, zero.data(), s.data(), c.data(),
                       out.data() + k * extent, energies.data() + k * bands);
        }
        EXPECT_THROW(check.report(0, 1), std::runtime_error);
        EXPECT_EQ(energies, saved);
        if (rank == 0)
        {
            selected.back()[1] = 2;
        }
        EXPECT_THROW(KOwnerBatch(ao, n, bands, nk, selected, weights, KOwnerMode::Whole, 0.01, true, log),
                     std::runtime_error);
    }
    Cblacs_gridexit(context);
}
} // namespace
