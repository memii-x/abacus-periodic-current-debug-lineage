#include "source_lcao/module_rt/norm_psi.h"

#include "source_base/global_variable.h" // GlobalV::ofs_running
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "tddft_test.h"

#include <gtest/gtest.h>
#include <source_base/module_external/scalapack_connector.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>

/************************************************
 *  unit test of functions in norm_psi.h
 ***********************************************/

/**
 * - Tested Function
 *   - norm_psi
 *     - normalize the wave function.
 */

#define doublethreshold 1e-8
Parallel_Orbitals::Parallel_Orbitals()
{
}
Parallel_Orbitals::~Parallel_Orbitals()
{
}

TEST(NormPsiTest, testNormPsi)
{
    std::complex<double>* psi_k;
    std::complex<double>* Stmp;
    int nband = 3;
    int nlocal = 4;
    bool print_matrix = false;
    Parallel_Orbitals* pv;
    pv = new Parallel_Orbitals();
    pv->nloc = nlocal * nlocal;
    pv->nloc_wfc = nlocal * nband;
    pv->ncol = nlocal;
    pv->nrow = nlocal;
    pv->ncol_bands = nband;
    pv->dim0 = 1;
    pv->dim1 = 1;
    pv->nb = 1;
    pv->blacs_ctxt = 0;
    pv->set_coord(0, 0);

    int dim[2];
    dim[0] = nprow;
    dim[1] = npcol;

    // Initialize input matrices
    int info;
    int mb = 1, nb = 1, lda = nband, ldc = nlocal;
    int irsrc = 0, icsrc = 0, lld = numroc_(&nlocal, &mb, &myprow, &irsrc, &nprow),
        lld1 = numroc_(&nband, &mb, &myprow, &irsrc, &nprow);
    descinit_(pv->desc, &nlocal, &nlocal, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);
    descinit_(pv->desc_wfc, &nlocal, &nband, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);
    descinit_(pv->desc_Eij, &nband, &nband, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);

    // Initialize data
    Stmp = new std::complex<double>[nlocal * nlocal]();
    psi_k = new std::complex<double>[nlocal * nband]();

    for (int i = 0; i < nlocal; ++i)
    {
        for (int j = 0; j < nlocal; ++j)
        {
            if (i == j)
            {
                Stmp[i * nlocal + j] = std::complex<double>(1.0, 0.0);
            }
        }
    }
    Stmp[1] = 0.5;
    Stmp[4] = 0.5;

    psi_k[0] = 1.0;
    psi_k[1] = 1.0;
    psi_k[2] = 0.0;
    psi_k[3] = 0.0;
    psi_k[4] = 2.0;
    psi_k[5] = 1.0;
    psi_k[6] = 1.0;
    psi_k[7] = 0.0;
    psi_k[8] = 3.0;
    psi_k[9] = 0.0;
    psi_k[10] = 0.0;
    psi_k[11] = 1.0;

    // Call the function
    const std::vector<bool> initial_occupied = {true, true, false};
    const module_rt::PsiMetric metric_before
        = module_rt::measure_psi_metric(pv, nband, nlocal, Stmp, psi_k, initial_occupied);
    const module_rt::LowdinStats lowdin_stats
        = module_rt::norm_psi(pv,
                              nband,
                              nlocal,
                              Stmp,
                              psi_k,
                              GlobalV::ofs_running,
                              print_matrix,
                              false);
    const module_rt::PsiMetric metric_after
        = module_rt::measure_psi_metric(pv, nband, nlocal, Stmp, psi_k, initial_occupied);
    const module_rt::LowdinStats verified_stats
        = module_rt::norm_psi(pv,
                              nband,
                              nlocal,
                              Stmp,
                              psi_k,
                              GlobalV::ofs_running,
                              print_matrix,
                              true);

    // Check the results
    EXPECT_GT(metric_before.max_diag_deviation, 1.0);
    EXPECT_GT(metric_before.max_offdiag, 1.0);
    EXPECT_TRUE(lowdin_stats.valid);
    EXPECT_FALSE(lowdin_stats.full_post_verified);
    EXPECT_TRUE(std::isnan(lowdin_stats.post_max_diag_deviation));
    EXPECT_TRUE(std::isnan(lowdin_stats.post_max_offdiag));
    EXPECT_TRUE(verified_stats.full_post_verified);
    EXPECT_LT(verified_stats.post_max_diag_deviation, doublethreshold);
    EXPECT_LT(verified_stats.post_max_offdiag, doublethreshold);
    EXPECT_NEAR(metric_after.max_diag_deviation, 0.0, doublethreshold);
    EXPECT_NEAR(metric_after.max_offdiag, 0.0, doublethreshold);
    EXPECT_NEAR(metric_after.trace_real_deviation, 0.0, doublethreshold);
    EXPECT_NEAR(metric_after.trace_imag, 0.0, doublethreshold);
    EXPECT_GT(lowdin_stats.max_transform_deviation, 0.0);
    EXPECT_GT(lowdin_stats.lambda_min, 0.0);

    delete[] psi_k;
    delete[] Stmp;
    delete pv;
}

TEST(NormPsiTest, LowdinVerificationFrequency)
{
    EXPECT_FALSE(module_rt::should_verify_lowdin_post(0, 100));
    EXPECT_FALSE(module_rt::should_verify_lowdin_post(1, 0));
    EXPECT_FALSE(module_rt::should_verify_lowdin_post(1, 100));
    EXPECT_TRUE(module_rt::should_verify_lowdin_post(1, 1));
    EXPECT_TRUE(module_rt::should_verify_lowdin_post(100, 100));
    EXPECT_TRUE(module_rt::should_verify_lowdin_post(2500, 100));
    EXPECT_FALSE(module_rt::should_verify_lowdin_post(2501, 100));
}

TEST(NormPsiTest, ActiveBandCountUsesStrictThresholdAndHighestActivePrefix)
{
    const double threshold = 1.0e-3;
    ModuleBase::matrix occupations(4, 5);
    occupations(0, 0) = threshold * 0.5;
    occupations(1, 0) = threshold;
    occupations(2, 0) = threshold * 1.5;
    occupations(3, 0) = 1.0;
    occupations(3, 2) = -threshold * 1.5;

    EXPECT_EQ(module_rt::active_band_count(occupations, 0, 5, threshold), 0);
    // Equality is inactive because selection uses abs(occupation) > threshold.
    EXPECT_EQ(module_rt::active_band_count(occupations, 1, 5, threshold), 0);
    EXPECT_EQ(module_rt::active_band_count(occupations, 2, 5, threshold), 1);
    // The inactive hole at band 1 is retained because band 2 is active.
    EXPECT_EQ(module_rt::active_band_count(occupations, 3, 5, threshold), 3);
}

TEST(NormPsiTest, ActiveSubspaceLeavesEmptyColumnUnchanged)
{
    const int total_bands = 3;
    const int active_bands = 2;
    const int nlocal = 4;
    Parallel_Orbitals pv;
    pv.nloc = nlocal * nlocal;
    pv.nloc_wfc = nlocal * total_bands;
    pv.ncol = nlocal;
    pv.nrow = nlocal;
    pv.ncol_bands = total_bands;
    pv.dim0 = 1;
    pv.dim1 = 1;
    pv.nb = 1;
    pv.blacs_ctxt = 0;
    pv.set_coord(0, 0);

    int info = 0;
    const int block_size = 1;
    const int source = 0;
    const int lld = nlocal;
    descinit_(pv.desc,
              &nlocal,
              &nlocal,
              &block_size,
              &block_size,
              &source,
              &source,
              &ictxt,
              &lld,
              &info);
    descinit_(pv.desc_wfc,
              &nlocal,
              &total_bands,
              &block_size,
              &block_size,
              &source,
              &source,
              &ictxt,
              &lld,
              &info);
    descinit_(pv.desc_Eij,
              &total_bands,
              &total_bands,
              &block_size,
              &block_size,
              &source,
              &source,
              &ictxt,
              &lld,
              &info);

    std::vector<std::complex<double>> overlap(nlocal * nlocal, {0.0, 0.0});
    for (int i = 0; i < nlocal; ++i)
    {
        overlap[i * nlocal + i] = 1.0;
    }
    overlap[1] = 0.2;
    overlap[4] = 0.2;

    std::vector<std::complex<double>> psi(nlocal * total_bands, {0.0, 0.0});
    psi[0] = 1.0;
    psi[1] = 0.5;
    psi[4] = 0.4;
    psi[5] = 1.0;
    psi[8] = {0.3, 0.1};
    psi[9] = {-0.2, 0.4};
    psi[10] = {0.8, -0.3};
    psi[11] = {0.1, 0.7};
    const std::vector<std::complex<double>> empty_before(psi.begin() + 8,
                                                         psi.begin() + 12);

    const module_rt::LowdinStats stats
        = module_rt::norm_psi(&pv,
                              active_bands,
                              nlocal,
                              overlap.data(),
                              psi.data(),
                              GlobalV::ofs_running,
                              false,
                              true);
    const std::vector<bool> active_mask(active_bands, true);
    const module_rt::PsiMetric active_metric
        = module_rt::measure_psi_metric(&pv,
                                        active_bands,
                                        nlocal,
                                        overlap.data(),
                                        psi.data(),
                                        active_mask);

    EXPECT_TRUE(stats.valid);
    EXPECT_LT(active_metric.max_diag_deviation, doublethreshold);
    EXPECT_LT(active_metric.max_offdiag, doublethreshold);
    for (int i = 0; i < nlocal; ++i)
    {
        EXPECT_EQ(psi[8 + i], empty_before[i]);
    }
}

TEST(NormPsiTest, DistributedActiveSubspaceUsesWorldGrid)
{
    const int total_bands = 4;
    const int active_bands = 2;
    const int nlocal = 5;
    Parallel_Orbitals pv;
    ASSERT_EQ(pv.set(nlocal, nlocal, 1, ictxt), 0);
    const int source = 0;
    const int process_col = pv.get_coord_col();
    pv.ncol_bands = numroc_(&total_bands,
                            &pv.nb,
                            &process_col,
                            &source,
                            &pv.dim1);
    pv.nloc_wfc = pv.nrow * pv.ncol_bands;
    const int leading_dimension = std::max(1, pv.nrow);
    int info = 0;
    descinit_(pv.desc_wfc,
              &nlocal,
              &total_bands,
              &pv.nb,
              &pv.nb,
              &source,
              &source,
              &ictxt,
              &leading_dimension,
              &info);
    ASSERT_EQ(info, 0);
    descinit_(pv.desc_Eij,
              &total_bands,
              &total_bands,
              &pv.nb,
              &pv.nb,
              &source,
              &source,
              &ictxt,
              &leading_dimension,
              &info);
    ASSERT_EQ(info, 0);

    std::vector<std::complex<double>> overlap(pv.nloc, {0.0, 0.0});
    for (int local_col = 0; local_col < pv.ncol; ++local_col)
    {
        const int global_col = pv.local2global_col(local_col);
        for (int local_row = 0; local_row < pv.nrow; ++local_row)
        {
            const int global_row = pv.local2global_row(local_row);
            std::complex<double> value = global_row == global_col ? 1.0 : 0.0;
            if ((global_row == 0 && global_col == 1)
                || (global_row == 1 && global_col == 0))
            {
                value = 0.1;
            }
            overlap[local_col * pv.nrow + local_row] = value;
        }
    }

    std::vector<std::complex<double>> psi(pv.nloc_wfc, {0.0, 0.0});
    std::vector<std::pair<int, std::complex<double>>> inactive_before;
    for (int local_col = 0; local_col < pv.ncol_bands; ++local_col)
    {
        const int global_band
            = (local_col / pv.nb * pv.dim1 + pv.get_coord_col()) * pv.nb
              + local_col % pv.nb;
        if (global_band >= total_bands)
        {
            continue;
        }
        for (int local_row = 0; local_row < pv.nrow; ++local_row)
        {
            const int global_row = pv.local2global_row(local_row);
            std::complex<double> value(0.0, 0.0);
            if (global_band == 0)
            {
                value = global_row == 0 ? 1.0
                        : global_row == 1 ? 0.3
                                          : 0.0;
            }
            else if (global_band == 1)
            {
                value = global_row == 0 ? 0.2
                        : global_row == 1 ? 1.0
                        : global_row == 2 ? 0.1
                                          : 0.0;
            }
            else
            {
                value = {0.1 * (global_row + 1),
                         -0.05 * (global_band + 1)};
            }
            const int local_index = local_col * pv.nrow + local_row;
            psi[local_index] = value;
            if (global_band >= active_bands)
            {
                inactive_before.emplace_back(local_index, value);
            }
        }
    }

    const module_rt::LowdinStats stats
        = module_rt::norm_psi(&pv,
                              active_bands,
                              nlocal,
                              overlap.data(),
                              psi.data(),
                              GlobalV::ofs_running,
                              false,
                              true);
    const std::vector<bool> active_mask(active_bands, true);
    const module_rt::PsiMetric active_metric
        = module_rt::measure_psi_metric(&pv,
                                        active_bands,
                                        nlocal,
                                        overlap.data(),
                                        psi.data(),
                                        active_mask);

    EXPECT_TRUE(stats.valid);
    EXPECT_LT(active_metric.max_diag_deviation, 1.0e-10);
    EXPECT_LT(active_metric.max_offdiag, 1.0e-10);
    for (const auto& item : inactive_before)
    {
        EXPECT_EQ(psi[item.first], item.second);
    }
}

TEST(NormPsiTest, LowdinIdentity)
{
    std::vector<std::complex<double>> metric(9, {0.0, 0.0});
    metric[0] = metric[4] = metric[8] = 1.0;
    const module_rt::LowdinStats stats
        = module_rt::build_lowdin_transform(metric, 3);

    EXPECT_TRUE(stats.valid);
    EXPECT_NEAR(stats.lambda_min, 1.0, doublethreshold);
    EXPECT_NEAR(stats.lambda_max, 1.0, doublethreshold);
    EXPECT_NEAR(stats.max_transform_deviation, 0.0, doublethreshold);
    for (int j = 0; j < 3; ++j)
    {
        for (int i = 0; i < 3; ++i)
        {
            EXPECT_NEAR(std::abs(metric[j * 3 + i] - (i == j ? 1.0 : 0.0)),
                        0.0,
                        doublethreshold);
        }
    }
}

TEST(NormPsiTest, LowdinDiagonal)
{
    std::vector<std::complex<double>> metric(4, {0.0, 0.0});
    metric[0] = 4.0;
    metric[3] = 9.0;
    const module_rt::LowdinStats stats
        = module_rt::build_lowdin_transform(metric, 2);

    EXPECT_NEAR(stats.lambda_min, 4.0, doublethreshold);
    EXPECT_NEAR(stats.lambda_max, 9.0, doublethreshold);
    EXPECT_NEAR(metric[0].real(), 0.5, doublethreshold);
    EXPECT_NEAR(metric[3].real(), 1.0 / 3.0, doublethreshold);
    EXPECT_NEAR(std::abs(metric[1]), 0.0, doublethreshold);
    EXPECT_NEAR(std::abs(metric[2]), 0.0, doublethreshold);
}

TEST(NormPsiTest, LowdinRejectsNonPositiveMetric)
{
    std::vector<std::complex<double>> metric(4, {0.0, 0.0});
    metric[0] = 1.0;
    metric[3] = -1.0;
    EXPECT_THROW(module_rt::build_lowdin_transform(metric, 2), std::runtime_error);
}

TEST(NormPsiTest, DistributedLowdinMatchesSerial)
{
    const int nband = 3;
    Parallel_Orbitals pv;
    pv.dim0 = 1;
    pv.dim1 = 1;
    pv.set_coord(0, 0);
    pv.nb = 1;
    pv.blacs_ctxt = ictxt;

    int info = 0;
    const int block_size = 1;
    const int source = 0;
    const int leading_dimension = nband;
    descinit_(pv.desc_Eij,
              &nband,
              &nband,
              &block_size,
              &block_size,
              &source,
              &source,
              &ictxt,
              &leading_dimension,
              &info);
    ASSERT_EQ(info, 0);

    std::vector<std::complex<double>> serial_metric(9, {0.0, 0.0});
    serial_metric[0] = 2.0;
    serial_metric[4] = 3.0;
    serial_metric[8] = 4.0;
    serial_metric[3] = std::complex<double>(0.2, 0.1);
    serial_metric[1] = std::conj(serial_metric[3]);
    serial_metric[7] = std::complex<double>(0.3, -0.2);
    serial_metric[5] = std::conj(serial_metric[7]);

    std::vector<std::complex<double>> distributed_metric(serial_metric);
    const module_rt::LowdinStats serial_stats
        = module_rt::build_lowdin_transform(serial_metric, nband);
    const module_rt::LowdinStats distributed_stats
        = module_rt::build_distributed_lowdin_transform(&pv,
                                                        distributed_metric,
                                                        nband,
                                                        1.0e-12);

    EXPECT_NEAR(distributed_stats.lambda_min, serial_stats.lambda_min, 1.0e-10);
    EXPECT_NEAR(distributed_stats.lambda_max, serial_stats.lambda_max, 1.0e-10);
    for (std::size_t index = 0; index < serial_metric.size(); ++index)
    {
        EXPECT_NEAR(std::abs(distributed_metric[index] - serial_metric[index]),
                    0.0,
                    1.0e-10);
    }
}

TEST(NormPsiTest, DistributedLowdinRepeatedCalls)
{
    const int nband = 3;
    Parallel_Orbitals pv;
    pv.dim0 = 1;
    pv.dim1 = 1;
    pv.set_coord(0, 0);
    pv.nb = 1;
    pv.blacs_ctxt = ictxt;

    int info = 0;
    const int block_size = 1;
    const int source = 0;
    const int leading_dimension = nband;
    descinit_(pv.desc_Eij,
              &nband,
              &nband,
              &block_size,
              &block_size,
              &source,
              &source,
              &ictxt,
              &leading_dimension,
              &info);
    ASSERT_EQ(info, 0);

    for (int iteration = 0; iteration < 256; ++iteration)
    {
        std::vector<std::complex<double>> metric(9, {0.0, 0.0});
        metric[0] = 2.0;
        metric[4] = 3.0;
        metric[8] = 4.0;
        metric[3] = std::complex<double>(0.2, 0.1);
        metric[1] = std::conj(metric[3]);
        metric[7] = std::complex<double>(0.3, -0.2);
        metric[5] = std::conj(metric[7]);
        const module_rt::LowdinStats stats
            = module_rt::build_distributed_lowdin_transform(&pv,
                                                            metric,
                                                            nband,
                                                            1.0e-12);
        ASSERT_TRUE(stats.valid);
        ASSERT_GT(stats.lambda_min, 0.0);
    }
}

TEST(NormPsiTest, DistributedLowdinHandlesImbalancedWorkspaceLayout)
{
    // N=35 and NB=32 reproduce the highly imbalanced active-band layout in
    // which some process rows/columns own only a tail block or no matrix data.
    const int nband = 35;
    const int block_size = 32;
    Parallel_Orbitals pv;
    pv.init(nband, nband, block_size, MPI_COMM_WORLD);

    int communicator_size = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &communicator_size);
    EXPECT_EQ(pv.dim0 * pv.dim1, communicator_size);
    if (communicator_size == 32)
    {
        EXPECT_EQ(pv.dim0, 4);
        EXPECT_EQ(pv.dim1, 8);
    }

    const int leading_dimension = std::max(1, pv.nrow);
    const std::size_t storage_size
        = static_cast<std::size_t>(leading_dimension)
          * static_cast<std::size_t>(std::max(1, pv.ncol));
    std::vector<std::complex<double>> metric(storage_size, {0.0, 0.0});
    for (int local_col = 0; local_col < pv.ncol; ++local_col)
    {
        const int global_col = pv.local2global_col(local_col);
        for (int local_row = 0; local_row < pv.nrow; ++local_row)
        {
            const int global_row = pv.local2global_row(local_row);
            std::complex<double> value(0.0, 0.0);
            if (global_row == global_col)
            {
                value = {2.0 + 0.01 * global_row, 0.0};
            }
            else if (global_row + 1 == global_col)
            {
                value = {0.02, 0.01};
            }
            else if (global_col + 1 == global_row)
            {
                value = {0.02, -0.01};
            }
            metric[local_col * leading_dimension + local_row] = value;
        }
    }

    const module_rt::LowdinStats stats
        = module_rt::build_distributed_lowdin_transform(&pv,
                                                        metric,
                                                        nband,
                                                        1.0e-12,
                                                        pv.desc);
    EXPECT_TRUE(stats.valid);
    EXPECT_GT(stats.lambda_min, 1.0);
    EXPECT_LT(stats.lambda_max, 3.0);
    for (const std::complex<double>& value : metric)
    {
        EXPECT_TRUE(std::isfinite(value.real()));
        EXPECT_TRUE(std::isfinite(value.imag()));
    }

    Cblacs_gridexit(pv.blacs_ctxt);
}

TEST(NormPsiTest, testOccupationBlockMetric)
{
    const int nband = 4;
    const int nlocal = 4;
    Parallel_Orbitals* pv = new Parallel_Orbitals();
    pv->nloc = nlocal * nlocal;
    pv->nloc_wfc = nlocal * nband;
    pv->ncol = nband;
    pv->nrow = nband;
    pv->ncol_bands = nband;
    pv->dim0 = 1;
    pv->dim1 = 1;
    pv->nb = 1;
    pv->blacs_ctxt = 0;
    pv->set_coord(0, 0);

    int info;
    int mb = 1;
    int nb = 1;
    int irsrc = 0;
    int icsrc = 0;
    int lld = numroc_(&nlocal, &mb, &myprow, &irsrc, &nprow);
    descinit_(pv->desc, &nlocal, &nlocal, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);
    descinit_(pv->desc_wfc, &nlocal, &nband, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);
    descinit_(pv->desc_Eij, &nband, &nband, &mb, &nb, &irsrc, &icsrc, &ictxt, &lld, &info);

    std::complex<double> overlap[nlocal * nlocal] = {};
    for (int i = 0; i < nlocal; ++i)
    {
        overlap[i * nlocal + i] = 1.0;
    }

    // Column-major bands:
    // c0=e0, c1=0.2e0+e1, c2=0.3e0+e2, c3=0.4e2+e3.
    // With bands 0/1 initially occupied, the block maxima are
    // OO=0.2, OU=0.3, and UU=0.4.
    std::complex<double> psi_k[nlocal * nband] = {};
    psi_k[0] = 1.0;
    psi_k[4] = 0.2;
    psi_k[5] = 1.0;
    psi_k[8] = 0.3;
    psi_k[10] = 1.0;
    psi_k[14] = 0.4;
    psi_k[15] = 1.0;

    const std::vector<bool> initial_occupied = {true, true, false, false};
    const module_rt::PsiMetric metric
        = module_rt::measure_psi_metric(pv,
                                       nband,
                                       nlocal,
                                       overlap,
                                       psi_k,
                                       initial_occupied);

    EXPECT_NEAR(metric.max_offdiag_initial_occ_oo, 0.2, doublethreshold);
    EXPECT_NEAR(metric.max_offdiag_initial_occ_ou, 0.3, doublethreshold);
    EXPECT_NEAR(metric.max_offdiag_zero_weight_uu, 0.4, doublethreshold);
    EXPECT_NEAR(metric.max_offdiag, 0.4, doublethreshold);
    EXPECT_NEAR(metric.max_offdiag,
                std::max({metric.max_offdiag_initial_occ_oo,
                          metric.max_offdiag_initial_occ_ou,
                          metric.max_offdiag_zero_weight_uu}),
                doublethreshold);

    delete pv;
}
