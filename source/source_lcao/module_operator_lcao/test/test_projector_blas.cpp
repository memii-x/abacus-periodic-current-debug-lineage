#include "../projector_blas.h"
#include "source_base/module_external/blas_connector.h"
#include "gtest/gtest.h"

#include <vector>

namespace
{
bool check_projector_block(int inner, int columns)
{
    // Use exactly representable entries so summation order is immaterial.
    const int rows = 8;
    std::vector<double> ket(rows * inner);
    std::vector<double> packed(inner * columns);
    std::vector<double> result(rows * columns, -1.0);
    for (int i = 0; i < rows * inner; ++i) { ket[i] = (i % 13 - 6) / 32.0; }
    for (int i = 0; i < inner * columns; ++i) { packed[i] = (i % 17 - 8) / 16.0; }
    BlasConnector::gemm_cm('N', 'N', rows, columns, inner, 1.0, ket.data(), rows,
                           packed.data(), inner, 0.0, result.data(), rows);
    for (int j = 0; j < columns; ++j)
    {
        for (int i = 0; i < rows; ++i)
        {
            double expected = 0.0;
            for (int k = 0; k < inner; ++k)
            {
                expected += ket[i + k * rows] * packed[k + j * inner];
            }
            if (result[i + j * rows] != expected) { return false; }
        }
    }
    return true;
}
} // namespace

TEST(ProjectorBlas, RestoresWorkerAndContractsEachImage)
{
    int failures = 0;
#ifdef _OPENMP
#pragma omp parallel num_threads(2) reduction(+:failures)
#endif
    {
#if defined(__MKL) && defined(_OPENMP)
        const int saved = mkl_set_num_threads_local(16);
        const int before = mkl_get_max_threads();
#endif
        {
            hamilt::ProjectorBlasScope outer;
            {
                hamilt::ProjectorBlasScope inner;
                failures += !check_projector_block(702, 34);
            }
#if defined(__MKL) && defined(_OPENMP)
            failures += mkl_get_max_threads() != 1;
#endif
            failures += !check_projector_block(713, 34);
            failures += !check_projector_block(702, 17);
        }
#if defined(__MKL) && defined(_OPENMP)
        failures += mkl_get_max_threads() != before;
        mkl_set_num_threads_local(saved);
#endif
    }
    EXPECT_EQ(failures, 0);
}
