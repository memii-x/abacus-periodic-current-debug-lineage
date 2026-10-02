#include "source_lcao/module_rt/store_hs_matrix.h"
#include "source_lcao/module_rt/gather_mat.h"
#include "tddft_test.h"

#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

TEST(StoreHSMatrix, CopiesLocalLayoutWithoutBorrowingStorage)
{
    using Complex = std::complex<double>;
    std::vector<Complex> source = {{1.0, 0.2}, {2.0, -0.3}, {3.0, 0.1}, {4.0, 0.0}};
    std::vector<Complex> target(4);
    const ModuleBase::MatrixBlock<Complex> block = {source.data(), 2, 2, nullptr};
    module_rt::store_hs_matrix(block, false, target.size(), target.data());
    EXPECT_EQ(target, source);
    source[0] = Complex(0.0, 0.0);
    EXPECT_EQ(target[0], Complex(1.0, 0.2));
    EXPECT_THROW(module_rt::store_hs_matrix(block, false, 3, target.data()), std::invalid_argument);
    EXPECT_EQ(target[0], Complex(1.0, 0.2));
    EXPECT_THROW(module_rt::store_hs_matrix(block, false, 4, nullptr), std::invalid_argument);
#ifdef __MPI
    EXPECT_THROW(module_rt::store_hs_matrix(block, true, 4, target.data()), std::invalid_argument);
#endif
}

#ifdef __MPI
TEST(StoreHSMatrix, RealBlacsGatherAndArrayOwnership)
{
    using Complex = std::complex<double>;
    std::vector<Complex> source = {{1.0, 0.2}, {2.0, -0.3}, {3.0, 0.1},
                                   {4.0, 0.0}, {5.0, 0.4}, {6.0, -0.2}};
    int descriptor[] = {1, ictxt, 2, 3, 2, 3, 0, 0, 2};
    const ModuleBase::MatrixBlock<Complex> block = {source.data(), 2, 3, descriptor};
    std::vector<Complex> target(6);
    module_rt::store_hs_matrix(block, true, target.size(), target.data());
    EXPECT_EQ(target, source);
    module_rt::Matrix_g<Complex> gathered;
    module_rt::gatherMatrix(0, 0, block, gathered);
    EXPECT_NE(std::get_deleter<std::default_delete<Complex[]>>(gathered.p), nullptr);
    EXPECT_NE(std::get_deleter<std::default_delete<int[]>>(gathered.desc), nullptr);
    Parallel_Orbitals orbitals;
    std::copy(descriptor, descriptor + 9, orbitals.desc_wfc);
    module_rt::Matrix_g<Complex> psi_gathered;
    module_rt::gatherPsi(0, 0, source.data(), orbitals, psi_gathered);
    EXPECT_NE(std::get_deleter<std::default_delete<Complex[]>>(psi_gathered.p), nullptr);
    EXPECT_NE(std::get_deleter<std::default_delete<int[]>>(psi_gathered.desc), nullptr);
    for (std::size_t i = 0; i < source.size(); ++i)
    {
        EXPECT_EQ(gathered.p.get()[i], source[i]);
        EXPECT_EQ(psi_gathered.p.get()[i], source[i]);
    }
}
#endif
