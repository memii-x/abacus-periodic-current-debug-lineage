#include "source_lcao/module_rt/store_hs_matrix.h"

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
