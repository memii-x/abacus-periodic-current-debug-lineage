#include "source_lcao/module_operator_lcao/exx_hcontainer.h"

#include <gtest/gtest.h>
#include <complex>

namespace
{
using Complex = std::complex<double>;
using Cell = std::array<int, 3>;
using Blocks = std::vector<std::map<int, std::map<std::pair<int, Cell>, RI::Tensor<Complex>>>>;

void add_block(Blocks& blocks, int spin, int atom_i, int atom_j, const Cell& cell)
{
    blocks[spin][atom_i][{atom_j, cell}] = RI::Tensor<Complex>({1, 1});
}

template <typename T>
class ExxHContainerTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        pv.set_serial(3, 3);
        const int starts[2] = {0, 1};
        pv.set_atomic_trace(starts, 2, 3);
    }

    void initialize(hamilt::HContainer<T>& hR)
    {
        hamilt::AtomPair<T> first(0, 1, 0, 0, 0, &pv);
        hamilt::AtomPair<T> second(1, 0, 2, 0, 0, &pv);
        hR.insert_pair(first);
        hR.insert_pair(second);
        hR.allocate(nullptr, true);
        auto* first_values = hR.find_matrix(0, 1, 0, 0, 0)->get_pointer();
        auto* second_values = hR.find_matrix(1, 0, 2, 0, 0)->get_pointer();
        first_values[0] = T(3.25);
        first_values[1] = T(-7.5);
        second_values[0] = T(11.0);
        second_values[1] = T(-2.0);
    }

    void check_existing(hamilt::HContainer<T>& hR)
    {
        auto* first = hR.find_matrix(0, 1, 0, 0, 0)->get_pointer();
        auto* second = hR.find_matrix(1, 0, 2, 0, 0)->get_pointer();
        EXPECT_EQ(first[0], T(3.25));
        EXPECT_EQ(first[1], T(-7.5));
        EXPECT_EQ(second[0], T(11.0));
        EXPECT_EQ(second[1], T(-2.0));
    }

    Parallel_Orbitals pv;
};

using ScalarTypes = ::testing::Types<double, Complex>;
TYPED_TEST_SUITE(ExxHContainerTest, ScalarTypes);

TYPED_TEST(ExxHContainerTest, PreservesPriorOperatorsAcrossAllSpins)
{
    hamilt::HContainer<TypeParam> hR(&this->pv);
    this->initialize(hR);
    Blocks blocks(2);
    const Cell first{{3, 0, 0}};
    const Cell second{{-4, 1, 0}};
    add_block(blocks, 0, 0, 1, first);
    add_block(blocks, 1, 0, 1, first); // duplicate topology across spin channels
    add_block(blocks, 1, 1, 0, second);

    EXPECT_TRUE(hamilt::extend_exx_hcontainer(blocks, hR));
    this->check_existing(hR);
    auto* new_first = hR.find_matrix(0, 1, 3, 0, 0);
    auto* new_second = hR.find_matrix(1, 0, -4, 1, 0);
    ASSERT_NE(new_first, nullptr);
    ASSERT_NE(new_second, nullptr);
    for (int i = 0; i < 2; ++i)
    {
        EXPECT_EQ(new_first->get_pointer()[i], TypeParam(0));
        EXPECT_EQ(new_second->get_pointer()[i], TypeParam(0));
    }

    new_first->get_pointer()[0] = TypeParam(19);
    const auto* allocation = hR.get_wrapper();
    EXPECT_FALSE(hamilt::extend_exx_hcontainer(blocks, hR));
    EXPECT_EQ(allocation, hR.get_wrapper());
    EXPECT_EQ(hR.find_matrix(0, 1, 3, 0, 0)->get_pointer()[0], TypeParam(19));
    this->check_existing(hR);
}

TYPED_TEST(ExxHContainerTest, FindsImagesPresentOnlyInLaterSpin)
{
    hamilt::HContainer<TypeParam> hR(&this->pv);
    this->initialize(hR);
    Blocks blocks(2);
    const Cell cell{{-3, 0, 1}};
    add_block(blocks, 1, 0, 1, cell);
    EXPECT_TRUE(hamilt::extend_exx_hcontainer(blocks, hR));
    EXPECT_NE(hR.find_matrix(0, 1, -3, 0, 1), nullptr);
    this->check_existing(hR);
}

TYPED_TEST(ExxHContainerTest, EmptyAndExistingTopologyDoNotReallocate)
{
    hamilt::HContainer<TypeParam> hR(&this->pv);
    this->initialize(hR);
    const auto* allocation = hR.get_wrapper();
    Blocks blocks;
    EXPECT_FALSE(hamilt::extend_exx_hcontainer(blocks, hR));
    blocks.resize(1);
    const Cell cell{{0, 0, 0}};
    add_block(blocks, 0, 0, 1, cell);
    EXPECT_FALSE(hamilt::extend_exx_hcontainer(blocks, hR));
    EXPECT_EQ(allocation, hR.get_wrapper());
    this->check_existing(hR);
}

TEST(ExxHContainer, PreservesComplexValues)
{
    Parallel_Orbitals pv;
    pv.set_serial(1, 1);
    const int starts[1] = {0};
    pv.set_atomic_trace(starts, 1, 1);
    hamilt::HContainer<Complex> hR(&pv);
    hamilt::AtomPair<Complex> pair(0, 0, 0, 0, 0, &pv);
    hR.insert_pair(pair);
    hR.allocate(nullptr, true);
    const Complex initial(2.3, -4.7);
    hR.find_matrix(0, 0, 0, 0, 0)->get_pointer()[0] = initial;
    Blocks blocks(1);
    const Cell cell{{1, 0, 0}};
    add_block(blocks, 0, 0, 0, cell);
    EXPECT_TRUE(hamilt::extend_exx_hcontainer(blocks, hR));
    EXPECT_EQ(hR.find_matrix(0, 0, 0, 0, 0)->get_pointer()[0], initial);
}
} // namespace
