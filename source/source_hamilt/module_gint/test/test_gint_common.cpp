#include "gtest/gtest.h"

#include "../gint_common.h"
#include "../gint_info.h"
#include "../grid_boxes.h"

#include <memory>
#include <vector>

// This isolated target omits the production memory-accounting destructor.
ModuleGint::GintInfo::~GintInfo() = default;
Numerical_Orbital::~Numerical_Orbital() = default;
Numerical_Orbital_Lm::~Numerical_Orbital_Lm() = default;

class GintCommonTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        ucell_.ntype = 1;
        ucell_.nat = 2;
        ucell_.atoms = new Atom[ucell_.ntype];
        ucell_.iat2it = new int[ucell_.nat];
        ucell_.iat2ia = new int[ucell_.nat];

        ucell_.atoms[0].na = 2;
        ucell_.atoms[0].nw = 2;

        ucell_.iat2it[0] = 0;
        ucell_.iat2it[1] = 0;
        ucell_.iat2ia[0] = 0;
        ucell_.iat2ia[1] = 1;
        ucell_.set_iat2iwt(1);

        // 2 atom-pairs, each with a single R = (0, 0, 0)
        ijr_info_ = {
            2,
            0, 0, 1, 0, 0, 0,
            0, 1, 1, 0, 0, 0
        };
        gint_info_ = ModuleGint::GintInfo::make_test_instance_ptr(ucell_, ijr_info_);
    }

    void TearDown() override
    {
        delete gint_info_;
    }

    template<typename T>
    static void fill_values(hamilt::HContainer<T>& hr)
    {
        T* values = hr.get_wrapper();
        ASSERT_NE(values, nullptr);
        for (size_t i = 0; i < hr.get_nnr(); ++i)
        {
            values[i] = static_cast<T>(i + 1) / static_cast<T>(8);
        }
    }

    UnitCell ucell_;
    std::vector<int> ijr_info_;
    ModuleGint::GintInfo* gint_info_ = nullptr;
};

TEST_F(GintCommonTest, GetHrFloatBuildsExpectedShape)
{
    auto hr = gint_info_->get_hr<float>();

    EXPECT_EQ(hr.size_atom_pairs(), 2);
    EXPECT_EQ(hr.get_nnr(), 8);
    EXPECT_FALSE(hr.is_gamma_only());
    ASSERT_NE(hr.find_pair(0, 0), nullptr);
    ASSERT_NE(hr.find_pair(0, 1), nullptr);
}

TEST_F(GintCommonTest, CastHcontainerValuesPreservesLayoutAndValues)
{
    auto src = gint_info_->get_hr<double>();
    auto dst = gint_info_->get_hr<float>();
    fill_values(src);

    ModuleGint::cast_hcontainer_values(src, dst);

    EXPECT_EQ(src.get_ijr_info(), dst.get_ijr_info());
    ASSERT_NE(dst.get_wrapper(), nullptr);
    for (size_t i = 0; i < src.get_nnr(); ++i)
    {
        EXPECT_FLOAT_EQ(dst.get_wrapper()[i], static_cast<float>(src.get_wrapper()[i]));
    }
}

TEST_F(GintCommonTest, MakeCastHcontainerBuildsNewTypedCopy)
{
    auto src = gint_info_->get_hr<double>();
    fill_values(src);

    auto dst = ModuleGint::make_cast_hcontainer<float>(src);

    EXPECT_EQ(src.get_ijr_info(), dst.get_ijr_info());
    EXPECT_EQ(src.get_nnr(), dst.get_nnr());
    for (size_t i = 0; i < src.get_nnr(); ++i)
    {
        EXPECT_FLOAT_EQ(dst.get_wrapper()[i], static_cast<float>(src.get_wrapper()[i]));
    }
}

TEST_F(GintCommonTest, TransferDm2dToGintSupportsDoubleToFloat)
{
    auto dm = gint_info_->get_hr<double>();
    fill_values(dm);

    std::vector<hamilt::HContainer<double>*> dm_vec{&dm};
    std::vector<hamilt::HContainer<float>> dm_gint;
    dm_gint.push_back(gint_info_->get_hr<float>());

    ModuleGint::dm_2d_to_gint(*gint_info_, dm_vec, dm_gint);

    ASSERT_EQ(dm_gint.size(), 1);
    EXPECT_EQ(dm.get_ijr_info(), dm_gint[0].get_ijr_info());
    for (size_t i = 0; i < dm.get_nnr(); ++i)
    {
        EXPECT_FLOAT_EQ(dm_gint[0].get_wrapper()[i], static_cast<float>(dm.get_wrapper()[i]));
    }
}

TEST(GintPauliImages, AccumulatesPaddedChannelAndItsTranspose)
{
    const double gemm_rows[] = {-8, 1, 2, 3, -9, -8, 4, 5, 6, -9};
    const double* channel = gemm_rows + 1;
    hamilt::BaseMatrix<double> forward(2, 3);
    hamilt::BaseMatrix<double> reverse(3, 2);
    forward.allocate(nullptr, true);
    reverse.allocate(nullptr, true);
    forward.add_strided_block_ts(channel, 5, 1);
    reverse.add_strided_block_ts(channel, 1, 5);
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            EXPECT_EQ(forward.get_value(i,j), 1 + 3*i + j);
            EXPECT_EQ(reverse.get_value(j,i), forward.get_value(i,j));
        }
    }
    // Gamma-only storage can accumulate both image orders into one block.
    hamilt::BaseMatrix<double> gamma(2, 2);
    gamma.allocate(nullptr, true);
    gamma.add_strided_block_ts(channel, 5, 1);
    gamma.add_strided_block_ts(channel, 1, 5);
    EXPECT_EQ(gamma.get_value(0,1), 6);
    EXPECT_EQ(gamma.get_value(1,0), 6);
}

TEST_F(GintCommonTest, SpinorPauliBlocksAndConjugateTransposeAtOppositeImage)
{
    using Complex = std::complex<double>;
    ucell_.set_iat2iwt(2);
    // Only the forward atom pair is integrated. Test a nonzero lattice return.
    const std::vector<int> images{2, 0,1,1, 1,0,0, 1,0,1, -1,0,0};
    const ModuleBase::Vector3<int> R(1,0,0);
    for (const bool transverse : {false, true})
    {
        std::unique_ptr<ModuleGint::GintInfo> info(
            ModuleGint::GintInfo::make_test_instance_ptr(ucell_, images, 4, transverse));
        std::vector<hamilt::HContainer<double>> pauli;
        for (int channel = 0; channel < 4; ++channel)
        {
            pauli.push_back(info->get_hr<double>());
            pauli.back().find_matrix(0,1,R)->get_value(0,1) = channel+1;
        }
        auto spin = info->get_hr<Complex>(2);
        const Complex existing(5., 1.);
        spin.find_matrix(0,1,R)->get_value(0,3) = existing;
        ModuleGint::merge_hr_part_to_hR(pauli, &spin, *info);
        const auto* upper = spin.find_matrix(0,1,R);
        const auto* lower = spin.find_matrix(1,0,-R);
        EXPECT_EQ(upper->get_value(0,2), Complex(5.,0.));
        EXPECT_EQ(upper->get_value(1,3), Complex(-3.,0.));
        if (transverse)
        {
            EXPECT_EQ(upper->get_value(0,3), Complex(2.,-3.));
            EXPECT_EQ(upper->get_value(1,2), Complex(2.,3.));
            for (int row = 0; row < 4; ++row)
            {
                for (int col = 0; col < 4; ++col)
                {
                    EXPECT_EQ(lower->get_value(col,row), std::conj(upper->get_value(row,col)));
                }
            }
        }
        else { EXPECT_EQ(upper->get_value(0,3), existing); }

        auto density = info->get_hr<double>(2);
        fill_values(density);
        std::vector<hamilt::HContainer<double>*> input{&density};
        std::vector<hamilt::HContainer<float>> split;
        for (int channel = 0; channel < 4; ++channel) { split.push_back(info->get_hr<float>()); }
        ModuleGint::dm_2d_to_gint(*info, input, split);
        for (int channel = 0; channel < 4; ++channel)
        {
            const double expected = density.find_matrix(0,1,R)->get_value(channel/2,2+channel%2);
            EXPECT_FLOAT_EQ(split[channel].find_matrix(0,1,R)->get_value(0,1), expected);
        }
    }
}

TEST(GintBoxBalance, BalancesVacuumSlabAcrossSixteenRanks)
{
    const int nbx = 4;
    const int nby = 4;
    const int nbz = 16;
    std::vector<int> widths(nbx * nby * nbz, 0);
    for (int x = 0; x < nbx; ++x)
    {
        for (int y = 0; y < nby; ++y)
        {
            for (int z = 5; z <= 8; ++z)
            {
                const int index = (x * nby + y) * nbz + z;
                widths[index] = 26;
            }
        }
    }
    const ModuleGint::GridCuts cuts(nbx, nby, nbz, widths);
    std::vector<ModuleGint::GridBox> fft_boxes;
    std::vector<ModuleGint::GridBox> grid_boxes;
    ASSERT_TRUE(cuts.plan(16, fft_boxes, grid_boxes));
    EXPECT_TRUE(cuts.worth_exchange(fft_boxes, grid_boxes));
    for (int rank = 0; rank < 16; ++rank)
    {
        EXPECT_GT(grid_boxes[rank].volume(), 0);
    }
}
