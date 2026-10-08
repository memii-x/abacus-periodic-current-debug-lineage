#include "gtest/gtest.h"

#include "../gint_common.h"
#include "../gint_info.h"

#include <vector>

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

TEST_F(GintCommonTest, ZeroShapeCloneDoesNotAliasGenerator)
{
    auto generator = gint_info_->get_hr<double>();
    fill_values(generator);
    const double* generator_values = generator.get_wrapper();
    const std::vector<double> before(generator_values, generator_values + generator.get_nnr());

    // This constructor copies the layout, not the values. A null buffer requests
    // independently owned, zeroed storage for the endpoint potential increment.
    hamilt::HContainer<double> delta(generator, nullptr);
    EXPECT_EQ(delta.get_ijr_info(), generator.get_ijr_info());
    EXPECT_EQ(delta.is_gamma_only(), generator.is_gamma_only());
    EXPECT_EQ(delta.get_paraV(), generator.get_paraV());
    ASSERT_EQ(delta.get_nnr(), generator.get_nnr());
    ASSERT_NE(delta.get_wrapper(), generator.get_wrapper());
    for (size_t i = 0; i < delta.get_nnr(); ++i)
    {
        EXPECT_DOUBLE_EQ(delta.get_wrapper()[i], 0.0);
        delta.get_wrapper()[i] = -static_cast<double>(i + 1);
        EXPECT_DOUBLE_EQ(generator.get_wrapper()[i], before[i]);
    }

    // A value snapshot requires an explicit add; mutating it must also leave
    // the generator and the zero-shape clone independently owned.
    hamilt::HContainer<double> snapshot(generator, nullptr);
    snapshot.add(generator);
    ASSERT_NE(snapshot.get_wrapper(), generator.get_wrapper());
    ASSERT_NE(snapshot.get_wrapper(), delta.get_wrapper());
    for (size_t i = 0; i < snapshot.get_nnr(); ++i)
    {
        EXPECT_DOUBLE_EQ(snapshot.get_wrapper()[i], before[i]);
        snapshot.get_wrapper()[i] = 0.0;
        EXPECT_DOUBLE_EQ(generator.get_wrapper()[i], before[i]);
    }
}

TEST_F(GintCommonTest, TransferDeltaIsAdditiveAndLeavesGeneratorUntouched)
{
    auto generator = gint_info_->get_hr<double>();
    fill_values(generator);
    const double* generator_values = generator.get_wrapper();
    const std::vector<double> before(generator_values, generator_values + generator.get_nnr());
    auto grid_delta = gint_info_->get_hr<double>();
    fill_values(grid_delta);
    hamilt::HContainer<double> delta(generator, nullptr);

    // Exercise the production serial transfer, with a supplied matrix increment.
    // The fixture has no mesh or orbitals and does not integrate a grid potential.
    ModuleGint::hr_gint_to_hR(grid_delta, delta);
    for (size_t i = 0; i < delta.get_nnr(); ++i)
    {
        EXPECT_DOUBLE_EQ(delta.get_wrapper()[i], grid_delta.get_wrapper()[i]);
        EXPECT_DOUBLE_EQ(generator.get_wrapper()[i], before[i]);
    }
    ModuleGint::hr_gint_to_hR(grid_delta, delta);
    for (size_t i = 0; i < delta.get_nnr(); ++i)
    {
        const double increment = static_cast<double>(i + 1) / 8.0;
        EXPECT_DOUBLE_EQ(grid_delta.get_wrapper()[i], increment);
        EXPECT_DOUBLE_EQ(delta.get_wrapper()[i], 2.0 * increment);
        EXPECT_DOUBLE_EQ(generator.get_wrapper()[i], before[i]);
    }
}

TEST_F(GintCommonTest, IndependentSpinDeltaContainers)
{
    auto generator = gint_info_->get_hr<double>();
    fill_values(generator);
    auto grid_up = gint_info_->get_hr<double>();
    auto grid_down = gint_info_->get_hr<double>();
    fill_values(grid_up);
    for (size_t i = 0; i < grid_down.get_nnr(); ++i)
    {
        grid_down.get_wrapper()[i] = -static_cast<double>(i + 1) / 4.0;
    }
    hamilt::HContainer<double> delta_up(generator, nullptr);
    hamilt::HContainer<double> delta_down(generator, nullptr);
    ASSERT_NE(delta_up.get_wrapper(), delta_down.get_wrapper());
    ASSERT_NE(delta_up.get_wrapper(), generator.get_wrapper());
    ASSERT_NE(delta_down.get_wrapper(), generator.get_wrapper());

    // Transfer distinct channel increments without the force-SCC spin average.
    ModuleGint::hr_gint_to_hR(grid_up, delta_up);
    ModuleGint::hr_gint_to_hR(grid_down, delta_down);
    ModuleGint::hr_gint_to_hR(grid_up, delta_up);
    for (size_t i = 0; i < generator.get_nnr(); ++i)
    {
        const double up_increment = static_cast<double>(i + 1) / 8.0;
        const double down_increment = -static_cast<double>(i + 1) / 4.0;
        EXPECT_DOUBLE_EQ(delta_up.get_wrapper()[i], 2.0 * up_increment);
        EXPECT_DOUBLE_EQ(delta_down.get_wrapper()[i], down_increment);
        EXPECT_DOUBLE_EQ(grid_up.get_wrapper()[i], up_increment);
        EXPECT_DOUBLE_EQ(grid_down.get_wrapper()[i], down_increment);
        EXPECT_DOUBLE_EQ(generator.get_wrapper()[i], up_increment);
    }
}
