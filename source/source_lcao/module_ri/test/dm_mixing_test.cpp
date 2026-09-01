#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_base/module_mixing/broyden_mixing.h"
#include "source_lcao/module_ri/Mix_DMk_2D.h"
#include "source_lcao/module_ri/hybrid_gauge_phase.h"

/************************************************
 *  unit test of charge_mixing.cpp & Mix_DMk_2D.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - Mix_DMk_2D::mix:
 *      mix the density matrix data according to the set mixing mode.
 *
 */

class DM_Mixing_Test : public ::testing::Test
{
  public:
    DM_Mixing_Test()
    {
        mixing = new Base_Mixing::Broyden_Mixing(ndim, mixing_beta);
        mix_data_vector = std::vector<std::vector<double>>(2);
        mix_complexdata_vector = std::vector<std::vector<std::complex<double>>>(3);
        mix_data_vector[0].resize(nr * nc);
        mix_data_vector[1].resize(nr * nc);
        for (int i = 0; i < nr; ++i)
        {
            for (int j = 0; j < nc; ++j)
            {
                mix_data_vector[0][i * nc + j] = i * nc + j;
                mix_data_vector[1][i * nc + j] = i * nc + j + 0.2;
            }
        }
        mix_complexdata_vector[0].resize(nr * nc);
        mix_complexdata_vector[1].resize(nr * nc);
        mix_complexdata_vector[2].resize(nr * nc);
        for (int i = 0; i < nr; ++i)
        {
            for (int j = 0; j < nc; ++j)
            {
                mix_complexdata_vector[0][i * nc + j] = std::complex<double>{ double(i), double(j) };
                mix_complexdata_vector[1][i * nc + j] = std::complex<double>{ double(i), double(j) + 0.2 };
                mix_complexdata_vector[2][i * nc + j] = std::complex<double>{ double(i) + 0.8, double(j) };
            }
        }
    };
    ~DM_Mixing_Test()
    {
        delete mixing;
    };
    Base_Mixing::Mixing* mixing = nullptr;
    const int nr = 2;
    const int nc = 2;
    const int ndim = 1;
    const double mixing_beta = 0.3;

  protected:
    std::vector<std::vector<double>> mix_data_vector;
    std::vector<std::vector<std::complex<double>>> mix_complexdata_vector;
};

TEST_F(DM_Mixing_Test, Mix_DMk_2D)
{
    //Gamma only
    Mix_DMk_2D<double> mix_dmk_gamma;
    mix_dmk_gamma.set_nks(1);
    mix_dmk_gamma.set_mixing_plain(1.0);
    std::vector<std::vector<std::vector<double>>> dm_gamma(2);
    dm_gamma[0] = std::vector<std::vector<double>>(1);
    dm_gamma[0][0] = mix_data_vector[0];
    dm_gamma[1] = std::vector<std::vector<double>>(1);
    dm_gamma[1][0] = mix_data_vector[1];
    for (int istep = 0; istep < 2; ++istep)
    {
        mix_dmk_gamma.mix(dm_gamma[istep], (istep == 0));
    }
    std::vector<const std::vector<double>*> dm_gamma_out = mix_dmk_gamma.get_DMk_out();
    for (int i = 0; i < nr; ++i)
    {
        for (int j = 0; j < nc; ++j)
        {
            EXPECT_DOUBLE_EQ(dm_gamma_out[0][0][i * nc + j], mix_data_vector[1][i * nc + j]);
        }
    }

    // not Gamma only
    Mix_DMk_2D<std::complex<double>> mix_dmk;
    mix_dmk.set_nks(1);
    mix_dmk.set_mixing_plain(1.0);
    std::vector<std::vector<std::vector<std::complex<double>>>> dm(2);
    dm[0] = std::vector<std::vector<std::complex<double>>>(1);
    dm[0][0] = mix_complexdata_vector[0];
    dm[1] = std::vector<std::vector<std::complex<double>>>(1);
    dm[1][0] = mix_complexdata_vector[1];
    for (int istep = 0; istep < 2; ++istep)
    {
        mix_dmk.mix(dm[istep], (istep == 0));
    }
    std::vector<const std::vector<std::complex<double>>*> dm_out = mix_dmk.get_DMk_out();
    for (int i = 0; i < nr; ++i)
    {
        for (int j = 0; j < nc; ++j)
        {
            EXPECT_DOUBLE_EQ(dm_out[0][0][i * nc + j].real(), mix_complexdata_vector[1][i * nc + j].real());
            EXPECT_DOUBLE_EQ(dm_out[0][0][i * nc + j].imag(), mix_complexdata_vector[1][i * nc + j].imag());
        }
    }

    // Shared Broyden mix
    Mix_DMk_2D<std::complex<double>> mix_dmk_broyden;
    mix_dmk_broyden.set_nks(1);
    mix_dmk_broyden.set_mixing(mixing);
    mixing->coef = { 1.1, -0.1 };
    std::vector<std::vector<std::vector<std::complex<double>>>> dm_broyden(3);
    for (int istep = 0; istep < 3; ++istep)
    {
        dm_broyden[istep] = std::vector<std::vector<std::complex<double>>>(1);
        dm_broyden[istep][0] = mix_complexdata_vector[istep];
        mix_dmk_broyden.mix(dm_broyden[istep], (istep == 0));
    }
    std::vector<const std::vector<std::complex<double>>*> dm_broyden_out = mix_dmk_broyden.get_DMk_out();
    for (int i = 0; i < nr; ++i)
    {
        for (int j = 0; j < nc; ++j)
        {
            std::complex<double> first_step_result
                = (1 - mixing_beta) * mix_complexdata_vector[0][i * nc + j]
                  + mixing_beta * mix_complexdata_vector[1][i * nc + j];
            std::complex<double> second_step_result
                = (1 - mixing_beta) * first_step_result + mixing_beta * mix_complexdata_vector[2][i * nc + j];
            std::complex<double> ref = second_step_result * mixing->coef[1] + first_step_result * mixing->coef[0];
            EXPECT_DOUBLE_EQ(dm_broyden_out[0][0][i * nc + j].real(), ref.real());
            EXPECT_DOUBLE_EQ(dm_broyden_out[0][0][i * nc + j].imag(), ref.imag());
        }
    }
}

TEST(HybridGaugeDensity, FlattenAssignRoundTrip)
{
    using Complex = std::complex<double>;
    RI_2D_Comm::HybridGaugeDensity<Complex> density(2);
    RI::Tensor<Complex> block_a({2, 2});
    RI::Tensor<Complex> block_b({1, 2});
    for (std::size_t i = 0; i < 4; ++i)
    {
        block_a.ptr()[i] = Complex(static_cast<double>(i + 1), -static_cast<double>(i));
    }
    block_b.ptr()[0] = Complex(5.0, 0.5);
    block_b.ptr()[1] = Complex(6.0, 0.6);
    const std::pair<int, std::array<int, 3>> key_a(1, {{0, 0, 0}});
    const std::pair<int, std::array<int, 3>> key_b(0, {{1, 0, 0}});
    density[0][0][key_a] = block_a;
    density[1][1][key_b] = block_b;

    std::vector<std::vector<Complex>> flat = RI_2D_Comm::flatten_hybrid_density(density);
    ASSERT_EQ(flat.size(), 2);
    ASSERT_EQ(flat[0].size(), 4);
    ASSERT_EQ(flat[1].size(), 2);
    flat[0][2] = Complex(9.0, -3.0);
    flat[1][0] = Complex(8.0, 4.0);
    std::vector<const std::vector<Complex>*> flat_ptrs = {&flat[0], &flat[1]};
    RI_2D_Comm::assign_flat_hybrid_density(flat_ptrs, density);

    EXPECT_EQ(density[0][0][key_a].ptr()[2], Complex(9.0, -3.0));
    EXPECT_EQ(density[1][1][key_b].ptr()[0], Complex(8.0, 4.0));
}

TEST(HybridGaugeDensity, EndpointDensitiesMustBeDephasedBeforeMixing)
{
    using Complex = std::complex<double>;
    const ModuleBase::Vector3<double> translation(2.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> left_a(0.1, 0.0, 0.0);
    const ModuleBase::Vector3<double> right_a(0.3, 0.0, 0.0);
    const Complex left_p0(1.0, 0.2);
    const Complex right_p0(3.0, -0.4);
    const Complex left_phase = RI_2D_Comm::hybrid_input_phase(left_a, translation);
    const Complex right_phase = RI_2D_Comm::hybrid_input_phase(right_a, translation);
    const Complex left_shg = left_p0 / left_phase;
    const Complex right_shg = right_p0 / right_phase;

    const Complex mixed_p0 = 0.5 * (left_shg * left_phase + right_shg * right_phase);
    EXPECT_NEAR(mixed_p0.real(), 2.0, 1.0e-14);
    EXPECT_NEAR(mixed_p0.imag(), -0.1, 1.0e-14);

    const ModuleBase::Vector3<double> midpoint_a = 0.5 * (left_a + right_a);
    const Complex wrong_mixed
        = 0.5 * (left_shg + right_shg) * RI_2D_Comm::hybrid_input_phase(midpoint_a, translation);
    EXPECT_GT(std::abs(wrong_mixed - mixed_p0), 1.0e-3);
}
