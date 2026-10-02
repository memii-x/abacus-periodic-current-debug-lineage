#include "source_lcao/module_rt/image_transport.h"
#include "source_lcao/module_ri/exx_density_state.h"

#include <gtest/gtest.h>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;

std::vector<Complex> density_from(const std::vector<Complex>& c)
{
    std::vector<Complex> density(9, 0.0);
    const double weights[] = {2.0, 0.5};
    for (int j = 0; j < 3; ++j)
    {
        for (int i = 0; i < 3; ++i)
        {
            for (int band = 0; band < 2; ++band)
            {
                density[j * 3 + i] += weights[band] * std::conj(c[band * 3 + i]) * c[band * 3 + j];
            }
        }
    }
    return density;
}

Complex gram(const std::vector<Complex>& c, const std::vector<Complex>& s,
             const int band_i, const int band_j)
{
    Complex result = 0.0;
    for (int j = 0; j < 3; ++j)
    {
        for (int i = 0; i < 3; ++i)
        {
            result += std::conj(c[band_i * 3 + i]) * s[j * 3 + i] * c[band_j * 3 + j];
        }
    }
    return result;
}
}

TEST(ImageTransport, SourcePhaseAndInverse)
{
    const ModuleBase::Vector3<double> q(0.13, -0.27, 0.41);
    const std::vector<ModuleBase::Vector3<int>> shifts = {{-1, 0, 1}, {0, 2, -1}, {0, 0, 0}};
    const auto phase = module_rt::atom_image_phases(q, shifts);
    EXPECT_NEAR(std::abs(phase[0] - std::exp(Complex(0.0, 0.28))), 0.0, 1e-14);
    EXPECT_NEAR(std::abs(phase[1] - std::exp(Complex(0.0, -0.95))), 0.0, 1e-14);
    EXPECT_EQ(phase[2], Complex(1.0, 0.0));
    EXPECT_EQ(module_rt::local_image_phases(phase, {2, 0, 2, 1}),
              (std::vector<Complex>{phase[2], phase[0], phase[2], phase[1]}));
    EXPECT_TRUE(module_rt::local_image_phases(phase, {}).empty());
    EXPECT_THROW(module_rt::local_image_phases(phase, {-1}), std::invalid_argument);
    EXPECT_THROW(module_rt::local_image_phases(phase, {3}), std::invalid_argument);
    const auto inverse = module_rt::atom_image_phases(ModuleBase::Vector3<double>(-q.x, -q.y, -q.z), shifts);
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_NEAR(std::abs(phase[i] * inverse[i] - Complex(1.0, 0.0)), 0.0, 1e-14);
    }
}

TEST(ImageTransport, CoefficientGramAndAcceptedConjugateDensity)
{
    const auto phase = module_rt::atom_image_phases({0.13, -0.27, 0.41}, {{-1, 0, 1}, {0, 2, -1}, {0, 0, 0}});
    const std::vector<Complex> c = {{0.7, -0.2}, {-0.1, 0.6}, {0.3, 0.1},
                                   {-0.4, 0.1}, {0.5, 0.2}, {0.1, -0.7}};
    const auto changed = module_rt::transport_coefficient_block(c, phase, 2);
    auto s = std::vector<Complex>(9, Complex(0.0, 0.0));
    s[0] = 1.4;
    s[4] = 1.2;
    s[8] = 1.1;
    s[3] = Complex(0.1, -0.05);
    s[1] = std::conj(s[3]);
    s[6] = Complex(-0.07, 0.03);
    s[2] = std::conj(s[6]);
    s[7] = Complex(0.08, 0.02);
    s[5] = std::conj(s[7]);
    auto changed_s = s;
    for (int j = 0; j < 3; ++j)
    {
        for (int i = 0; i < 3; ++i)
        {
            changed_s[j * 3 + i] *= phase[i] * std::conj(phase[j]);
        }
    }
    for (int j = 0; j < 2; ++j)
    {
        for (int i = 0; i < 2; ++i)
        {
            EXPECT_NEAR(std::abs(gram(c, s, i, j) - gram(changed, changed_s, i, j)), 0.0, 1e-14);
        }
    }
    const auto original_dm = density_from(c);
    const auto transported_dm = module_rt::transport_conjugate_density_block(
        original_dm, phase, phase, module_rt::ImageBlockLayout::column_major);
    const auto oracle_dm = density_from(changed);
    for (int i = 0; i < 9; ++i)
    {
        EXPECT_NEAR(std::abs(transported_dm[i] - oracle_dm[i]), 0.0, 1e-14);
    }
    ExxDensityFrame frame;
    frame.hybrid = true;
    frame.electronic_step = 7;
    frame.source_A_ha = {0.1, -0.2, 0.3};
    ExxDensitySnapshot<Complex> snapshot;
    snapshot.capture({original_dm}, frame);
    snapshot.capture({transported_dm}, snapshot.frame());
    EXPECT_EQ(snapshot.frame().electronic_step, 7);
    EXPECT_EQ(snapshot.frame().source_A_ha, frame.source_A_ha);
    EXPECT_EQ(snapshot.dmk()[0], transported_dm);
    EXPECT_EQ(original_dm, density_from(c));
    EXPECT_THROW(snapshot.capture({module_rt::transport_conjugate_density_block(
        original_dm, {Complex(2.0, 0.0)}, phase, module_rt::ImageBlockLayout::column_major)}, frame),
        std::invalid_argument);
    EXPECT_EQ(snapshot.dmk()[0], transported_dm);
    auto inverse = phase;
    for (auto& value : inverse)
    {
        value = std::conj(value);
    }
    const auto returned = module_rt::transport_coefficient_block(changed, inverse, 2);
    for (int i = 0; i < 6; ++i)
    {
        EXPECT_NEAR(std::abs(returned[i] - c[i]), 0.0, 1e-14);
    }
}

TEST(ImageTransport, RectangularDensityLayoutsAndEmptyLocalBlocks)
{
    const std::vector<Complex> rp = {std::exp(Complex(0.0, 0.3)), std::exp(Complex(0.0, -0.2))};
    const std::vector<Complex> cp = {std::exp(Complex(0.0, -0.1)), Complex(1.0, 0.0), std::exp(Complex(0.0, 0.4))};
    const std::vector<Complex> input = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    for (const auto layout : {module_rt::ImageBlockLayout::row_major, module_rt::ImageBlockLayout::column_major})
    {
        const auto output = module_rt::transport_conjugate_density_block(input, rp, cp, layout);
        for (int j = 0; j < 3; ++j)
        {
            for (int i = 0; i < 2; ++i)
            {
                const int index = layout == module_rt::ImageBlockLayout::column_major ? j * 2 + i : i * 3 + j;
                EXPECT_NEAR(std::abs(output[index] - std::conj(rp[i]) * input[index] * cp[j]), 0.0, 1e-14);
            }
        }
        EXPECT_TRUE(module_rt::transport_conjugate_density_block({}, {}, cp, layout).empty());
        EXPECT_TRUE(module_rt::transport_conjugate_density_block({}, rp, {}, layout).empty());
    }
    EXPECT_TRUE(module_rt::transport_coefficient_block({}, rp, 0).empty());
    EXPECT_TRUE(module_rt::transport_coefficient_block({}, {}, 3).empty());
}

TEST(ImageTransport, RejectsInvalidInputsWithoutChangingSources)
{
    const std::vector<Complex> c = {Complex(0.5, 0.1)};
    EXPECT_THROW(module_rt::transport_coefficient_block(c, {Complex(2.0, 0.0)}, 1), std::invalid_argument);
    EXPECT_THROW(module_rt::transport_coefficient_block(c, {Complex(1.0, 0.0)}, 2), std::invalid_argument);
    EXPECT_THROW(module_rt::transport_coefficient_block({}, {1.0, 1.0}, std::numeric_limits<std::size_t>::max()),
                 std::invalid_argument);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(module_rt::atom_image_phases({nan, 0.0, 0.0}, {}), std::invalid_argument);
    EXPECT_THROW(module_rt::atom_image_phases({std::numeric_limits<double>::max(), 0.0, 0.0}, {{2, 0, 0}}),
                 std::invalid_argument);
    EXPECT_THROW(module_rt::transport_coefficient_block({Complex(nan, 0.0)}, {1.0}, 1), std::invalid_argument);
    EXPECT_THROW(module_rt::transport_conjugate_density_block(c, {1.0}, {1.0},
        static_cast<module_rt::ImageBlockLayout>(-1)), std::invalid_argument);
    EXPECT_EQ(c[0], Complex(0.5, 0.1));
}
