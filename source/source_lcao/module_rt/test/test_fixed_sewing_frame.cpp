#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using Complex = std::complex<double>;

TEST(FixedSewingFrame, RectangularOperatorTileAndPadding)
{
    const std::vector<Complex> rows = {std::polar(1.0,0.31),std::polar(1.0,-0.7)};
    const std::vector<Complex> columns = {std::polar(1.0,-0.2),std::polar(1.0,0.8),Complex(1)};
    const std::vector<double> connection = {0.4,-0.1,0.2};
    std::vector<Complex> h(7,Complex(0.7,0.2));
    std::vector<Complex> s(7,Complex(0.2,-0.1));
    const auto old_h = h;
    const auto old_s = s;
    module_rt::fixed_sewing_frame_operators(rows,columns,connection,h,s);
    for (int column = 0; column < 3; ++column)
    {
        for (int row = 0; row < 2; ++row)
        {
            const int index = row+2*column;
            const Complex phase = std::conj(rows[row])*columns[column];
            const Complex expected_s = old_s[index]*phase;
            const Complex expected_h = (old_h[index]-old_s[index]*connection[column])*phase;
            EXPECT_LT(std::abs(s[index]-expected_s),1e-15);
            EXPECT_LT(std::abs(h[index]-expected_h),1e-15);
        }
    }
    EXPECT_EQ(h.back(),old_h.back());
    EXPECT_EQ(s.back(),old_s.back());
}

TEST(FixedSewingFrame, MultipleBandsRoundTripAndEmptyTiles)
{
    const std::vector<Complex> phases = {std::polar(1.0,0.4),std::polar(1.0,-0.8)};
    std::vector<Complex> coefficients = {1.0,Complex(0.3,0.4),-0.5,Complex(0.7,-0.2),Complex(9)};
    const auto original = coefficients;
    module_rt::fixed_sewing_frame_coefficients(phases,2,module_rt::SewingFrameDirection::ToFixed,coefficients);
    for (int band = 0; band < 2; ++band)
    {
        for (int row = 0; row < 2; ++row)
        {
            const int index = row+band*2;
            EXPECT_LT(std::abs(coefficients[index]-std::conj(phases[row])*original[index]),1e-15);
        }
    }
    module_rt::fixed_sewing_frame_coefficients(phases,2,module_rt::SewingFrameDirection::ToPhysical,coefficients);
    for (int index = 0; index < 4; ++index)
    { EXPECT_LT(std::abs(coefficients[index]-original[index]),1e-15); }
    EXPECT_EQ(coefficients.back(),original.back());
    const std::vector<Complex> empty;
    const std::vector<double> empty_connection;
    std::vector<Complex> h(1,Complex(8));
    std::vector<Complex> s(1,Complex(7));
    module_rt::fixed_sewing_frame_operators(phases,empty,empty_connection,h,s);
    module_rt::fixed_sewing_frame_coefficients(empty,3,module_rt::SewingFrameDirection::ToFixed,h);
    EXPECT_EQ(h[0],Complex(8));
    EXPECT_EQ(s[0],Complex(7));
}

TEST(FixedSewingFrame, InvalidInputsDoNotMutate)
{
    const std::vector<Complex> valid = {Complex(1)};
    const std::vector<Complex> invalid = {Complex(2)};
    const std::vector<double> connection = {0.4};
    const std::vector<double> nonfinite = {std::numeric_limits<double>::quiet_NaN()};
    const std::vector<double> empty;
    std::vector<Complex> h(1,Complex(3));
    std::vector<Complex> s(1,Complex(4));
    EXPECT_THROW(module_rt::fixed_sewing_frame_operators(valid,invalid,connection,h,s),std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_sewing_frame_operators(valid,valid,nonfinite,h,s),std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_sewing_frame_operators(valid,valid,empty,h,s),std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_sewing_frame_operators(valid,valid,connection,h,h),std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_sewing_frame_coefficients(valid,2,module_rt::SewingFrameDirection::ToFixed,h),std::invalid_argument);
    EXPECT_THROW(module_rt::fixed_sewing_frame_coefficients(valid,-1,module_rt::SewingFrameDirection::ToFixed,h),std::invalid_argument);
    EXPECT_EQ(h[0],Complex(3));
    EXPECT_EQ(s[0],Complex(4));
}
}
