#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include "source_base/parallel_2d.h"
#include "source_base/module_external/blacs_connector.h"
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <algorithm>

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

#ifdef __MPI
TEST(FixedSewingFrame, IndependentOperatorCovarianceAndNegativeControls)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank,&size);
    if (size != 1 && size != 2 && size != 4) { GTEST_SKIP(); }
    // Independent dense oracle uses ordinary column-major loops, not the
    // production product/restore routines. H need not be Hermitian in sHG.
    const auto multiply = [](const std::vector<Complex>& a,const std::vector<Complex>& b) {
        std::vector<Complex> result(4,Complex(0));
        for (int col=0; col<2; ++col)
        { for (int row=0; row<2; ++row)
        { for (int mid=0; mid<2; ++mid) { result[row+2*col]+=a[row+2*mid]*b[mid+2*col]; } } }
        return result;
    };
    const std::vector<Complex> m = {0.6,Complex(0,0.8),Complex(0,0.8),0.6};
    const std::vector<Complex> md = {0.6,Complex(0,-0.8),Complex(0,-0.8),0.6};
    const std::vector<Complex> s = {1.4,Complex(0.17,0.12),Complex(0.17,-0.12),1.1};
    const std::vector<Complex> h = {0.8,Complex(0.2,-0.07),Complex(0.09,0.13),1.4};
    const std::vector<Complex> k = {0.12,Complex(0.07,0.03),Complex(0.07,-0.03),-0.09};
    const auto sm = multiply(s,md);
    const auto hm = multiply(h,md);
    const auto rep_s = multiply(m,sm);
    auto rep_h = multiply(m,hm);
    const auto connection = multiply(rep_s,k);
    const auto wrong_order = multiply(k,rep_s);
    double commutator = 0.0;
    double h_norm = 0.0;
    for (int i=0; i<4; ++i)
    {
        rep_h[i]+=connection[i];
        commutator+=std::norm(connection[i]-wrong_order[i]);
        h_norm+=std::norm(rep_h[i]);
    }
    EXPECT_GT(commutator,1e-4);
    // Anchor the operator direction to the production coefficient convention,
    // not merely to a matrix generated by the same proposed sandwich. This
    // non-involutive M distinguishes M S M^dagger from M^dagger S M.
    const Complex c[2] = {Complex(0.7,0.11),Complex(-0.2,0.31)};
    Complex full_c[2] = {};
    for (int row=0; row<2; ++row)
    { for (int col=0; col<2; ++col) { full_c[row]+=md[row+2*col]*c[col]; } }
    Complex rep_norm = 0.0;
    Complex full_norm = 0.0;
    for (int row=0; row<2; ++row)
    { for (int col=0; col<2; ++col)
    {
        rep_norm+=std::conj(c[row])*rep_s[row+2*col]*c[col];
        full_norm+=std::conj(full_c[row])*s[row+2*col]*full_c[col];
    } }
    EXPECT_NEAR(std::abs(rep_norm-full_norm),0.0,1e-14);
    const std::vector<Complex> zero(4,Complex(0));
    const int grid_cases = size == 4 ? 2 : 1;
    for (int grid_case=0; grid_case<grid_cases; ++grid_case)
    {
        int context = 0;
        Cblacs_get(-1,0,&context);
        std::vector<int> ranks(size);
        for (int i=0; i<size; ++i) { ranks[i]=size-1-i; }
        const int rows = grid_case == 0 ? 1 : 2;
        const int columns = size/rows;
        Cblacs_gridmap(&context,ranks.data(),rows,rows,columns);
        {
            Parallel_2D layout;
            layout.set(2,2,1,context);
            const auto tile = [&layout](const std::vector<Complex>& dense) {
                std::vector<Complex> local(layout.get_local_size());
                for (int col=0; col<layout.get_col_size(); ++col)
                { for (int row=0; row<layout.get_row_size(); ++row)
                { local[row+col*layout.get_row_size()]=dense[layout.local2global_row(row)
                    +2*layout.local2global_col(col)]; } }
                return local;
            };
            const auto lh = tile(h);
            const auto ls = tile(s);
            const auto lrh = tile(rep_h);
            const auto lrs = tile(rep_s);
            const auto lm = tile(m);
            const auto lk = tile(k);
            const auto lzero = tile(zero);
            const auto good = module_rt::measure_sewing_operator_covariance(lrh,lrs,lh,ls,lm,lk,layout);
            EXPECT_LT(good.overlap_max,1e-14);
            EXPECT_LT(good.generator_max,1e-14);
            EXPECT_LT(good.unitary_max,1e-14);
            const auto missing = module_rt::measure_sewing_operator_covariance(lrh,lrs,lh,ls,lm,lzero,layout);
            EXPECT_LT(missing.overlap_max,1e-14);
            EXPECT_GT(missing.generator_max,0.1);
            const auto wrong_m = tile(md);
            const auto wrong_phase = module_rt::measure_sewing_operator_covariance(lrh,lrs,lh,ls,wrong_m,lk,layout);
            EXPECT_GT(wrong_phase.overlap_max,0.1);
            EXPECT_LT(wrong_phase.unitary_max,1e-14);

            auto defect = h;
            const Complex delta(0.025,0.031);
            defect[0]+=delta;
            const auto ldefect = tile(defect);
            const auto bad_h = module_rt::measure_sewing_operator_covariance(lrh,lrs,ldefect,ls,lm,lk,layout);
            EXPECT_LT(bad_h.overlap_max,1e-14);
            EXPECT_GT(bad_h.generator_max,0.01);
            EXPECT_NEAR(bad_h.generator_frobenius,std::abs(delta),1e-14);
            EXPECT_NEAR(bad_h.generator_relative,std::abs(delta)/std::sqrt(h_norm),1e-14);
            const auto zero_reference = module_rt::measure_sewing_operator_covariance(lzero,lrs,lh,ls,lm,lk,layout);
            EXPECT_TRUE(std::isinf(zero_reference.generator_relative));

            auto nonunitary = m;
            nonunitary[0]+=0.1;
            const auto lnonunitary = tile(nonunitary);
            const auto bad_m = module_rt::measure_sewing_operator_covariance(lrh,lrs,lh,ls,lnonunitary,lk,layout);
            EXPECT_GT(bad_m.unitary_max,0.1);

            auto invalid = lh;
            if (layout.in_this_processor(0,0))
            {
                const int index = layout.global2local_row(0)+layout.global2local_col(0)*layout.get_row_size();
                invalid[index]=std::numeric_limits<double>::quiet_NaN();
            }
            EXPECT_THROW(module_rt::measure_sewing_operator_covariance(lrh,lrs,invalid,ls,lm,lk,layout),
                std::invalid_argument);
            auto short_tile = lh;
            if (layout.in_this_processor(0,0)) { short_tile.clear(); }
            EXPECT_THROW(module_rt::measure_sewing_operator_covariance(lrh,lrs,short_tile,ls,lm,lk,layout),
                std::invalid_argument);
            const std::vector<Complex> huge(4,Complex(1e200));
            const auto lhuge = tile(huge);
            EXPECT_THROW(module_rt::measure_sewing_operator_covariance(lrh,lrs,lh,ls,lhuge,lk,layout),
                std::invalid_argument);
            auto padded_h = lh;
            padded_h.push_back(std::numeric_limits<double>::quiet_NaN());
            const auto padded_result = module_rt::measure_sewing_operator_covariance(lrh,lrs,padded_h,ls,lm,lk,layout);
            EXPECT_NEAR(padded_result.generator_max,good.generator_max,1e-14);
            EXPECT_TRUE(std::isnan(padded_h.back().real()));
            EXPECT_EQ(lh,tile(h));
            EXPECT_EQ(lm,tile(m));
        }
        Cblacs_gridexit(context);
    }
}
#endif
}
