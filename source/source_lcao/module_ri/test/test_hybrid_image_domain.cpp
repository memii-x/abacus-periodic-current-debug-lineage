#include "source_lcao/module_ri/hybrid_image_domain.h"
#include "source_lcao/module_ri/hybrid_gauge_phase.h"
#include <gtest/gtest.h>
#include <tuple>

namespace
{
using Cell = RI_2D_Comm::ImageCell;
using Complex = std::complex<double>;
using Density = RI_2D_Comm::HybridGaugeComplexDensity;

Density source_density()
{
    Density density(1);
    for (int R = -2; R < 2; ++R)
    {
        RI::Tensor<Complex> tensor({1, 1});
        tensor.ptr()[0] = Complex(0.4 + 0.02 * R, 0.03 * R);
        const Cell cell{{R, 0, 0}};
        density[0][0][{1, cell}] = tensor;
    }
    return density;
}
}

TEST(HybridImageDomain, ExchangeListsPreserveAllLocalContractionPaths)
{
    using Site = RI_2D_Comm::ImageSite;
    using Blocks = std::map<int, std::map<Site, int>>;
    struct Lists
    {
        std::vector<int> a01;
        std::vector<Site> a2;
        std::vector<Site> b01;
        std::vector<Site> b2;
    };
    const Cell period{{5, 3, 1}};
    Blocks cs;
    Blocks vs;
    cs[0][{1, {{-2, 1, 0}}}] = 1;
    cs[1][{0, {{1, -1, 0}}}] = 1;
    cs[1][{1, {{-1, 0, 0}}}] = 1;
    vs[0][{1, {{2, -1, 0}}}] = 1;
    vs[1][{0, {{0, 0, 0}}}] = 1;
    std::vector<Site> images;
    for (int i : {1, 0})
    {
        for (int x = 2; x >= -2; --x)
        {
            for (int y = -1; y <= 1; ++y) { images.push_back({i, {{x, y, 0}}}); }
        }
    }
    // Enumerate nonzero products independently of the forward translation.
    auto paths = [&](const Lists& work) {
        std::vector<std::tuple<int, Site, Site, Site>> result;
        for (int a : work.a01)
        {
            for (const auto& left : work.a2)
            {
                if (!cs.at(a).count(left)) { continue; }
                for (const auto& b : work.b01)
                {
                    if (!vs.at(a).count(b)) { continue; }
                    for (const auto& right : work.b2)
                    {
                        Cell cell = right.second;
                        for (int d = 0; d < 3; ++d)
                        {
                            cell[d] -= b.second[d];
                            if (cell[d] > period[d] / 2) { cell[d] -= period[d]; }
                            if (cell[d] < -period[d] / 2) { cell[d] += period[d]; }
                        }
                        if (cs.at(b.first).count({right.first, cell}))
                        {
                            result.emplace_back(a, left, b, right);
                        }
                    }
                }
            }
        }
        return result;
    };
    Lists full{{0, 1}, images, images, images};
    const auto reference = paths(full);
    ASSERT_EQ(reference.size(), 4u);
    for (int part : {0, 1})
    {
        Lists local = full;
        local.a01 = {part};
        const auto expected = paths(local);
        RI_2D_Comm::restrict_exchange_lists(local, cs, vs, period);
        EXPECT_EQ(paths(local), expected);
        EXPECT_LT(local.a2.size(), images.size());
        EXPECT_EQ(local.b01.size(), 1u);
        EXPECT_LT(local.b2.size(), images.size());
    }
    full.b01.clear();
    RI_2D_Comm::restrict_exchange_lists(full, cs, vs, period);
    EXPECT_TRUE(full.b2.empty());
}

TEST(HybridImageDomain, SpinAdjointUsesReverseAtomPairAndImageBeforeRedistribution)
{
    const Cell cell{{2, -1, 0}};
    const Cell reverse{{-2, 1, 0}};
    RI_2D_Comm::ExchangeSector sector;
    sector[{7, 3}].insert(reverse);
    const auto domain = RI_2D_Comm::with_adjoint_images(sector);
    EXPECT_EQ(domain.at({3, 7}).count(cell), 1u);
    EXPECT_EQ(domain.at({7, 3}).count(reverse), 1u);

    RI_2D_Comm::ExchangeBlocks<Complex> up;
    RI::Tensor<Complex> tile({2, 3});
    tile(1, 2) = Complex(0.25, 0.75);
    up[3][{7, cell}] = tile;
    const auto down = RI_2D_Comm::take_spin_adjoint(up, &sector);
    EXPECT_TRUE(up.at(3).empty());
    const auto& partner = down.at(7).at({3, reverse});
    ASSERT_EQ(partner.shape[0], 3u);
    ASSERT_EQ(partner.shape[1], 2u);
    EXPECT_EQ(partner(2, 1), Complex(0.25, -0.75));
}

TEST(HybridImageDomain, CentersOddAndEvenPeriods)
{
    const Cell cell{{3, -3, 1}};
    const Cell physical{{4, 4, 1}};
    const Cell expected{{-1, 1, 0}};
    EXPECT_EQ(RI_2D_Comm::centered_image(cell, physical), expected);
    const Cell images{{7, 7, 3}};
    EXPECT_EQ(RI_2D_Comm::centered_image(cell, images), cell);
    const Cell invalid{{0, 4, 1}};
    EXPECT_THROW(RI_2D_Comm::centered_image(cell, invalid), std::invalid_argument);
}

TEST(HybridImageDomain, BoundsAllFourContractions)
{
    const Cell C{{1, 2, 0}};
    const Cell V{{3, 1, 0}};
    const Cell expected{{11, 11, 1}};
    EXPECT_EQ(RI_2D_Comm::hybrid_image_period(C, V), expected);
}

TEST(HybridImageDomain, RetainsExistingMaxNormThreshold)
{
    Density density = source_density();
    const Cell extent = RI_2D_Comm::retained_image_extent(density[0], 0.39);
    const Cell expected{{1, 0, 0}};
    EXPECT_EQ(extent, expected);
    EXPECT_EQ(density[0][0].size(), 2u);
}

TEST(HybridImageDomain, ExtendsEachSourceBeforeRealMixerAndReset)
{
    const Cell physical{{4, 1, 1}};
    const Cell images{{7, 1, 1}};
    const ModuleBase::Matrix3 lattice(1, 0, 0, 0, 1, 0, 0, 0, 1);
    Mix_DMk_2D<Complex> mixer;
    mixer.set_mixing_plain(0.3);
    RI_2D_Comm::HybridDensityLayout layout;
    std::map<int, Complex> previous;
    for (int iteration = 0; iteration < 5; ++iteration)
    {
        Density density = source_density();
        const Density unmodified = density;
        const bool restart = iteration == 0 || iteration == 3;
        const double A = 0.17 + 0.11 * iteration;
        const ModuleBase::Vector3<double> source_A(A, 0, 0);
        const std::array<double, 3> mesh_origin{{0.0, 0.0, 0.0}};
        const std::array<double, 3> input_phase = RI_2D_Comm::hybrid_input_phase_per_cell(lattice, 1.0, source_A);
        RI_2D_Comm::unfold_hybrid_images(density, physical, images, mesh_origin, input_phase);
        RI_2D_Comm::mix_common_frame_density(restart, mixer, layout, density);
        ASSERT_EQ(density[0][0].size(), 7u);
        for (int R = -3; R <= 3; ++R)
        {
            const Cell cell{{R, 0, 0}};
            const Cell representative = RI_2D_Comm::centered_image(cell, physical);
            const Complex raw = unmodified[0].at(0).at({1, representative}).ptr()[0];
            const Complex converted = raw * std::exp(Complex(0, -A * R));
            const Complex expected = restart ? converted : 0.7 * previous[R] + 0.3 * converted;
            EXPECT_NEAR(std::abs(density[0][0].at({1, cell}).ptr()[0] - expected), 0, 1e-14);
            previous[R] = expected;
        }
        const Complex original = unmodified[0].at(0).at({1, Cell{{1, 0, 0}}}).ptr()[0];
        EXPECT_NEAR(std::abs(original - Complex(0.42, 0.03)), 0, 1e-15);
    }
}

TEST(HybridImageDomain, DecodesOutputUsingInternalPeriod)
{
    Density density = source_density();
    RI_2D_Comm::HybridSpinDensity& blocks = density[0];
    const Cell images{{7, 1, 1}};
    const Cell external{{5, 0, 0}};
    blocks[0][{2, external}] = blocks[0].begin()->second;
    RI_2D_Comm::decode_hybrid_images(blocks, images);
    EXPECT_EQ(blocks[0].count({2, Cell{{-2, 0, 0}}}), 1u);
}

// Independent finite-mesh Fourier sums cover Gamma, even MP, and shifted grids.
TEST(HybridImageDomain, MatchesDirectFourierSumAtActualImages)
{
    const Cell physical{{4, 2, 1}};
    const Cell images{{13, 7, 3}};
    const double pi = std::acos(-1.0);
    const ModuleBase::Matrix3 lattice(1.2, 0.3, 0.1, -0.2, 0.9, 0.4, 0.05, -0.1, 1.7);
    const double lat0 = 2.3;
    const ModuleBase::Vector3<double> source_A(0.37, -0.19, 0.23);
    for (const std::array<double, 3>& origin : {std::array<double, 3>{{0.0, 0.0, 0.0}},
                               std::array<double, 3>{{-0.375, -0.25, 0.0}},
                               std::array<double, 3>{{0.07, 0.13, -0.09}}})
    {
        auto direct = [&](const Cell& cell) {
            Complex value = 0.0;
            for (int ix = 0; ix < physical[0]; ++ix)
            {
                for (int iy = 0; iy < physical[1]; ++iy)
                {
                    const double kx = origin[0] + double(ix) / physical[0];
                    const double ky = origin[1] + double(iy) / physical[1];
                    const double cycles = kx * cell[0] + ky * cell[1] + origin[2] * cell[2];
                    const Complex weight(0.4 + 0.03 * ix, -0.02 * iy);
                    value += weight * std::exp(Complex(0, -2.0 * pi * cycles));
                }
            }
            return value;
        };
        Density density(1);
        for (int x = -2; x < 2; ++x)
        {
            for (int y = -1; y < 1; ++y)
            {
                const Cell cell{{x, y, 0}};
                RI::Tensor<Complex> tensor({1, 1});
                tensor.ptr()[0] = direct(cell);
                density[0][0][{0, cell}] = tensor;
            }
        }
        const Density original = density;
        const std::array<double, 3> input_phase = RI_2D_Comm::hybrid_input_phase_per_cell(lattice, lat0, source_A);
        RI_2D_Comm::unfold_hybrid_images(density, physical, images, origin, input_phase);
        Mix_DMk_2D<Complex> mixer;
        mixer.set_mixing_plain(1.0);
        RI_2D_Comm::HybridDensityLayout layout;
        RI_2D_Comm::mix_common_frame_density(true, mixer, layout, density);
        ASSERT_EQ(density[0][0].size(), 273u);
        for (const RI_2D_Comm::HybridDensityRow::value_type& block : density[0][0])
        {
            const Cell& cell = block.first.second;
            // Independent Cartesian projection checks row convention and lat0.
            const double rx = lat0 * (1.2 * cell[0] - 0.2 * cell[1] + 0.05 * cell[2]);
            const double ry = lat0 * (0.3 * cell[0] + 0.9 * cell[1] - 0.1 * cell[2]);
            const double rz = lat0 * (0.1 * cell[0] + 0.4 * cell[1] + 1.7 * cell[2]);
            const double phase = -(source_A.x * rx + source_A.y * ry + source_A.z * rz);
            const Complex expected = direct(cell) * std::exp(Complex(0, phase));
            EXPECT_NEAR(std::abs(block.second.ptr()[0] - expected), 0.0, 2e-14);
        }
        // Expanded tensors and input phase must not mutate the source/history.
        for (const RI_2D_Comm::HybridDensityRow::value_type& block : original[0].at(0))
        {
            EXPECT_NEAR(std::abs(block.second.ptr()[0] - direct(block.first.second)), 0.0, 1e-15);
        }
    }
}

TEST(HybridImageDomain, ZeroFieldStillPreservesShiftedMeshTwist)
{
    Density density = source_density();
    const Density original = density;
    const Cell physical{{4, 1, 1}};
    const Cell images{{7, 1, 1}};
    const std::array<double, 3> origin{{0.125, 0.0, 0.0}};
    const std::array<double, 3> input_phase{{0.0, 0.0, 0.0}};
    RI_2D_Comm::unfold_hybrid_images(density, physical, images, origin, input_phase);
    const Cell actual{{3, 0, 0}};
    const Cell representative{{-1, 0, 0}};
    const Complex source = original[0].at(0).at({1, representative}).ptr()[0];
    const Complex result = density[0].at(0).at({1, actual}).ptr()[0];
    // Half a mesh step: exp(-i 2*pi*(1/8)*4) = -1.
    EXPECT_NEAR(std::abs(result + source), 0.0, 1e-15);
    EXPECT_EQ(original[0].at(0).at({1, representative}).ptr()[0], source);
}

TEST(HybridImageDomain, RestrictsUnwrappedDerivativesToRetainedSupport)
{
    std::map<int, std::map<std::pair<int, Cell>, RI::Tensor<double>>> values;
    std::map<int, std::map<std::pair<int, Cell>, std::array<RI::Tensor<double>, 3>>> derivatives;
    const auto make_block = [](const double value) {
        RI::Tensor<double> tensor({1, 1});
        tensor.ptr()[0] = value;
        return tensor;
    };
    const Cell kept_cell{{0, 0, 0}};
    const Cell pruned_cell{{2, 0, 0}};
    values[0][{1, kept_cell}] = make_block(0.5);
    values[0][{1, pruned_cell}] = make_block(0.05);
    values[1][{0, pruned_cell}] = make_block(0.02);

    derivatives[0][{1, kept_cell}] = {{make_block(1.0), make_block(2.0), make_block(3.0)}};
    derivatives[0][{1, pruned_cell}] = {{make_block(4.0), make_block(5.0), make_block(6.0)}};
    derivatives[1][{0, pruned_cell}] = {{make_block(7.0), make_block(8.0), make_block(9.0)}};

    const Cell extent = RI_2D_Comm::retained_image_extent(values, 0.1);
    const Cell expected_extent{{0, 0, 0}};
    EXPECT_EQ(extent, expected_extent);
    RI_2D_Comm::restrict_unwrapped_derivatives_to_support(derivatives, values);

    ASSERT_EQ(derivatives.size(), 1u);
    EXPECT_EQ(derivatives.count(1), 0u);
    ASSERT_EQ(derivatives.at(0).size(), 1u);
    EXPECT_EQ(derivatives.at(0).count({1, pruned_cell}), 0u);
    ASSERT_EQ(derivatives.at(0).count({1, kept_cell}), 1u);
    EXPECT_DOUBLE_EQ(derivatives.at(0).at({1, kept_cell})[0].ptr()[0], 1.0);
    EXPECT_DOUBLE_EQ(derivatives.at(0).at({1, kept_cell})[1].ptr()[0], 2.0);
    EXPECT_DOUBLE_EQ(derivatives.at(0).at({1, kept_cell})[2].ptr()[0], 3.0);
}
