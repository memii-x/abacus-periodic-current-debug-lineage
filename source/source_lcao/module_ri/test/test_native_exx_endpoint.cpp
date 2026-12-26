#include "source_lcao/module_ri/native_exx_endpoint.h"
#include <gtest/gtest.h>
#include <sstream>

TEST(NativeExxEndpoint, LosslessComplexBlocksAndPhysicalIdentity)
{
    RI_2D_Comm::NativeExxEndpoint<std::complex<double>> original;
    original.identity.layout = {7, 16, 16, 0, 1};
    original.identity.geometry_field = {0.001, -0.002, 0.003};
    original.energy = -0.12345678901234567;
    original.exchange.resize(1);
    RI::Tensor<std::complex<double>> block({2, 2});
    block(0, 0) = {0.12345678901234567, -0.9876543210987654};
    block(0, 1) = {1e-25, -1e-28}; // CSR thresholding must not discard these.
    block(1, 0) = {3.0, 4.0};
    block(1, 1) = {-5.0, 6.0};
    const std::pair<int, std::array<int, 3>> key{1, {{-2, 3, 0}}};
    original.exchange[0][0][key] = block;
    std::stringstream stream;
    original.write(stream);
    const auto restored = decltype(original)::read(stream, original.identity);
    EXPECT_DOUBLE_EQ(restored.energy, original.energy);
    const auto& result = restored.exchange.at(0).at(0).at(key);
    ASSERT_EQ(result.shape.size(), block.shape.size());
    for (std::size_t i = 0; i < block.shape.size(); ++i) { EXPECT_EQ(result.shape[i], block.shape[i]); }
    for (std::size_t i = 0; i < block.get_shape_all(); ++i)
    {
        EXPECT_EQ(result.ptr()[i], block.ptr()[i]);
    }
    auto different = original.identity;
    different.layout[0] += 1;
    std::stringstream wrong_step(stream.str());
    EXPECT_THROW(decltype(original)::read(wrong_step, different), std::runtime_error);
    different = original.identity;
    different.geometry_field[0] += 0.01;
    std::stringstream wrong_field(stream.str());
    EXPECT_THROW(decltype(original)::read(wrong_field, different), std::runtime_error);
    different = original.identity;
    different.layout.back() = 0;
    std::stringstream wrong_layout(stream.str());
    EXPECT_THROW(decltype(original)::read(wrong_layout, different), std::runtime_error);
    std::stringstream truncated(stream.str().substr(0, stream.str().size() - 1));
    EXPECT_THROW(decltype(original)::read(truncated, original.identity), std::exception);
}

TEST(NativeExxEndpoint, RejectsCrossKernelAndCrossSingularityWhileKeepingHseCompatible)
{
    RI_2D_Comm::NativeExxEndpoint<std::complex<double>> hse;
    hse.identity.layout = {3, 16, 16, 0, 1};
    hse.identity.geometry_field = {0.0, 0.0, 0.05, 0.25, 0.11};
    hse.energy = -0.5;
    hse.exchange.resize(1);
    RI::Tensor<std::complex<double>> block({1, 1});
    block(0, 0) = {0.25, -0.1};
    hse.exchange[0][0][{0, {{0, 0, 0}}}] = block;

    const auto legacy_hse_id = hse.identity;
    auto tagged_hse_id = hse.identity;
    RI_2D_Comm::append_native_exx_kernel_specs(tagged_hse_id, {{1, "limits", 1.0, 0.11}});
    EXPECT_TRUE(tagged_hse_id == legacy_hse_id);

    auto pbe0_spencer_id = legacy_hse_id;
    RI_2D_Comm::append_native_exx_kernel_specs(pbe0_spencer_id, {{2, "spencer", 1.0, 0.0}});
    auto pbe0_revised_id = legacy_hse_id;
    RI_2D_Comm::append_native_exx_kernel_specs(pbe0_revised_id, {{2, "revised_spencer", 1.0, 0.0}});
    auto pbe0_limits_id = legacy_hse_id;
    RI_2D_Comm::append_native_exx_kernel_specs(pbe0_limits_id, {{2, "limits", 1.0, 0.0}});

    // Legacy HSE checkpoint stays readable by HSE, rejected by PBE0.
    std::stringstream hse_stream;
    hse.write(hse_stream);
    {
        std::stringstream in(hse_stream.str());
        const auto loaded = decltype(hse)::read(in, tagged_hse_id);
        EXPECT_DOUBLE_EQ(loaded.energy, hse.energy);
    }
    {
        std::stringstream in(hse_stream.str());
        EXPECT_THROW(decltype(hse)::read(in, pbe0_spencer_id), std::runtime_error);
    }

    // PBE0 spencer checkpoint is readable by PBE0 spencer, rejected by HSE and other singularities.
    auto pbe0 = hse;
    pbe0.identity = pbe0_spencer_id;
    std::stringstream pbe0_stream;
    pbe0.write(pbe0_stream);
    {
        std::stringstream in(pbe0_stream.str());
        const auto loaded = decltype(pbe0)::read(in, pbe0_spencer_id);
        EXPECT_DOUBLE_EQ(loaded.energy, pbe0.energy);
    }
    {
        std::stringstream in(pbe0_stream.str());
        EXPECT_THROW(decltype(pbe0)::read(in, tagged_hse_id), std::runtime_error);
    }
    {
        std::stringstream in(pbe0_stream.str());
        EXPECT_THROW(decltype(pbe0)::read(in, pbe0_revised_id), std::runtime_error);
    }
    {
        std::stringstream in(pbe0_stream.str());
        EXPECT_THROW(decltype(pbe0)::read(in, pbe0_limits_id), std::runtime_error);
    }
}
