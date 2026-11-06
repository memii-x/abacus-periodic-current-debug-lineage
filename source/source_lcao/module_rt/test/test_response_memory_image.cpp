#include "source_lcao/module_rt/response_memory_image.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace
{
ModuleRT::ResponseMemoryIdentity identity()
{
    ModuleRT::ResponseMemoryIdentity result;
    result.backend_commit = "08618a3b73bd3975002a7e7b4ce20e7df42492d7";
    result.backend_abi = "response-cpu-complex64-v1";
    result.material_fingerprint = "structure+basis+pseudo+xc+occupations";
    result.layout_fingerprint = "fullBZ:k-order,AO-rows,AO-cols,FFT-map,BLACS-grid";
    return result;
}

ModuleRT::ResponseMemoryState accepted()
{
    ModuleRT::ResponseMemoryState result;
    result.accepted_scf = true;
    return result;
}

ModuleRT::ResponseMemoryImage sample()
{
    ModuleRT::ResponseMemoryBuilder builder(identity(), accepted());
    const double rho[] = {std::nextafter(1.0, 2.0), -0.0, 1.e-280};
    const std::complex<double> psi[] = {{0.5, -0.25}, {-1.e-30, 1.e-20}};
    const std::int64_t indices[] = {std::numeric_limits<std::int64_t>::min(), 12};
    builder.add_real64("rho", {3}, rho, 3);
    builder.add_complex128("psi", {1, 2}, psi, 2);
    builder.add_int64("indices", {2}, indices, 2);
    builder.add_real64("empty", {0, 3}, nullptr, 0);
    return builder.finish();
}

std::vector<ModuleRT::ResponseMemoryTarget> targets(double* rho,
                                                  std::complex<double>* psi,
                                                  std::int64_t* indices)
{
    return {
        ModuleRT::ResponseMemoryTarget::complex128("psi", {1, 2}, psi, 2),
        ModuleRT::ResponseMemoryTarget::real64("rho", {3}, rho, 3),
        ModuleRT::ResponseMemoryTarget::int64("indices", {2}, indices, 2),
        ModuleRT::ResponseMemoryTarget::real64("empty", {0, 3}, nullptr, 0)};
}

std::uint64_t u64(const std::vector<unsigned char>& bytes, std::size_t offset)
{
    std::uint64_t value = 0;
    for (unsigned int byte = 0; byte < 8; ++byte)
    {
        value |= static_cast<std::uint64_t>(bytes.at(offset + byte)) << (8 * byte);
    }
    return value;
}

void put64(std::vector<unsigned char>& bytes, std::size_t offset, std::uint64_t value)
{
    for (unsigned int byte = 0; byte < 8; ++byte)
    {
        bytes.at(offset + byte) = static_cast<unsigned char>(value >> (8 * byte));
    }
}

void refresh_checksum(std::vector<unsigned char>& bytes)
{
    std::uint64_t hash = UINT64_C(14695981039346656037);
    for (std::size_t offset = 24; offset < bytes.size(); ++offset)
    {
        hash ^= bytes[offset];
        hash *= UINT64_C(1099511628211);
    }
    put64(bytes, 16, hash);
}

std::size_t state_offset(const std::vector<unsigned char>& bytes)
{
    std::size_t offset = 32;
    for (int text = 0; text < 4; ++text)
    {
        offset += 8 + u64(bytes, offset);
    }
    return offset + 4 * 8;
}
}

TEST(ResponseMemoryImage, OwnsValuesAndRestoresIndependentBranchesWithExactBinary64)
{
    double input[] = {std::nextafter(1.0, 2.0), -0.0};
    ModuleRT::ResponseMemoryBuilder builder(identity(), accepted());
    builder.add_real64("rho", {2}, input, 2);
    const auto image = builder.finish();
    input[0] = 99.0;
    double first[] = {0, 0};
    double second[] = {0, 0};
    const auto one = ModuleRT::ResponseMemoryTarget::real64("rho", {2}, first, 2);
    const auto two = ModuleRT::ResponseMemoryTarget::real64("rho", {2}, second, 2);
    image.restore_fields(identity(), {one});
    image.restore_fields(identity(), {two});
    first[0] = -123;
    EXPECT_EQ(second[0], std::nextafter(1.0, 2.0));
    EXPECT_TRUE(std::signbit(second[1]));
    image.restore_fields(identity(), {one});
    EXPECT_EQ(std::memcmp(first, second, sizeof(first)), 0);
}

TEST(ResponseMemoryImage, EncodesComplexIntegersEmptyRankAndScalarWithoutObjectLayout)
{
    const auto image = sample();
    const auto bytes = image.encode();
    EXPECT_EQ(image.encoded_size(), bytes.size());
    const auto decoded = ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size());
    double rho[3] = {};
    std::complex<double> psi[2];
    std::int64_t indices[2] = {};
    decoded.restore_fields(identity(), targets(rho, psi, indices));
    EXPECT_EQ(rho[0], std::nextafter(1.0, 2.0));
    EXPECT_TRUE(std::signbit(rho[1]));
    EXPECT_EQ(rho[2], 1.e-280);
    EXPECT_EQ(psi[0], std::complex<double>(0.5, -0.25));
    EXPECT_EQ(psi[1], std::complex<double>(-1.e-30, 1.e-20));
    EXPECT_EQ(indices[0], std::numeric_limits<std::int64_t>::min());
    EXPECT_EQ(indices[1], 12);
    EXPECT_EQ(decoded.encode(), bytes);
    ModuleRT::ResponseMemoryBuilder scalar_builder(identity(), accepted());
    scalar_builder.add_real64("energy", {}, rho, 1);
    EXPECT_EQ(scalar_builder.finish().field("energy").count(), 1u);
}

TEST(ResponseMemoryImage, RejectsEveryPhysicalBackendAndRankIdentityMismatchBeforeWriting)
{
    const auto image = sample();
    double rho[] = {91, 92, 93};
    std::complex<double> psi[2];
    std::int64_t indices[2] = {};
    auto expected = identity();
    expected.backend_commit += "wrong";
    EXPECT_THROW(image.restore_fields(expected, targets(rho, psi, indices)), std::invalid_argument);
    expected = identity();
    expected.backend_abi += "wrong";
    EXPECT_THROW(image.validate_identity(expected), std::invalid_argument);
    expected = identity();
    expected.material_fingerprint += "wrong";
    EXPECT_THROW(image.validate_identity(expected), std::invalid_argument);
    expected = identity();
    expected.layout_fingerprint += "same sizes;different k order";
    EXPECT_THROW(image.validate_identity(expected), std::invalid_argument);
    expected = identity();
    expected.mpi_size = 2;
    expected.mpi_rank = 1;
    EXPECT_THROW(image.validate_identity(expected), std::invalid_argument);
    expected = identity();
    expected.pool_size = 2;
    EXPECT_THROW(image.validate_identity(expected), std::invalid_argument);
    EXPECT_EQ(rho[0], 91);
    EXPECT_EQ(rho[1], 92);
    EXPECT_EQ(rho[2], 93);
}

TEST(ResponseMemoryImage, RejectsLateBadTargetWithoutPartialMutation)
{
    const auto image = sample();
    double rho[] = {91, 92, 93};
    std::complex<double> psi[] = {{94, 95}, {96, 97}};
    std::int64_t indices[] = {98, 99};
    auto output = targets(rho, psi, indices);
    output.back() = ModuleRT::ResponseMemoryTarget::real64("empty", {0, 4}, nullptr, 0);
    EXPECT_THROW(image.restore_fields(identity(), output), std::invalid_argument);
    EXPECT_EQ(rho[0], 91);
    EXPECT_EQ(rho[2], 93);
    EXPECT_EQ(psi[0], std::complex<double>(94, 95));
    EXPECT_EQ(indices[1], 99);
    output = targets(rho, psi, indices);
    output.back() = output.front();
    EXPECT_THROW(image.restore_fields(identity(), output), std::invalid_argument);
    output = targets(rho, psi, indices);
    output.pop_back();
    EXPECT_THROW(image.restore_fields(identity(), output), std::invalid_argument);
    EXPECT_EQ(rho[0], 91);
}

TEST(ResponseMemoryImage, RejectsOverlappingDestinationsAndWrongNumericTypes)
{
    ModuleRT::ResponseMemoryBuilder builder(identity(), accepted());
    const double values[] = {1, 2};
    builder.add_real64("one", {2}, values, 2);
    builder.add_real64("two", {2}, values, 2);
    const auto image = builder.finish();
    double output[] = {7, 8, 9};
    const auto one = ModuleRT::ResponseMemoryTarget::real64("one", {2}, output, 2);
    const auto two = ModuleRT::ResponseMemoryTarget::real64("two", {2}, output + 1, 2);
    EXPECT_THROW(image.restore_fields(identity(), {one, two}), std::invalid_argument);
    EXPECT_EQ(output[0], 7);
    EXPECT_EQ(output[1], 8);
    EXPECT_EQ(output[2], 9);
    std::int64_t bad[2] = {};
    EXPECT_THROW(image.field("one").copy_int64(bad, 2), std::invalid_argument);
    EXPECT_THROW(image.field("one").copy_real64(nullptr, 2), std::invalid_argument);
    EXPECT_THROW(image.field("unknown"), std::invalid_argument);
}

TEST(ResponseMemoryImage, RejectsTrialNonzeroTimeOrStepAndInvalidIdentity)
{
    auto state = accepted();
    state.accepted_scf = false;
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(identity(), state), std::invalid_argument);
    state = accepted();
    state.electronic_step = 1;
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(identity(), state), std::invalid_argument);
    state = accepted();
    state.ionic_step = -1;
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(identity(), state), std::invalid_argument);
    state = accepted();
    state.time_au = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(identity(), state), std::invalid_argument);
    state.time_au = 1.e-100;
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(identity(), state), std::invalid_argument);
    auto id = identity();
    id.mpi_rank = 1;
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(id, accepted()), std::invalid_argument);
    id = identity();
    id.layout_fingerprint.clear();
    EXPECT_THROW(ModuleRT::ResponseMemoryBuilder(id, accepted()), std::invalid_argument);
}

TEST(ResponseMemoryImage, RejectsMalformedFieldsWithoutDamagingBuilder)
{
    ModuleRT::ResponseMemoryBuilder builder(identity(), accepted());
    const double finite[] = {1, 2};
    const double nonfinite[] = {1, std::numeric_limits<double>::infinity()};
    EXPECT_THROW(builder.finish(), std::invalid_argument);
    EXPECT_THROW(builder.add_real64("rho", {3}, finite, 2), std::invalid_argument);
    EXPECT_THROW(builder.add_real64("rho", {2}, nullptr, 2), std::invalid_argument);
    EXPECT_THROW(builder.add_real64("rho", {2}, nonfinite, 2), std::invalid_argument);
    EXPECT_THROW(builder.add_real64("rho", {UINT64_MAX, 2}, finite, 2), std::overflow_error);
    const std::vector<std::uint64_t> dimensions(17, 1);
    EXPECT_THROW(builder.add_real64("rho", dimensions, finite, 1), std::invalid_argument);
    builder.add_real64("rho", {2}, finite, 2);
    EXPECT_THROW(builder.add_real64("rho", {2}, finite, 2), std::invalid_argument);
    EXPECT_EQ(builder.finish().fields().size(), 1u);
}

TEST(ResponseMemoryImage, RejectsTruncationCorruptionTrailingBytesAndHugeLengths)
{
    const auto original = sample().encode();
    for (std::size_t length = 0; length < original.size(); ++length)
    {
        EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(original.data(), length), std::invalid_argument);
    }
    auto bytes = original;
    bytes.back() ^= 1;
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    bytes = original;
    bytes.push_back(0);
    put64(bytes, 8, bytes.size());
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    bytes = original;
    put64(bytes, 32, UINT64_MAX);
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
}

TEST(ResponseMemoryImage, ValidatesWireSemanticsEvenWhenChecksumMatches)
{
    const auto original = sample().encode();
    const std::size_t offset = state_offset(original);
    auto bytes = original;
    put64(bytes, offset, 0);
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    bytes = original;
    put64(bytes, offset + 8, 2);
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    bytes = original;
    put64(bytes, offset + 24, UINT64_C(0x7ff0000000000000));
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    bytes = original;
    put64(bytes, offset + 32, UINT64_MAX);
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    bytes = original;
    // First record: name length + "rho", type, ndim, shape, count, nbytes.
    const std::size_t record = offset + 40;
    const std::size_t shape = record + 8 + 3 + 8 + 8;
    put64(bytes, shape, UINT64_MAX);
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::overflow_error);
    bytes = original;
    const std::size_t data = shape + 8 + 8 + 8;
    put64(bytes, data, UINT64_C(0x7ff8000000000000));
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
}

TEST(ResponseMemoryImage, RejectsDuplicateWireFieldNames)
{
    ModuleRT::ResponseMemoryBuilder builder(identity(), accepted());
    const double value = 1;
    builder.add_real64("rhoA", {1}, &value, 1);
    builder.add_real64("rhoB", {1}, &value, 1);
    auto bytes = builder.finish().encode();
    const std::string second = "rhoB";
    const auto found = std::search(bytes.begin(), bytes.end(), second.begin(), second.end());
    ASSERT_NE(found, bytes.end());
    *(found + 3) = 'A';
    refresh_checksum(bytes);
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
}

TEST(ResponseMemoryImage, SupportsFull12CubedFieldCountAndLargeLayoutMetadata)
{
    // Offline bookkeeping fixture: three fields per k, plus independent H/S
    // topology records. This does not instantiate any ABACUS state or solve.
    auto id = identity();
    id.layout_fingerprint.append(256 * 1024, 'L');
    ModuleRT::ResponseMemoryBuilder builder(id, accepted());
    const std::size_t fields = 3 * 12 * 12 * 12 + 4096;
    std::vector<double> original(fields);
    std::vector<double> restored(fields, -999.0);
    std::vector<ModuleRT::ResponseMemoryTarget> output;
    output.reserve(fields);
    for (std::size_t index = 0; index < fields; ++index)
    {
        original[index] = 0.125 * index;
        const std::string name = "fullBZ.or.topology." + std::to_string(index);
        builder.add_real64(name, {1}, original.data() + index, 1);
        output.push_back(ModuleRT::ResponseMemoryTarget::real64(name, {1}, restored.data() + index, 1));
    }
    const auto image = builder.finish();
    const auto bytes = image.encode();
    ASSERT_EQ(image.encoded_size(), bytes.size());
    ASSERT_GT(image.fields().size(), 4096u);
    ASSERT_GT(image.identity().layout_fingerprint.size(), 65536u);
    const auto decoded = ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size());
    decoded.restore_fields(id, output);
    EXPECT_EQ(restored, original);
    output.back() = output.front();
    std::fill(restored.begin(), restored.end(), -777.0);
    EXPECT_THROW(decoded.restore_fields(id, output), std::invalid_argument);
    EXPECT_EQ(restored.front(), -777.0);
    EXPECT_EQ(restored.back(), -777.0);
}

TEST(ResponseMemoryImage, RejectsFieldCountBeyondActualWireBudgetAndOversizedNames)
{
    auto bytes = sample().encode();
    const std::size_t count_position = state_offset(bytes) + 32;
    put64(bytes, count_position, 100000);
    refresh_checksum(bytes);
    // Below the absolute field-count ceiling, but impossible in this buffer.
    EXPECT_THROW(ModuleRT::ResponseMemoryImage::decode(bytes.data(), bytes.size()), std::invalid_argument);
    ModuleRT::ResponseMemoryBuilder builder(identity(), accepted());
    const double value = 1.0;
    const std::string oversized_name(1025, 'n');
    EXPECT_THROW(builder.add_real64(oversized_name, {1}, &value, 1), std::invalid_argument);
    const std::uint64_t elements = std::numeric_limits<std::size_t>::max() / sizeof(double) + 1;
    if (std::numeric_limits<std::size_t>::max() >= elements)
    {
        const std::size_t count = static_cast<std::size_t>(elements);
        // Byte-count overflow is checked before reserve or dereferencing value.
        EXPECT_THROW(builder.add_real64("overwire", {elements}, &value, count), std::overflow_error);
    }
}
