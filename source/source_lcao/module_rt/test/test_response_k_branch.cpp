#include "source_lcao/module_rt/response_k_branch.h"
#include "source_lcao/module_rt/response_shared_memory.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#if defined(__linux__)
#include <unistd.h>
#endif

namespace
{
using namespace ModuleRT;

ResponseMemoryIdentity identity(const std::string& layout)
{
    ResponseMemoryIdentity id;
    id.backend_commit = "d7aec4da5b2ce1dfe7c7d35cdfbd0e5c93b3ad70";
    id.backend_abi = "abacus.rt-response.native.v2";
    id.material_fingerprint = "independently-verified-material";
    id.layout_fingerprint = layout;
    return id;
}

ResponseKBranchMapping mapping(int full)
{
    ResponseKBranchMapping map;
    for (int k = 0; k < full; ++k)
    {
        map.source.points.push_back({{static_cast<double>(k) / full, 0.0, 0.0}});
        map.source.weights.push_back(2.0 / full);
        map.source.spins.push_back(0);
        map.source.global_indices.push_back(k);
    }
    for (int k = 0; k <= full / 2; ++k) { map.source_full_indices.push_back(k); }
    if (full > 4) { map.source_full_indices[2] = full - 2; }
    std::rotate(map.source_full_indices.begin(), map.source_full_indices.begin() + 2,
                map.source_full_indices.end());
    map.full_to_representative.resize(full, -1);
    map.member_operations.resize(full, -1);
    map.restoration_indices.resize(full, -1);
    int packed = 0;
    for (std::size_t representative = 0; representative < map.source_full_indices.size(); ++representative)
    {
        const int first = map.source_full_indices[representative];
        const int second = (full - first) % full;
        const int star = first == second ? 1 : 2;
        map.target.points.push_back(map.source.points[first]);
        map.source_reciprocal_shifts.push_back({{0, 0, 0}});
        map.target.weights.push_back(star * map.source.weights[first]);
        map.target.spins.push_back(0);
        map.target.global_indices.push_back(representative);
        map.star_sizes.push_back(star);
        map.full_to_representative[first] = representative;
        map.member_operations[first] = 0;
        map.restoration_indices[first] = packed++;
        if (second != first)
        {
            map.full_to_representative[second] = representative;
            map.member_operations[second] = 1;
            map.restoration_indices[second] = packed++;
        }
    }
    map.permitted_operations = {0, 1};
    return map;
}

void copy(ResponseMemoryBuilder& builder, const ResponseMemoryField& field)
{
    if (field.scalar() == ResponseMemoryScalar::real64)
    {
        std::vector<double> values(field.count());
        field.copy_real64(values.data(), values.size());
        builder.add_real64(field.name(), field.shape(), values.data(), values.size());
    }
    else if (field.scalar() == ResponseMemoryScalar::complex128)
    {
        std::vector<std::complex<double>> values(field.count());
        field.copy_complex128(values.data(), values.size());
        builder.add_complex128(field.name(), field.shape(), values.data(), values.size());
    }
    else
    {
        std::vector<std::int64_t> values(field.count());
        field.copy_int64(values.data(), values.size());
        builder.add_int64(field.name(), field.shape(), values.data(), values.size());
    }
}

ResponseMemoryImage rewrite(const ResponseMemoryImage& source, const std::set<std::string>& omit,
                             const std::function<void(ResponseMemoryBuilder&)>& append)
{
    ResponseMemoryBuilder builder(source.identity(), source.state());
    for (const auto& field : source.fields())
    {
        if (omit.count(field.name()) == 0) { copy(builder, field); }
    }
    append(builder);
    return builder.finish();
}

ResponseMemoryImage source_image(const ResponseKBranchMapping& map)
{
    ResponseMemoryState state;
    state.accepted_scf = true;
    ResponseMemoryBuilder builder(identity("actual-full-native-layout"), state);
    const std::uint64_t n = map.source.points.size();
    std::vector<double> coordinates;
    for (const auto& point : map.source.points) { coordinates.insert(coordinates.end(), point.begin(), point.end()); }
    builder.add_real64("kmesh.points", {n, 3}, coordinates.data(), coordinates.size());
    builder.add_real64("kmesh.weights", {n}, map.source.weights.data(), n);
    builder.add_int64("kmesh.spins", {n}, map.source.spins.data(), n);
    builder.add_int64("kmesh.global_indices", {n}, map.source.global_indices.data(), n);
    const std::int64_t metadata[] = {17, 9, 0, 1, 1, static_cast<std::int64_t>(n - 1), static_cast<std::int64_t>(n - 2)};
    builder.add_int64("accepted.metadata", {7}, metadata, 7);
    const double initial[] = {0, 0, 0, 0, 0, 0};
    builder.add_real64("field.t0", {6}, initial, 6);
    std::vector<double> wg(n * 3, 0.0);
    std::vector<double> ekb(n * 3);
    std::vector<std::complex<double>> history(n * 4);
    for (std::size_t k = 0; k < n; ++k)
    {
        const std::string suffix = std::to_string(k);
        std::vector<std::complex<double>> psi(6);
        std::vector<std::complex<double>> previous(6);
        std::vector<std::complex<double>> dmk(4);
        for (std::size_t i = 0; i < 6; ++i)
        {
            psi[i] = {100.0 * k + i + 1, -0.25 * (i + 1)};
            previous[i] = {200.0 * k + i + 1, 0.125 * (i + 1)};
        }
        for (std::size_t i = 0; i < 4; ++i)
        {
            dmk[i] = {map.source.weights[k] * (k + 1), map.source.weights[k] * (i + 1)};
            history[4 * k + i] = {10.0 * k + i, -0.5 * i};
        }
        builder.add_complex128("psi.k" + suffix, {3, 2}, psi.data(), psi.size());
        builder.add_complex128("psi_previous.k" + suffix, {3, 2}, previous.data(), previous.size());
        builder.add_complex128("dmk.k" + suffix, {2, 2}, dmk.data(), dmk.size());
        wg[3 * k] = map.source.weights[k];
        wg[3 * k + 1] = map.source.weights[k];
        for (std::size_t band = 0; band < 3; ++band) { ekb[3 * k + band] = 10.0 * k + band; }
    }
    builder.add_real64("wg", {n, 3}, wg.data(), wg.size());
    builder.add_real64("ekb", {n, 3}, ekb.data(), ekb.size());
    builder.add_complex128("hamiltonian.previous", {n, 4}, history.data(), history.size());
    builder.add_complex128("overlap.previous", {n, 4}, history.data(), history.size());
    const double grid[] = {0.125, 0.25, 0.5, 1.0};
    const std::complex<double> reciprocal[] = {{0.25, -0.5}, {0.125, -0.25}};
    for (const std::string name : {"rho", "rho_saved", "rho_core", "potential.fixed", "dmr_saved.spin0"})
    {
        builder.add_real64(name, {4}, grid, 4);
    }
    for (const std::string name : {"rhog", "rhog_saved", "rhog_core"})
    {
        builder.add_complex128(name, {2}, reciprocal, 2);
    }
    for (const std::string name : {"potential.effective", "potential.smooth", "potential.vnew"})
    {
        builder.add_real64(name, {1, 4}, grid, 4);
    }
    for (const std::string name : {"potential.tau", "potential.tau_smooth"})
    {
        builder.add_real64(name, {0, 0}, nullptr, 0);
    }
    for (const std::string prefix : {"dmr", "hamiltonian.live", "overlap.live", "hamiltonian.accepted", "overlap.accepted"})
    {
        builder.add_real64(prefix + ".pair0.image0", {2, 2}, grid, 4);
    }
    const std::vector<std::string> energies = {
        "etot", "etot_old", "etot_delta", "eband", "deband", "etxc", "etxcc", "vtxc", "ewald",
        "hartree", "demet", "descf", "exx", "ml_exx", "efield", "gatefield", "evdw", "correction_el",
        "etot_harris", "deband_harris", "esol_el", "esol_cav", "edftu", "edeepks_scf", "edeepks_delta",
        "escon", "ekinetic", "e_local_pp"};
    for (const auto& suffix : energies) { builder.add_real64("energy." + suffix, {1}, grid, 1); }
    for (const std::string name : {"fermi.ef", "fermi.ef_up", "fermi.ef_dw", "bandgap", "nelec_spin"})
    {
        builder.add_real64(name, {1}, grid, 1);
    }
    return builder.finish();
}

std::vector<double> real_values(const ResponseMemoryImage& image, const std::string& name)
{
    const auto& field = image.field(name);
    std::vector<double> values(field.count());
    field.copy_real64(values.data(), values.size());
    return values;
}

std::vector<std::complex<double>> complex_values(const ResponseMemoryImage& image, const std::string& name)
{
    const auto& field = image.field(name);
    std::vector<std::complex<double>> values(field.count());
    field.copy_complex128(values.data(), values.size());
    return values;
}
}

TEST(ResponseKBranch, SelectsNonmonotonicRepresentativesAndScalesOnlyWeightedFields)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    const auto before = source.encode();
    const auto target_id = identity("actual-reduced-native-layout");
    const auto target = derive_response_k_branch(source, source.identity(), target_id, map);
    target.validate_identity(target_id);
    const auto target_mesh = response_image_kmesh(target);
    EXPECT_EQ(target_mesh.points, map.target.points);
    EXPECT_EQ(target_mesh.weights, map.target.weights);
    const auto wg = real_values(target, "wg");
    const auto ekb = real_values(target, "ekb");
    const auto hs = complex_values(target, "hamiltonian.previous");
    for (std::size_t k = 0; k < map.target.points.size(); ++k)
    {
        const int original = map.source_full_indices[k];
        const double ratio = map.target.weights[k] / map.source.weights[original];
        const std::string suffix = std::to_string(k);
        EXPECT_EQ(complex_values(target, "psi.k" + suffix), complex_values(source, "psi.k" + std::to_string(original)));
        EXPECT_EQ(complex_values(target, "psi_previous.k" + suffix), complex_values(source, "psi_previous.k" + std::to_string(original)));
        auto dmk = complex_values(source, "dmk.k" + std::to_string(original));
        for (auto& value : dmk) { value *= ratio; }
        EXPECT_EQ(complex_values(target, "dmk.k" + suffix), dmk);
        EXPECT_EQ(wg[3 * k], map.target.weights[k]);
        EXPECT_EQ(wg[3 * k + 2], 0.0);
        EXPECT_EQ(ekb[3 * k], 10.0 * original);
        EXPECT_EQ(hs[4 * k], std::complex<double>(10.0 * original, 0));
    }
    for (const std::string name : {"rho", "rho_saved", "potential.effective", "potential.vnew", "dmr.pair0.image0", "hamiltonian.accepted.pair0.image0", "energy.etot"})
    {
        EXPECT_EQ(real_values(target, name), real_values(source, name));
    }
    std::int64_t metadata[7];
    target.field("accepted.metadata").copy_int64(metadata, 7);
    EXPECT_EQ(metadata[0], 17);
    EXPECT_EQ(metadata[1], 9);
    EXPECT_EQ(metadata[5], 0);
    EXPECT_EQ(metadata[6], 0);
    EXPECT_EQ(source.encode(), before);
    const auto again = derive_response_k_branch(source, source.identity(), target_id, map);
    EXPECT_EQ(again.encode(), target.encode());
}

TEST(ResponseKBranch, UsesActualWeightRatioAndPreservesTargetUlpCoordinatesFor27Points)
{
    auto map = mapping(27);
    const auto source = source_image(map);
    std::size_t selected = 0;
    while (map.star_sizes[selected] != 2) { ++selected; }
    map.target.weights[selected] = std::nextafter(map.target.weights[selected], 1.0);
    map.target.points[selected][0] = std::nextafter(map.target.points[selected][0], 1.0);
    const auto target = derive_response_k_branch(source, source.identity(), identity("reduced-27"), map);
    const auto actual = response_image_kmesh(target);
    EXPECT_EQ(actual.points, map.target.points);
    EXPECT_EQ(actual.weights, map.target.weights);
    const int original = map.source_full_indices[selected];
    const double ratio = map.target.weights[selected] / map.source.weights[original];
    ASSERT_NE(ratio, 2.0);
    auto expected = complex_values(source, "dmk.k" + std::to_string(original));
    for (auto& value : expected) { value *= ratio; }
    EXPECT_EQ(complex_values(target, "dmk.k" + std::to_string(selected)), expected);
    EXPECT_EQ(real_values(target, "wg")[3 * selected], map.target.weights[selected]);
}

TEST(ResponseKBranch, RejectsBadMappingCoverageOperationsWeightsAndReciprocalGauge)
{
    const auto valid = mapping(8);
    const auto source = source_image(valid);
    const auto target = identity("reduced");
    auto bad = valid;
    bad.source_full_indices[0] = 8;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.full_to_representative.pop_back();
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.restoration_indices[0] = bad.restoration_indices[1];
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    ++bad.star_sizes[0];
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.permitted_operations.push_back(-1);
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.member_operations[0] = 3;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.target.weights[0] *= 1.01;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.target.points[0][0] += 1.0;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.target.points[0][0] += 2.e-12;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.source.global_indices[0] = 1;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.source_reciprocal_shifts.pop_back();
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
    bad = valid;
    bad.source_reciprocal_shifts[0][0] = std::numeric_limits<std::int64_t>::max();
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, bad), std::invalid_argument);
}

TEST(ResponseKBranch, ExplicitReciprocalShiftsPreservePsiHistoryAndScaleOnlyWeightedArrays)
{
    auto map = mapping(27);
    const auto source = source_image(map);
    const auto before = source.encode();
    map.source_reciprocal_shifts[0] = {{-1, 2, -3}};
    for (int axis = 0; axis < 3; ++axis)
    {
        map.target.points[0][axis] += map.source_reciprocal_shifts[0][axis];
    }
    const auto target_id = identity("actual-folded-native-layout");
    const auto derived = derive_response_k_branch(source, source.identity(), target_id, map);
    const auto original = map.source_full_indices[0];
    const auto suffix = std::to_string(original);
    EXPECT_EQ(complex_values(derived, "psi.k0"), complex_values(source, "psi.k" + suffix));
    EXPECT_EQ(complex_values(derived, "psi_previous.k0"), complex_values(source, "psi_previous.k" + suffix));
    EXPECT_EQ(real_values(derived, "ekb")[0], real_values(source, "ekb")[3 * original]);
    EXPECT_EQ(complex_values(derived, "hamiltonian.previous")[0], complex_values(source, "hamiltonian.previous")[4 * original]);
    EXPECT_EQ(complex_values(derived, "overlap.previous")[0], complex_values(source, "overlap.previous")[4 * original]);
    auto dmk = complex_values(source, "dmk.k" + suffix);
    const double ratio = map.target.weights[0] / map.source.weights[original];
    for (auto& value : dmk) { value *= ratio; }
    EXPECT_EQ(complex_values(derived, "dmk.k0"), dmk);
    EXPECT_EQ(real_values(derived, "wg")[0], map.target.weights[0]);
    EXPECT_EQ(response_image_kmesh(derived).points, map.target.points);
    EXPECT_EQ(real_values(derived, "dmr.pair0.image0"), real_values(source, "dmr.pair0.image0"));
    EXPECT_EQ(source.encode(), before);
    map.source_reciprocal_shifts[0][1] = -2;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target_id, map), std::invalid_argument);
}

TEST(ResponseKBranch, RejectsPeriodicDuplicateSourcesTargetsAndAmbiguousIdentityRoutes)
{
    const auto valid = mapping(8);
    const auto source = source_image(valid);
    const auto target = identity("reduced");
    auto duplicate_source = valid;
    duplicate_source.source.points[1] = duplicate_source.source.points[0];
    duplicate_source.source.points[1][0] += 1.0;
    const auto duplicate_source_image = source_image(duplicate_source);
    EXPECT_THROW(response_image_kmesh(duplicate_source_image), std::invalid_argument);
    auto duplicate_target = valid;
    duplicate_target.target.points[1] = duplicate_target.target.points[0];
    duplicate_target.target.points[1][2] += 1.0 - 5e-13;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, duplicate_target), std::invalid_argument);
    auto ambiguous = valid;
    for (std::size_t full = 0; full < ambiguous.member_operations.size(); ++full)
    {
        if (ambiguous.member_operations[full] != 0)
        {
            ambiguous.member_operations[full] = 0;
            break;
        }
    }
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), target, ambiguous), std::invalid_argument);
    double residual = 0.0;
    const std::array<double, 3> origin = {{0, 0, 0}};
    const std::array<double, 3> fractional = {{-1.0 + 2e-12, 0, 0}};
    EXPECT_THROW(response_k_reciprocal_shift(origin, fractional, residual), std::invalid_argument);
    const std::array<double, 3> overflow = {{std::ldexp(1.0, 63), 0, 0}};
    EXPECT_THROW(response_k_reciprocal_shift(origin, overflow, residual), std::invalid_argument);
}

TEST(ResponseKBranch, RejectsUnselectedMissingOrMalformedKFieldsAndUnknownFields)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    const auto target = identity("reduced");
    int unselected = 0;
    while (std::find(map.source_full_indices.begin(), map.source_full_indices.end(), unselected) != map.source_full_indices.end()) { ++unselected; }
    const std::string name = "psi.k" + std::to_string(unselected);
    auto missing = rewrite(source, {name}, [](ResponseMemoryBuilder&) {});
    EXPECT_THROW(derive_response_k_branch(missing, source.identity(), target, map), std::invalid_argument);
    auto malformed = rewrite(source, {name}, [&name](ResponseMemoryBuilder& builder) {
        const std::complex<double> values[6] = {};
        builder.add_complex128(name, {1, 6}, values, 6);
    });
    EXPECT_THROW(derive_response_k_branch(malformed, source.identity(), target, map), std::invalid_argument);
    auto unknown = rewrite(source, {}, [](ResponseMemoryBuilder& builder) {
        const double value = 1;
        builder.add_real64("unreviewed.future.owner", {1}, &value, 1);
    });
    EXPECT_THROW(derive_response_k_branch(unknown, source.identity(), target, map), std::invalid_argument);
    auto wrong_type = rewrite(source, {"dmk.k7"}, [](ResponseMemoryBuilder& builder) {
        const double values[4] = {};
        builder.add_real64("dmk.k7", {2, 2}, values, 4);
    });
    EXPECT_THROW(derive_response_k_branch(wrong_type, source.identity(), target, map), std::invalid_argument);
    auto wrong_history = rewrite(source, {"overlap.previous"}, [](ResponseMemoryBuilder& builder) {
        const std::complex<double> values[32] = {};
        builder.add_complex128("overlap.previous", {8, 2, 2}, values, 32);
    });
    EXPECT_THROW(derive_response_k_branch(wrong_history, source.identity(), target, map), std::invalid_argument);
}

TEST(ResponseKBranch, PreservesFractionalOccupationsAndTinyTailsWithoutNormalization)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    for (const double fraction : {1e-14, 0.125})
    {
        auto weights = real_values(source, "wg");
        for (std::size_t k = 0; k < map.source.points.size(); ++k)
        {
            weights[3 * k + 1] -= fraction * map.source.weights[k];
            weights[3 * k + 2] = fraction * map.source.weights[k];
        }
        const auto fractional = rewrite(source, {"wg"}, [&weights](ResponseMemoryBuilder& builder) {
            builder.add_real64("wg", {8, 3}, weights.data(), weights.size());
        });
        const auto before = fractional.encode();
        const auto reduced = derive_response_k_branch(fractional, source.identity(), identity("reduced"), map);
        const auto actual = real_values(reduced, "wg");
        for (std::size_t k = 0; k < map.target.points.size(); ++k)
        {
            const std::size_t original = map.source_full_indices[k];
            const double scale = map.target.weights[k] / map.source.weights[original];
            for (std::size_t band = 0; band < 3; ++band)
            {
                EXPECT_DOUBLE_EQ(actual[3 * k + band], weights[3 * original + band] * scale);
            }
            EXPECT_GT(actual[3 * k + 2], 0.0);
        }
        EXPECT_EQ(fractional.encode(), before);
    }
}

TEST(ResponseKBranch, RejectsInvalidOccupationsMetadataAndRSpaceMirrorMismatch)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    const auto target = identity("reduced");
    auto weights = real_values(source, "wg");
    weights[7 * 3 + 2] = -1e-14;
    const auto fractional = rewrite(source, {"wg"}, [&weights](ResponseMemoryBuilder& builder) {
        builder.add_real64("wg", {8, 3}, weights.data(), weights.size());
    });
    EXPECT_THROW(derive_response_k_branch(fractional, source.identity(), target, map), std::invalid_argument);
    const auto metadata = rewrite(source, {"accepted.metadata"}, [](ResponseMemoryBuilder& builder) {
        const std::int64_t values[] = {17, 9, 2, 1, 1, 7, 6};
        builder.add_int64("accepted.metadata", {7}, values, 7);
    });
    EXPECT_THROW(derive_response_k_branch(metadata, source.identity(), target, map), std::invalid_argument);
    const auto mirror = rewrite(source, {"hamiltonian.accepted.pair0.image0"}, [](ResponseMemoryBuilder&) {});
    EXPECT_THROW(derive_response_k_branch(mirror, source.identity(), target, map), std::invalid_argument);
    const auto no_mesh = rewrite(source, {"kmesh.weights"}, [](ResponseMemoryBuilder&) {});
    EXPECT_THROW(response_image_kmesh(no_mesh), std::invalid_argument);
}

TEST(ResponseKBranch, KeepsStrictSourceAndTargetIdentityRequirements)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    auto wrong_source = source.identity();
    wrong_source.layout_fingerprint = "spoofed-full-layout";
    EXPECT_THROW(derive_response_k_branch(source, wrong_source, identity("reduced"), map), std::invalid_argument);
    auto wrong_target = identity("reduced");
    wrong_target.material_fingerprint += "different";
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), wrong_target, map), std::invalid_argument);
    wrong_target = identity("reduced");
    wrong_target.mpi_size = 2;
    wrong_target.mpi_rank = 1;
    EXPECT_THROW(derive_response_k_branch(source, source.identity(), wrong_target, map), std::invalid_argument);
    EXPECT_THROW(source.validate_identity(identity("reduced")), std::invalid_argument);
}

TEST(ResponseKBranch, IdentityOnlyMapPreservesAllKBlocksWithoutClaimingReduction)
{
    auto map = mapping(8);
    map.target = map.source;
    map.source_full_indices.clear();
    map.full_to_representative.clear();
    map.star_sizes.assign(8, 1);
    map.source_reciprocal_shifts.assign(8, {{0, 0, 0}});
    map.member_operations.assign(8, 0);
    map.restoration_indices.clear();
    map.permitted_operations = {0};
    for (int point = 0; point < 8; ++point)
    {
        map.source_full_indices.push_back(point);
        map.full_to_representative.push_back(point);
        map.restoration_indices.push_back(point);
    }
    const auto source = source_image(map);
    const auto converted = derive_response_k_branch(source, source.identity(), source.identity(), map);
    EXPECT_EQ(response_image_kmesh(converted).points.size(), response_image_kmesh(source).points.size());
    EXPECT_EQ(converted.fields().size(), source.fields().size());
    EXPECT_EQ(real_values(converted, "wg"), real_values(source, "wg"));
    for (int point = 0; point < 8; ++point)
    {
        const std::string name = "dmk.k" + std::to_string(point);
        EXPECT_EQ(complex_values(converted, name), complex_values(source, name));
    }
}

TEST(ResponseKBranch, NativeTargetManifestRejectsJointlyOmittedDynamicTopologyBeforeAnyWrite)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    const auto target_id = identity("reduced");
    const std::set<std::string> omitted = {"dmr.pair0.image0", "hamiltonian.live.pair0.image0", "overlap.live.pair0.image0",
        "hamiltonian.accepted.pair0.image0", "overlap.accepted.pair0.image0"};
    const auto incomplete = rewrite(source, omitted, [](ResponseMemoryBuilder&) {});
    const auto converted = derive_response_k_branch(incomplete, source.identity(), target_id, map);
    const auto complete = derive_response_k_branch(source, source.identity(), target_id, map);
    std::map<std::string, std::vector<double>> real;
    std::map<std::string, std::vector<std::complex<double>>> complex;
    std::map<std::string, std::vector<std::int64_t>> integer;
    std::vector<ResponseMemoryTarget> manifest;
    for (const auto& field : complete.fields())
    {
        if (field.scalar() == ResponseMemoryScalar::real64)
        {
            auto& values = real[field.name()];
            values.resize(field.count(), -777.0);
            manifest.push_back(ResponseMemoryTarget::real64(field.name(), field.shape(), values.data(), values.size()));
        }
        else if (field.scalar() == ResponseMemoryScalar::complex128)
        {
            auto& values = complex[field.name()];
            values.resize(field.count(), {-777, -777});
            manifest.push_back(ResponseMemoryTarget::complex128(field.name(), field.shape(), values.data(), values.size()));
        }
        else
        {
            auto& values = integer[field.name()];
            values.resize(field.count(), -777);
            manifest.push_back(ResponseMemoryTarget::int64(field.name(), field.shape(), values.data(), values.size()));
        }
    }
    EXPECT_THROW(converted.restore_fields(target_id, manifest), std::invalid_argument);
    EXPECT_EQ(real.at("rho").front(), -777.0);
    EXPECT_EQ(integer.at("accepted.metadata").front(), -777);
    EXPECT_NO_THROW(complete.restore_fields(target_id, manifest));
}

#if defined(__linux__)
TEST(ResponseKBranch, PreliminaryShmReadKeepsMotherIdentityAndRejectsEveryNonlayoutMismatch)
{
    const auto map = mapping(8);
    const auto source = source_image(map);
    const std::string name = "/abacus_kbranch_test_" + std::to_string(getpid());
    struct Cleanup
    {
        std::string name;
        ~Cleanup() { ModuleRT::response_shm_unlink(name); }
    } cleanup = {name};
    response_shm_unlink(name);
    response_shm_publish(name, source);
    const auto target = identity("reduced");
    const auto preliminary = response_shm_read_for_derivation(name, target, source.encoded_size());
    EXPECT_EQ(preliminary.identity().layout_fingerprint, source.identity().layout_fingerprint);
    EXPECT_THROW(preliminary.validate_identity(target), std::invalid_argument);
    EXPECT_THROW(response_shm_read(name, target, source.encoded_size()), std::invalid_argument);
    auto bad = target;
    bad.backend_commit += "wrong";
    EXPECT_THROW(response_shm_read_for_derivation(name, bad, source.encoded_size()), std::invalid_argument);
    bad = target;
    bad.backend_abi += "wrong";
    EXPECT_THROW(response_shm_read_for_derivation(name, bad, source.encoded_size()), std::invalid_argument);
    bad = target;
    bad.material_fingerprint += "wrong";
    EXPECT_THROW(response_shm_read_for_derivation(name, bad, source.encoded_size()), std::invalid_argument);
    bad = target;
    bad.mpi_size = 2;
    EXPECT_THROW(response_shm_read_for_derivation(name, bad, source.encoded_size()), std::invalid_argument);
    bad = target;
    bad.pool_rank = 1;
    EXPECT_THROW(response_shm_read_for_derivation(name, bad, source.encoded_size()), std::invalid_argument);
    EXPECT_THROW(response_shm_read_for_derivation(name, target, 24), std::invalid_argument);
}
#endif
