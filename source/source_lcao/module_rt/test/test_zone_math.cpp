#include "source_lcao/module_rt/position_pairs.h"
#include "source_base/matrix.h"
#include "source_lcao/module_rt/zone_columns.h"
#include "source_lcao/module_rt/zone_math.h"
#include "source_lcao/module_rt/zone_sampling.h"
#include "source_lcao/module_rt/fixed_sewing_frame.h"
#include "source_lcao/module_rt/zone_wave.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_basis/module_ao/parallel_orbitals.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>

namespace module_rt
{
class ZoneMathRecoveryTest
{
  public:
    static void run(bool persistent)
    {
        const std::vector<int> records{12,1, 0,0,2,2,3, 0,1,0,1, 0,0,0, -1,1,0, 1,-1,0};
        const ZoneMap map(2, records, 0);
        const ZoneGeometry graphs{map, map, map, map, map};
        const ZonePhases fields{{1,0,0},{0,1,0},{0,0,1},2,{.13,-.02,0},{.17,.01,0}};
        const ZoneDimensions size{2, 1, 5, 0.2, {{0,0,0},{.19,.22,0}}, {.5,.5}};
        ZoneBlocks overlap;
        map.unpack({1,0,0,1, 0,0,0,0, 0,0,0,0}, overlap);
        ZoneBlocks h;
        map.unpack({.2,{.02,.04},{.02,-.04},-.3, .01,.03,.02,.01, .01,.02,.03,.01}, h);
        const ZoneBlocks previous{1,0,0,1.0001};
        const ZoneOperators op{h, overlap, h, overlap};
        ZoneMath ref(size, graphs, fields);
        ZoneTrial expected;
        ref.propose(op, previous, expected);

        ZoneMath math(size, graphs, fields, true, false);
        math.bind_interval(overlap, h, overlap, previous, false);
        math.start_ = 0;
        math.count_ = 2;
        const ZoneMath::Fold current[] = {{map, math.stage_h_, h, 0}, {map, math.arrival_h_, h, 2}};
        math.fold_batch(current, nullptr, false);
        // Distinct phases must reach their own slot even for a single atom pair.
        EXPECT_NE(math.points_[1].input[0], math.points_[1].input[8]);

        // Spoil both the trial columns and the arriving energy in one disposable slot.
        math.points_[1].input[2] += 0.4;
        const double bad = std::numeric_limits<double>::quiet_NaN();
        math.points_[1].input[8] = bad;
        if (persistent)
        {
            h[0] = bad;
        }
        ZoneTrial actual;
        actual.coefficients.resize(4);
        actual.energies.resize(2);
        math.solve(math.left_, actual, &h, true);
        EXPECT_EQ(actual.recovered_k, 1);
        const double defect = 1.0001 * 1.0001 - 1.0;
        EXPECT_NEAR(actual.max_defect_squared, defect * defect, 1.e-14);
        for (int j = 0; j < 2; ++j)
        {
            for (int i = 0; i < 2; ++i)
            {
                const ZoneScalar rho = .5 * std::conj(expected.coefficients[2 + i]) * expected.coefficients[2 + j];
                const ZoneScalar error = math.points_[1].input[i + 2 * j] - rho;
                EXPECT_LE(std::abs(error), 1.e-12);
            }
        }
        for (int i = 0; i < 2; ++i)
        {
            EXPECT_NEAR(actual.energies[i], expected.energies[i], 1.e-12);
        }
        for (int i = 0; i < 4; ++i)
        {
            EXPECT_LE(std::abs(actual.coefficients[i] - expected.coefficients[i]), 1.e-12);
        }
    }
};
} // namespace module_rt

TEST(ZoneMath, RepairOneSlotBeforeFormingDensity)
{
    module_rt::ZoneMathRecoveryTest::run(false);
    EXPECT_THROW(module_rt::ZoneMathRecoveryTest::run(true), std::runtime_error);
}

namespace
{
using module_rt::ZoneMap;
using module_rt::ZoneScalar;
using module_rt::ZoneBlocks;

TEST(ZoneMap, RankOrderAndEmptySource)
{
    // Row 1 first, one empty rank, then row 0, at a negative translation.
    const std::vector<int> records = {
        2,1, 0,0,1,2,1, 1,0,1, -1,0,0,
        0,0,
        2,1, 0,0,1,2,1, 0,0,1, -1,0,0};
    const ZoneMap map(2, records, 0);
    ZoneBlocks full;
    map.unpack({3,4,1,2}, full);
    EXPECT_TRUE(map.matches_local(full, {3,4}));
    EXPECT_FALSE(map.matches_local(full, {1,2}));
    EXPECT_FALSE(map.matches_local(full, {3, ZoneScalar(4, 1.e-25)}));
    EXPECT_FALSE(map.matches_local(full, {3}));
    EXPECT_TRUE(ZoneMap(2, records, 1).matches_local(full, {}));
    const ZoneBlocks expected{1,2,3,4};
    EXPECT_EQ(full, expected);
    std::vector<double> local;
    map.extract({7,8,9,10}, local);
    EXPECT_EQ(local, (std::vector<double>{9,10}));
    ZoneMap(2, records, 1).extract({7,8,9,10}, local);
    EXPECT_TRUE(local.empty());
    EXPECT_THROW(map.unpack({3,4,1}, full), std::invalid_argument);
}

TEST(ZoneMap, RealEndpointReturnsLocalOrderAndRejectsComplex)
{
    const std::vector<int> records = {
        2,1, 0,0,1,2,1, 1,0,1, -1,0,0,
        0,0,
        2,1, 0,0,1,2,1, 0,0,1, -1,0,0};
    ZoneMap map(2, records, 0, module_rt::ZoneBasis::Scalar);
    ZoneBlocks values{1,2,3,4};
    std::vector<double> local;
    map.extract_real(values, local);
    EXPECT_EQ(local, (std::vector<double>{3,4}));
    ZoneMap(2, records, 1, module_rt::ZoneBasis::Scalar).extract_real(values, local);
    EXPECT_TRUE(local.empty());
    values[3] = ZoneScalar(4.0, 1.e-30);
    EXPECT_THROW(map.extract_real(values, local), std::invalid_argument);
    EXPECT_THROW(map.extract_real({1,2}, local), std::invalid_argument);
}

TEST(ZoneMap, CurrentAndForceScratchAreIndependent)
{
    using module_rt::zone_columns::ColumnStorage;
    const module_rt::ZoneScalar sentinel(3.5, 2.25);
    {
        ColumnStorage large(70001, true);
        std::fill_n(large.values().data(), 70001, sentinel);
        ColumnStorage other(11, true);
        other.clear(11);
        EXPECT_EQ(sentinel, large.values()[0]);
        EXPECT_EQ(sentinel, large.values()[70000]);
    }
    ColumnStorage next(70000, true);
    next.clear(70000);
    EXPECT_TRUE(std::all_of(next.values().begin(), next.values().begin() + 70000,
                            [](module_rt::ZoneScalar x) { return x == module_rt::ZoneScalar{}; }));
}

TEST(ZoneMap, RealBankPermutationClearsOldImaginaryParts)
{
    const std::vector<int> records = {
        2,1, 0,0,1,2,1, 1,0,1, 1,-1,0,
        0,0,
        2,1, 0,0,1,2,1, 0,0,1, 1,-1,0};
    const ZoneMap map(2, records, 2, module_rt::ZoneBasis::Scalar);
    ZoneBlocks full(4, {0.0, 17.0});
    ZoneBlocks reference;
    map.unpack({3.0, -4.0, 1.25, 2.0}, reference);
    map.unpack_real({3.0, -4.0, 1.25, 2.0}, full);
    EXPECT_EQ(reference, full);
    EXPECT_THROW(map.unpack_real({1.0}, full), std::invalid_argument);
}

TEST(ZoneMap, RealUpdatesUseOriginalRankOffsetsAndPreserveSignedZero)
{
    const std::vector<int> records = {
        2,1, 0,0,1,2,1, 1,0,1, -1,0,0,
        0,0,
        2,1, 0,0,1,2,1, 0,0,1, -1,0,0};
    const ZoneMap first(2, records, 0, module_rt::ZoneBasis::Scalar);
    const ZoneMap empty(2, records, 1, module_rt::ZoneBasis::Scalar);
    const ZoneMap last(2, records, 2, module_rt::ZoneBasis::Scalar);
    module_rt::ZoneChanges changes;
    ZoneBlocks actual;
    ZoneBlocks expected;
    first.unpack_real({3,4,0,2}, actual);
    ASSERT_TRUE(empty.collect_changes({}, {}, changes));
    EXPECT_TRUE(changes.values.empty());
    ASSERT_TRUE(first.collect_changes({3,4}, {3,4}, changes));
    EXPECT_TRUE(changes.spans.empty());
    first.apply_changes(changes, actual);
    ASSERT_TRUE(last.collect_changes({0,2}, {-0.0,2}, changes));
    EXPECT_EQ(changes.spans, (std::vector<int>{2,2}));
    first.apply_changes(changes, actual);
    first.unpack_real({3,4,-0.0,2}, expected);
    ASSERT_EQ(actual.size(), expected.size());
    EXPECT_EQ(0, std::memcmp(actual.data(), expected.data(), actual.size() * sizeof(ZoneScalar)));
    EXPECT_FALSE(first.collect_changes({}, {3,4}, changes));
    EXPECT_FALSE(first.collect_changes({3}, {3}, changes));
}

TEST(ZoneMap, ChangedSpansSplitLongRuns)
{
    constexpr int n = 2081;
    std::vector<int> records = {n,1, 0,0,1,1,n, 0,0};
    for (int i = 0; i < n; ++i) { records.insert(records.end(), {i-1040,0,0}); }
    const ZoneMap graph(1, records, 0, module_rt::ZoneBasis::Scalar);
    std::vector<double> old(n,0.);
    std::vector<double> fresh(n,1.);
    fresh.back() = 2.;
    module_rt::ZoneChanges changes;
    ASSERT_TRUE(graph.collect_changes(old, fresh, changes));
    EXPECT_EQ(changes.spans, (std::vector<int>{0,1024,1024,1024,2048,33}));
    ZoneBlocks actual;
    ZoneBlocks expected;
    graph.unpack_real(old, actual);
    graph.unpack_real(fresh, expected);
    graph.apply_changes(changes, actual);
    EXPECT_EQ(actual, expected);
}

TEST(ZoneMap, ChangedSpansValidateBeforeWriting)
{
    std::vector<int> records = {35,1, 0,0,1,1,35, 0,0};
    for (int i = 0; i < 35; ++i) { records.insert(records.end(), {i-18,0,0}); }
    const ZoneMap graph(1, records, 0, module_rt::ZoneBasis::Scalar);
    std::vector<double> old(35,1.);
    auto fresh = old;
    fresh[1] = 0.7;
    fresh[34] = 4.;
    module_rt::ZoneChanges changes;
    ASSERT_TRUE(graph.collect_changes(old, fresh, changes));
    EXPECT_EQ(changes.spans, (std::vector<int>{0,16,32,3}));
    ZoneBlocks actual;
    ZoneBlocks expected;
    graph.unpack_real(old, actual);
    graph.unpack_real(fresh, expected);
    graph.apply_changes(changes, actual);
    EXPECT_EQ(actual, expected);
    changes.values[0] = 99.;
    for (const auto& invalid : std::vector<std::vector<int>>{{0,16,15,3},{0,16,33,3},{0,16,32},{0,16,32,2}})
    {
        changes.spans = invalid;
        EXPECT_THROW(graph.apply_changes(changes, actual), std::invalid_argument);
        EXPECT_EQ(actual, expected);
    }
    fresh[21] = 0.2;
    ASSERT_TRUE(graph.collect_changes(old, fresh, changes));
    EXPECT_EQ(changes.spans, (std::vector<int>{0,35}));
    graph.apply_changes(changes, actual);
    graph.unpack_real(fresh, expected);
    EXPECT_EQ(actual, expected);
}

TEST(ZoneMap, DuplicateSlotAndMissingImage)
{
    const std::vector<int> duplicate = {4,1, 0,0,2,2,1, 0,1,0,0, 0,0,0};
    EXPECT_THROW(ZoneMap(2, duplicate, 0), std::invalid_argument);
    const std::vector<int> missing = {2,1, 0,0,1,2,1, 0,0,1, 0,0,0};
    EXPECT_THROW(ZoneMap(2, missing, 0), std::invalid_argument);
}

#if 1 // Run the same oracle with both integer interfaces
TEST(PositionPairs, StableOrderAndSeparateDirectedImages)
{
    module_rt::PositionPairs pairs;
    pairs.add(2, 1, 0, 3, 2);
    pairs.add(1, 2, 0, 2, 3);
    pairs.add(2, 3, 1, 3, 5);
    pairs.add(2, 1, 2, 3, 2);
    pairs.add(1, 2, 1, 2, 3);
    const auto groups = pairs.take();
    ASSERT_EQ(groups.size(), 3);
    EXPECT_EQ(groups[0].work, 15);
    EXPECT_EQ(groups[0].column, 3);
    EXPECT_EQ(groups[1].row, 2);
    EXPECT_EQ(groups[1].column, 1);
    EXPECT_EQ(groups[1].work, 12);
    EXPECT_EQ(groups[1].images, (std::vector<int>{0, 2}));
    EXPECT_EQ(groups[2].row, 1);
    EXPECT_EQ(groups[2].images, (std::vector<int>{0, 1}));
    EXPECT_TRUE(pairs.take().empty());
}

TEST(ZoneMath, ScalarDensityOverwritesFirstTileAndAccumulatesTail)
{
    using namespace module_rt;
    const std::vector<int> records{3,1, 0,0,1,1,3, 0,0, 0,0,0, -1,0,0, 1,0,0};
    const ZoneMap graph(1, records, 0, ZoneBasis::Scalar);
    const ZoneGeometry geometry{graph, graph, graph, graph, graph};
    const ZonePhases phases{{1,0,0}, {0,1,0}, {0,0,1}, 1, {0,0,0}, {0,0,0}};
    ZoneBlocks s;
    graph.unpack({1, 0, 0}, s);
    const ZoneBlocks h(3);
    const ZoneOperators op{h, s, h, s};
    ZoneTrial trial;
    trial.pauli.assign(3, 42.0);
    for (int nk : {17, 33, 0})
    {
        ZoneDimensions size{1, 1, 0, 0.1, {}, {}};
        double origin = 0.0;
        double image = 0.0;
        for (int k = 0; k < nk; ++k)
        {
            const double x = k % 2 == 0 ? 0.0 : 0.5;
            const double w = 0.001 * (k + 1);
            size.points.emplace_back(x, 0.0, 0.0);
            size.weights.push_back(w);
            origin += w;
            image += k % 2 == 0 ? w : -w;
        }
        const ZoneBlocks previous(nk, 1.0);
        ZoneMath solver(size, geometry, phases);
        solver.propose(op, previous, trial);
        ASSERT_EQ(trial.pauli.size(), 3u);
        EXPECT_NEAR(trial.pauli[0], image, 1.e-13);
        EXPECT_NEAR(trial.pauli[1], origin, 1.e-13);
        EXPECT_NEAR(trial.pauli[2], image, 1.e-13);
    }
}

TEST(ZoneMath, ScalarFourPointMatchesDirectWithShiftsAndRepeatedResidues)
{
    using namespace module_rt;
    // The -1,+1 images share one x residue but carry different phases.
    const std::vector<int> records{20,1, 0,0,2,2,5, 0,1,0,1, 0,0,0, -1,0,0, 1,0,0, 1,1,1, -1,-1,-1};
    const ZoneMap graph(2, records, 0, ZoneBasis::Scalar);
    const ZoneGeometry geometry{graph, graph, graph, graph, graph};
    const ZonePhases phases{{1,.2,0},{0,1,0},{0,0,1},2,{.13,-.02,0},{.17,.01,.07}};
    ZoneDimensions shape{2,1,0,.02,{},{}};
    ZoneBlocks left, h, overlap, identity(20);
    ZoneBlocks host{.3,.11,.11,-.2, .08,.12,.13,.04, .08,.13,.12,.04,
                  .01,.04,.02,.09, .01,.02,.04,.09};
    graph.unpack(host, h);
    identity[0] = identity[3] = 1.0;
    graph.unpack(identity, overlap);
    for (int k = 0; k < 8; ++k)
    {
        shape.points.emplace_back(.03 + (k % 2) * .5, .17 + ((k / 2) % 2) * .5, k / 4 * .37);
        shape.weights.push_back(.25);
        left.emplace_back(.6,0);
        left.emplace_back(0,.8);
    }
    ZoneMath direct(shape, geometry, phases, true, false);
    ZoneMath planes(shape, geometry, phases, true, true);
    direct.bind_interval(overlap, h, overlap, left, false);
    planes.bind_interval(overlap, h, overlap, left, false);
    ZoneTrial a, b;
    for (double change : {.01, -.04})
    {
        host[0] += change;
        graph.unpack(host, h);
        direct.propose_interval(h, a);
        planes.propose_interval(h, b);
#ifdef __FFTW3
        EXPECT_EQ(4, b.plane_points);
#endif
        ASSERT_EQ(a.pauli.size(), b.pauli.size());
        for (std::size_t i = 0; i < a.coefficients.size(); ++i)
        {
            EXPECT_LE(std::abs(a.coefficients[i] - b.coefficients[i]), 1.e-12);
        }
        for (std::size_t i = 0; i < a.energies.size(); ++i) { EXPECT_NEAR(a.energies[i], b.energies[i], 1.e-12); }
        for (std::size_t i = 0; i < a.pauli.size(); ++i) { EXPECT_NEAR(a.pauli[i], b.pauli[i], 1.e-12); }
    }
}

TEST(ZoneMath, MovingSpinorPlaneUsesTheNewMetricPhaseAndOverwritesBorrowedColumns)
{
    using namespace module_rt;
    // The two nonzero x images alias onto a single FFT residue. The stage
    // field differs from the arrival field and includes a non-axial shift.
    const std::vector<int> records{48,1, 0,0,4,4,3, 0,1,2,3, 0,1,2,3, 0,0,0, -1,0,0, 1,0,0};
    const ZoneMap graph(4, records, 0, ZoneBasis::Spinor);
    const ZoneGeometry geometry{graph, graph, graph, graph, graph};
    const ZonePhases fields{{1,.2,0},{0,1,0},{0,0,1},2,{.13,-.02,0},{.17,.01,.07}};
    ZoneDimensions shape{4,2,0,.07,{},{}};
    ZoneBlocks c, raw_h(48), raw_s(48), raw_motion(48), h, s, motion;
    for (int i = 0; i < 4; ++i)
    {
        raw_h[5*i] = .07 + .03*i;
        raw_s[5*i] = 1.0;
        raw_s[16 + 5*i] = raw_s[32 + 5*i] = .007;
    }
    raw_h[1] = {.02,.01};
    raw_h[4] = std::conj(raw_h[1]);
    raw_h[2] = raw_h[8] = .05;
    raw_motion[2] = raw_motion[7] = {.01,-.03};
    raw_motion[16 + 8] = raw_motion[16 + 13] = {-.06,.02};
    raw_motion[32 + 2] = raw_motion[32 + 7] = {.08,-.04};
    graph.unpack(raw_h,h);
    graph.unpack(raw_s,s);
    for (int k = 0; k < 8; ++k)
    {
        shape.points.emplace_back(.03 + (k%2)*.5, .17 + ((k/2)%2)*.5, k/4*.37);
        shape.weights.push_back(.125);
        c.insert(c.end(), {1.,.01,.02,0., 0.,.01,.03,1.});
    }
    for (const bool spin_mixing : {false, true})
    {
        // A single forbidden component must select the full operator.
        raw_motion[1] = spin_mixing ? .04 : 0.;
        graph.unpack(raw_motion, motion);
        ZoneBlocks workspace(8*4*4 + 31, ZoneScalar(std::numeric_limits<double>::quiet_NaN(), 2.0));
        const auto* address = workspace.data();
        ZoneMath full(shape, geometry, fields, true, false);
        ZoneMath compact(shape, geometry, fields, true, true, &workspace);
        full.set_connection(motion);
        compact.set_connection(motion);
        full.bind_interval(s, h, s, c, false);
        compact.bind_interval(s, h, s, c, false);
        for (double field : {.03, -.04})
        {
            raw_h[0] = field;
            graph.unpack(raw_h, h);
            ZoneTrial a, b;
            full.propose_interval(h, a);
            compact.propose_interval(h, b);
#ifdef __FFTW3
            EXPECT_EQ(field > 0 ? 4 : 0, b.plane_points);
#endif
            ASSERT_EQ(a.coefficients.size(), b.coefficients.size());
            ASSERT_EQ(a.energies.size(), b.energies.size());
            ASSERT_EQ(a.pauli.size(), b.pauli.size());
            for (std::size_t i = 0; i < a.coefficients.size(); ++i)
            {
                EXPECT_LE(std::abs(a.coefficients[i] - b.coefficients[i]), 1.e-12);
            }
            for (std::size_t i = 0; i < a.energies.size(); ++i) { EXPECT_NEAR(a.energies[i], b.energies[i], 1.e-12); }
            for (std::size_t i = 0; i < a.pauli.size(); ++i) { EXPECT_NEAR(a.pauli[i], b.pauli[i], 1.e-12); }
            compact.release_plane(workspace);
            EXPECT_EQ(address, workspace.data());
            std::fill(workspace.begin(), workspace.end(), ZoneScalar(37., 12.));
        }
    }
}

TEST(ZoneMath, MovingSpinorSeparatesNewOverlapAndHistoricalImages)
{
    using namespace module_rt;
    // H has two on-site blocks. S and the connection also cover off-site
    // blocks. A transported old H in the second pass has a different image list.
    const ZoneMap h(4, {8,2, 0,0,2,2,1, 0,1,0,1, 0,0,0, 1,1,2,2,1, 2,3,2,3, 0,0,0}, 0);
    const ZoneMap s(4, {16,4, 0,0,2,2,1, 0,1,0,1, 0,0,0, 1,1,2,2,1, 2,3,2,3, 0,0,0,
                         0,1,2,2,1, 0,1,2,3, 1,-1,0, 1,0,2,2,1, 2,3,0,1, -1,1,0}, 0);
    ZoneBlocks overlap, connection, previous;
    s.unpack({1.,0.,0.,1., 1.2,0.,0.,1.2, .03,0.,0.,.03, .03,0.,0.,.03}, overlap);
    s.unpack({0.,0.,0.,0., 0.,0.,0.,0., .07,0.,0.,.07, -.09,0.,0.,-.09}, connection);
    const ZoneBlocks current{.06,.12,.12,.04, .1,.03,.03,-.07};
    const ZonePhases field{{1,.21,.31},{-.08,1,0},{0,.13,1},2,{.31,-.09,0},{.22,.05,.11}};
    ZoneDimensions shape{4,1,0,.06,{},{}};
    for (int k = 0; k < 4; ++k)
    {
        shape.points.emplace_back(.3+(k%2)*.5, .25+(k/2)*.5, .12);
        shape.weights.push_back(.25);
        previous.insert(previous.end(), {1.,.17,.2,.08});
    }
    for (const bool remapped : {false, true})
    {
        const ZoneGeometry maps{h, s, remapped ? s : h, s, s};
        const auto& prior = remapped ? overlap : current;
        ZoneBlocks buffer(256, ZoneScalar(83., 12.));
        ZoneMath ref(shape, maps, field, true, false);
        ZoneMath test(shape, maps, field, true, true, &buffer);
        ref.set_connection(connection);
        test.set_connection(connection);
        ref.bind_interval(overlap, prior, overlap, previous, false);
        test.bind_interval(overlap, prior, overlap, previous, false);
        ZoneTrial a, b;
        ref.propose_interval(current, a);
        test.propose_interval(current, b);
        ASSERT_EQ(a.coefficients.size(), b.coefficients.size());
        ASSERT_EQ(a.pauli.size(), b.pauli.size());
        for (std::size_t i = 0; i < a.coefficients.size(); ++i)
        {
            EXPECT_LE(std::abs(a.coefficients[i] - b.coefficients[i]), 1.e-12);
        }
        for (std::size_t i = 0; i < a.pauli.size(); ++i) { EXPECT_NEAR(a.pauli[i], b.pauli[i], 1.e-12); }
    }
}

TEST(ZoneMath, ScalarOddBlockUsesTheSuppliedOccupationOnce)
{
    const std::vector<int> one{9,1, 0,0,3,3,1, 0,1,2,0,1,2, 0,0,0};
    EXPECT_THROW(ZoneMap(3, one, 0), std::invalid_argument);
    const ZoneMap map(3, one, 0, module_rt::ZoneBasis::Scalar);
    const module_rt::ZoneGeometry graphs{map, map, map, map, map};
    const module_rt::ZoneVector zero(0, 0, 0);
    const module_rt::ZonePhases fields{{1,0,0}, {0,1,0}, {0,0,1}, 1, zero, zero};
    const module_rt::ZoneDimensions shape{3, 1, 7, .2, {zero}, {1.5}};
    const ZoneBlocks overlap{1,0,0, 0,1,0, 0,0,1};
    const ZoneBlocks h(9);
    const ZoneBlocks left{.6, 0, .8};
    const module_rt::ZoneOperators op{h, overlap, h, overlap};
    module_rt::ZoneMath math(shape, graphs, fields);
    module_rt::ZoneTrial trial;
    math.propose(op, left, trial);
    ASSERT_EQ(trial.pauli.size(), 9u);
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
        {
            EXPECT_NEAR(trial.pauli[3*i+j], 1.5 * std::real(std::conj(left[i]) * left[j]), 1.e-13);
        }
    }
}

// For a square full-rank pair of columns Y, weighted orthogonalization
// in a diagonal metric S is S^(-1/2) polar(S^(1/2) Y W).  Evaluate the
// 2x2 polar factor by the adjugate formula, independently of LAPACK.
ZoneBlocks scalar_moving_reference(const ZoneBlocks& left, const std::vector<double>& weights,
                                   const ZoneScalar& stage, const double dt)
{
    const ZoneScalar alpha(0.0, dt / 8.0);
    const ZoneScalar t00 = alpha * (.41 - .33);
    const ZoneScalar t11 = alpha * (-.21 + .28);
    const ZoneScalar t01 = alpha * stage * ZoneScalar(.18 - .09, 2.0 * .12);
    const ZoneScalar t10 = alpha * std::conj(stage) * ZoneScalar(.18 - .09, -2.0 * .03);
    const double mid = (.81 + 1.21) * .5;
    const ZoneScalar det = (mid + t00) * (mid + t11) - t01 * t10;
    ZoneBlocks y(4);
    for (std::size_t band = 0; band < weights.size(); ++band)
    {
        const auto c = 2 * band;
        const ZoneScalar r0 = (mid - t00) * left[c] - t01 * left[c + 1];
        const ZoneScalar r1 = (mid - t11) * left[c + 1] - t10 * left[c];
        y[c] = ((mid + t11) * r0 - t01 * r1) / det;
        y[c + 1] = ((mid + t00) * r1 - t10 * r0) / det;
    }
    if (weights.size() == 1)
    {
        const double norm = std::sqrt(1.21 * std::norm(y[0]) + .81 * std::norm(y[1]));
        return {y[0] / norm, y[1] / norm, 0.0, 0.0};
    }

    // Use the unweighted determinant for its phase even with a tiny second weight.
    const ZoneScalar determinant = 1.1 * .9 * (y[0] * y[3] - y[1] * y[2]);
    const ZoneScalar phase = determinant / std::abs(determinant);
    const ZoneScalar a = 1.1 * y[0] * weights[0];
    const ZoneScalar b = 1.1 * y[2] * weights[1];
    const ZoneScalar c = .9 * y[1] * weights[0];
    const ZoneScalar d = .9 * y[3] * weights[1];
    const double norm = std::sqrt(std::norm(a) + std::norm(b) + std::norm(c) + std::norm(d)
                                  + 2.0 * std::abs(determinant) * weights[0] * weights[1]);
    return {(a + phase * std::conj(d)) / (1.1 * norm),
            (c - phase * std::conj(b)) / (.9 * norm),
            (b - phase * std::conj(c)) / (1.1 * norm),
            (d + phase * std::conj(a)) / (.9 * norm)};
}

void check_moving_columns(bool weighted)
{
    using namespace module_rt;
    // The off-diagonal blocks are on opposite images. Arrival H, energy
    // and density use a different vector potential from both CN operators.
    const std::vector<int> records{4,4,
        0,0,1,1,1, 0,0, 0,0,0,  0,1,1,1,1, 0,1, 1,0,0,
        1,0,1,1,1, 1,0, -1,0,0,  1,1,1,1,1, 1,1, 0,0,0};
    const ZoneMap map(2, records, 0, ZoneBasis::Scalar);
    const ZoneGeometry graphs{map, map, map, map, map};
    const ZonePhases fields{{1,0,0}, {0,1,0}, {0,0,1}, 1., {.13,0,0}, {.31,0,0}};
    const ZoneBlocks h{.41, .18, .18, -.21};
    const ZoneBlocks old_h{-.33, -.09, -.09, .28};
    const ZoneBlocks s{1.21, 0., 0., .81};
    const ZoneBlocks old_s{.81, 0., 0., 1.21};
    const ZoneOperators operators{h, s, old_h, old_s};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const int nk = 17;
    ZoneDimensions shape{2, 2, 5, .43, {}, {}, {}};
    ZoneBlocks previous;
    std::vector<std::vector<double>> physical;
    for (int k = 0; k < nk; ++k)
    {
        const double w = .02 + .001 * k;
        shape.points.emplace_back(.017 + .022 * k, 0.0, 0.0);
        std::vector<double> row{w, w};
        if (weighted)
        {
            row[1] = k == 16 ? 1.e-18 : .003 + .0003 * k;
            if (k % 3 == 0) { row.resize(1); }
            shape.band_weights.push_back(row);
        }
        else { shape.weights.push_back(w); }
        physical.push_back(row);
        // At k=16 the first workspace is reused with a wider active prefix.
        previous.push_back(.8 / .9);
        previous.push_back(.6 / 1.1);
        previous.push_back(row.size() == 1 ? nan : -.6 / .9);
        previous.push_back(row.size() == 1 ? nan : .8 / 1.1);
    }

    ZoneMath solver(shape, graphs, fields);
    solver.set_connection({0., {0., .12}, {0., -.03}, 0.});
    ZoneTrial out;
    out.coefficients.assign(nk * 4, nan);
    out.energies.assign(nk * 2, nan);
    out.pauli.assign(4, nan);
    solver.propose(operators, previous, out);
    ASSERT_EQ(out.coefficients.size(), 4u * nk);
    ASSERT_EQ(out.energies.size(), 2u * nk);
    ASSERT_EQ(out.pauli.size(), 4u);
    ZoneMath bound(shape, graphs, fields);
    bound.set_connection({0., {0., .12}, {0., -.03}, 0.});
    bound.bind_interval(s, old_h, old_s, previous, false);
    ZoneTrial cached;
    for (int pass = 0; pass < 2; ++pass)
    {
        bound.propose_interval(h, cached);
        ASSERT_EQ(cached.coefficients.size(), out.coefficients.size());
        ASSERT_EQ(cached.energies.size(), out.energies.size());
        ASSERT_EQ(cached.pauli.size(), out.pauli.size());
        for (std::size_t i = 0; i < out.coefficients.size(); ++i)
        {
            EXPECT_LE(std::abs(cached.coefficients[i] - out.coefficients[i]), 1.e-13);
        }
        for (std::size_t i = 0; i < out.energies.size(); ++i)
        {
            EXPECT_NEAR(cached.energies[i], out.energies[i], 1.e-13);
        }
        for (std::size_t i = 0; i < out.pauli.size(); ++i)
        {
            EXPECT_NEAR(cached.pauli[i], out.pauli[i], 1.e-13);
        }
    }
    double density[4] = {};
    for (int k = 0; k < nk; ++k)
    {
        SCOPED_TRACE(k);
        const double angle = 2.0 * std::acos(-1.0) * shape.points[k].x;
        const auto stage = std::polar(1.0, angle + .13);
        const auto end = std::polar(1.0, angle + .31);
        const ZoneBlocks left(previous.begin() + 4 * k, previous.begin() + 4 * k + 4);
        const auto expected = scalar_moving_reference(left, physical[k], stage, shape.dt_au);
        for (int j = 0; j < 4; ++j)
        {
            EXPECT_LE(std::abs(out.coefficients[4*k+j] - expected[j]), 2.e-12);
        }
        if (physical[k].size() == 1) { EXPECT_EQ(out.energies[2*k+1], 0.0); }
        for (std::size_t j = 0; j < physical[k].size(); ++j)
        {
            const auto x = expected[2*j];
            const auto y = expected[2*j + 1];
            const double cross = std::real(std::conj(x) * y * end);
            const double energy = .41 * std::norm(x) - .21 * std::norm(y) + .36 * cross;
            EXPECT_NEAR(out.energies[2*k+j], energy, 2.e-12);
            const double weight = physical[k][j];
            density[0] += weight * std::norm(x);
            density[1] += weight * cross;
            density[2] += weight * std::real(std::conj(y) * x * std::conj(end));
            density[3] += weight * std::norm(y);
        }
    }
    for (int p = 0; p < 4; ++p) { EXPECT_NEAR(out.pauli[p], density[p], 2.e-12); }
}

TEST(ZoneMath, IndependentMidpointImagesUseStagePhaseOnlyInCN)
{
    using namespace module_rt;
    const std::vector<int> cell{4, 1, 0, 0, 2, 2, 1, 0, 1, 0, 1, 0, 0, 0};
    const std::vector<int> images{12, 1, 0, 0, 2, 2, 3, 0, 1, 0, 1, -1, -3, 0, 0, 0, 0, 1, 3, 0};
    const ZoneMap map(2, cell, 0, ZoneBasis::Scalar);
    const ZoneMap motion(2, images, 0, ZoneBasis::Scalar);
    const ZoneGeometry graphs{map, map, map, map, map};
    const ZonePhases fields{{1,0,0}, {.2,1,0}, {0,0,1}, 2., {.13,-.07,0}, {.31,.09,0}};
    const ZoneBlocks h{.41, .18, .18, -.21};
    const ZoneBlocks s{1., 0., 0., 1.};
    const ZoneBlocks left{1., 0.};
    const ZoneOperators op{h, s, h, s};
    const ZoneDimensions shape{2, 1, 0, .23, {{.17,.06,0}}, {1.}, {}};
    ZoneBlocks values;
    motion.unpack({0., {0., .12}, 0., 0., 0., 0., 0., 0., 0., 0., {0., -.03}, 0.}, values);
    const double theta = -2.0 * std::acos(-1.) * (.17 + 3. * .06) - 2. * (1.6 * .13 - 3. * .07);
    const auto phase = std::polar(1., theta);
    ZoneBlocks corrected = h;
    corrected[1] += ZoneScalar(0., .24) * phase;
    corrected[2] += ZoneScalar(0., -.06) * std::conj(phase);
    const ZoneOperators explicit_cn{h, s, corrected, s};
    ZoneMath reference(shape, graphs, fields);
    ZoneTrial expected;
    reference.propose(explicit_cn, left, expected);
    ZoneMath solver(shape, graphs, fields);
    solver.set_midpoint_connection(motion, values);
    ZoneTrial direct;
    solver.propose(op, left, direct);
    solver.bind_interval(s, h, s, left, false);
    ZoneTrial cached;
    solver.propose_interval(h, cached);
    for (const auto* trial : {&direct, &cached})
    {
        ASSERT_EQ(trial->coefficients.size(), 2u);
        EXPECT_LT(std::abs(trial->coefficients[0] - expected.coefficients[0]), 1.e-13);
        EXPECT_LT(std::abs(trial->coefficients[1] - expected.coefficients[1]), 1.e-13);
        EXPECT_NEAR(trial->energies[0], expected.energies[0], 1.e-13);
    }
}

TEST(ZoneMath, SpinorMidpointWithAdditionalImagesMatchesPaddedReference)
{
    using namespace module_rt;
    const ZoneMap small(2, {4,1, 0,0,2,2,1, 0,1,0,1, 0,0,0}, 0);
    const ZoneMap large(2, {12,1, 0,0,2,2,3, 0,1,0,1, 0,0,0, -1,0,0, 1,0,0}, 0);
    const ZoneGeometry graphs{small, small, small, small, small};
    const ZoneGeometry padded{small, large, small, large, small};
    const ZonePhases fields{{1,.2,0}, {0,1,0}, {0,0,1}, 2., {.13,-.02,0}, {.17,.01,.07}};
    const ZoneDimensions shape{2, 1, 0, .07, {{0,0,0},{.5,0,0},{0,.5,0},{.5,.5,0}}, {.25,.25,.25,.25}, {}};
    const ZoneBlocks h{.17, .08, .08, -.11};
    const ZoneBlocks s{1., 0., 0., 1.};
    const ZoneBlocks left{1.,0., 1.,0., 1.,0., 1.,0.};
    ZoneBlocks motion;
    ZoneBlocks identity;
    large.unpack({0.,0.,0.,0., {0.,.09},0.,0.,{0.,.09}, {0.,-.09},0.,0.,{0.,-.09}}, motion);
    large.unpack({1.,0.,0.,1., 0.,0.,0.,0., 0.,0.,0.,0.}, identity);
    ZoneMath full(shape, padded, fields, true, true);
    full.set_connection(motion);
    full.bind_interval(identity, h, identity, left, false);
    ZoneMath separate(shape, graphs, fields, true, true);
    separate.set_midpoint_connection(large, motion);
    separate.bind_interval(s, h, s, left, false);
    ZoneTrial expected;
    ZoneTrial actual;
    full.propose_interval(h, expected);
    separate.propose_interval(h, actual);
    ASSERT_EQ(expected.coefficients.size(), actual.coefficients.size());
    for (std::size_t i = 0; i < expected.coefficients.size(); ++i)
    {
        EXPECT_LT(std::abs(actual.coefficients[i] - expected.coefficients[i]), 1.e-12);
    }
}

TEST(ZoneMath, MovingVariableWidthWeightedPolarAndDensity)
{
    check_moving_columns(true);
}

TEST(ZoneMath, MovingEqualWidthLegacyPolarAndDensity)
{
    check_moving_columns(false);
}

TEST(ZoneMath, InvalidWeightedPrefixAndUnsupportedReuse)
{
    using namespace module_rt;
    const ZoneMap map(1, {1,1, 0,0,1,1,1, 0,0, 0,0,0}, 0, ZoneBasis::Scalar);
    const ZoneGeometry graphs{map, map, map, map, map};
    const ZonePhases fields{{1,0,0}, {0,1,0}, {0,0,1}, 1., {0,0,0}, {0,0,0}};
    ZoneDimensions shape{1, 1, 0, .1, {{0,0,0}}, {}, {{.5}}};
    EXPECT_THROW(ZoneMath(shape, graphs, fields, true, false), std::invalid_argument);
    EXPECT_THROW(ZoneMath(shape, graphs, fields, false, true), std::invalid_argument);
    ZoneMath full(shape, graphs, fields);
    EXPECT_THROW(full.bind_interval({1.}, {0.}, {1.}, {1.}, true), std::invalid_argument);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<std::vector<double>> bad{{}, {0.}, {-.2}, {nan}, {.1, .3}};
    for (const auto& prefix : bad)
    {
        shape.band_weights[0] = prefix;
        EXPECT_THROW(ZoneMath(shape, graphs, fields), std::invalid_argument);
    }
    shape.band_weights = {{.3}, {.4}};
    EXPECT_THROW(ZoneMath(shape, graphs, fields), std::invalid_argument);
}

TEST(ZoneMath, ScalarFixedFrameReturnsPhysicalColumnsEnergyAndDensity)
{
    // Two one-orbital atoms. The two off-diagonal pairs cross opposite cell faces.
    const std::vector<int> records{4,4,
        0,0,1,1,1, 0,0,  0,0,0,  0,1,1,1,1, 0,1, 1,0,0,
        1,0,1,1,1, 1,0, -1,0,0,  1,1,1,1,1, 1,1, 0,0,0};
    const ZoneMap map(2, records, 0, module_rt::ZoneBasis::Scalar);
    const module_rt::ZoneGeometry graphs{map, map, map, map, map};
    module_rt::ZonePhases fields{{1,0,0}, {0,1,0}, {0,0,1}, 2, {.21,-.16,0}, {.36,.10,0}};
    const module_rt::FixedSewingStep step{
        {std::polar(1.,-.12), std::polar(1.,-.20)},
        {std::polar(1.,-.038), std::polar(1.,.246)},
        {std::polar(1.,.122), std::polar(1.,.534)}, {.08,-.13}, {-.09,.17}};
    fields.frame = std::make_shared<const module_rt::FixedSewingStep>(step);
    const module_rt::ZoneDimensions shape{2, 1, 0, .37, {{.17,0,0}}, {1.25}};
    const ZoneBlocks h{.32, {.13,.07}, {.13,-.07}, -.27};
    const ZoneBlocks s{1.12, .11, .11, .91};
    const ZoneBlocks old_h{-.19, {-.08,.05}, {-.08,-.05}, .43};
    const ZoneBlocks old_s{.94, -.06, -.06, 1.16};
    const ZoneBlocks prev{{.72,.23}, {-.16,.54}};
    const module_rt::ZoneOperators op{h, s, old_h, old_s};
    module_rt::ZoneMath math(shape, graphs, fields);
    module_rt::ZoneTrial trial;
    math.propose(op, prev, trial);
    ASSERT_EQ(trial.coefficients.size(), 2u);
    ASSERT_EQ(trial.energies.size(), 1u);
    ASSERT_EQ(trial.pauli.size(), 4u);

    module_rt::ZoneTrial representative;
    representative.pauli.assign(4, 42.0);
    math.propose_representatives(op, prev, representative);
    EXPECT_TRUE(representative.pauli.empty());
    EXPECT_EQ(representative.coefficients, trial.coefficients);
    EXPECT_EQ(representative.energies, trial.energies);

    // Independent row-major CN solve. Both generators use A_stage, with distinct S*V.
    const double k = 2 * std::acos(-1.) * shape.points[0].x;
    const double stage = k + fields.lat0 * fields.stage.x;
    const double arrival = k + fields.lat0 * fields.arrival.x;
    const ZoneScalar alpha(0, shape.dt_au / 8);
    ZoneBlocks a(4);
    ZoneBlocks rhs(2);
    ZoneBlocks phase(4);
    for (int p = 0; p < 4; ++p)
    {
        const int i = p / 2;
        const int j = p % 2;
        const int r = j - i;
        const double angle = r * stage;
        const double end_angle = r * arrival;
        phase[p] = std::polar(1., end_angle);
        const auto& d = step.propagation_phases;
        const ZoneScalar f = std::polar(1., angle) * std::conj(d[i]) * d[j];
        const ZoneScalar mid = .5 * f * (s[p] + old_s[p]);
        const ZoneScalar now = h[p] - s[p] * step.connection_ry[j];
        const ZoneScalar old = old_h[p] - old_s[p] * step.history_connection_ry[j];
        const ZoneScalar term = alpha * f * (now + old);
        a[p] = mid + term;
        rhs[i] += (mid - term) * std::conj(step.initial_phases[j]) * prev[j];
    }
    const ZoneScalar det = a[0] * a[3] - a[1] * a[2];
    ZoneBlocks c{(a[3] * rhs[0] - a[1] * rhs[1]) / det, (a[0] * rhs[1] - a[2] * rhs[0]) / det};
    // One occupied band. Normalizing D_end Y in physical S equals using D_end^dag S D_end on Y.
    c[0] *= step.endpoint_phases[0];
    c[1] *= step.endpoint_phases[1];
    double norm = 0;
    double energy = 0;
    ZoneBlocks rho(4);
    for (int p = 0; p < 4; ++p)
    {
        rho[p] = phase[p] * std::conj(c[p / 2]) * c[p % 2];
        norm += std::real(rho[p] * s[p]);
        energy += std::real(rho[p] * h[p]); // Physical endpoint H has no connection.
    }
    ASSERT_GT(norm, 0.);
    EXPECT_NEAR(trial.energies[0], energy / norm, 1.e-12);
    for (int i = 0; i < 2; ++i)
    {
        EXPECT_LE(std::abs(trial.coefficients[i] - c[i] / std::sqrt(norm)), 1.e-12);
    }
    for (int p = 0; p < 4; ++p)
    {
        EXPECT_NEAR(trial.pauli[p], shape.weights[0] * rho[p].real() / norm, 1.e-12);
    }
}

static void check_interval(module_rt::ZoneBasis kind)
{
    const std::vector<int> one = {4,1, 0,0,2,2,1, 0,1,0,1, 0,0,0};
    const std::vector<int> three = {12,1, 0,0,2,2,3, 0,1,0,1, 0,0,0, -1,1,0, 1,-1,0};
    const ZoneMap history(2, one, 0, kind);
    const ZoneMap live(2, three, 0, kind);
    ZoneBlocks s;
    live.unpack({1,0,0,1, .005,0,0,.005, .005,0,0,.005}, s);
    ASSERT_EQ(live.pairs()[0].images[1].x, 0);
    ASSERT_EQ(s[4], ZoneScalar(1));
    const ZoneBlocks old_s{1.1,0,0,1.1};
    const ZoneBlocks old_h{.1,{.3,.2},{-.2,.1},.4};
    ZoneBlocks h;
    live.unpack({.13,{.02,.04},{.02,-.01},-.2, .08,.12,.13,.04, .01,.04,.02,.09}, h);
    const module_rt::ZoneOperators op{h,s,old_h,old_s};
    const module_rt::ZoneGeometry graphs{live,live,history,history,live};
    const module_rt::ZonePhases fields{{1,.2,0},{0,1,0},{0,0,1},2,{.13,-.02,0},{.17,.01,0}};
    const int nk = 17;
    module_rt::ZoneDimensions size{2,1,10,0.2,{},{}};
    ZoneBlocks previous;
    for (int i = 0; i < nk; ++i)
    {
        size.points.emplace_back(.03*i, 0, 0);
        size.weights.push_back(1.0/nk);
        previous.emplace_back(.5,.01*i);
        previous.emplace_back(.02*i,.2);
    }
    module_rt::ZoneMath base(size, graphs, fields);
    module_rt::ZoneTrial ref;
    module_rt::ZoneTrial out;
    for (bool fixed : {false, true})
    {
        module_rt::ZoneMath candidate(size, graphs, fields);
        EXPECT_THROW(candidate.propose_interval(h, out), std::logic_error);
        candidate.bind_interval(s, old_h, old_s, previous, fixed);
        EXPECT_EQ(candidate.interval_elements(), std::size_t(nk) * (fixed ? 8 : 6));
        if (kind == module_rt::ZoneBasis::Spinor) { EXPECT_EQ(candidate.scalar_metrics(), 2 * nk); }
        else { EXPECT_TRUE(candidate.direct_scalar()); }
        EXPECT_THROW(candidate.bind_interval(s, old_h, old_s, previous, fixed), std::invalid_argument);
        for (double change : {0.0, .21, -.06, 0.0})
        {
            h[4] = .13 + change;
            base.propose(op, previous, ref);
            candidate.propose_interval(h, out);
            for (std::size_t i = 0; i < ref.coefficients.size(); ++i)
            {
                EXPECT_LE(std::abs(out.coefficients[i] - ref.coefficients[i]), 1.e-12);
            }
            for (int i = 0; i < nk; ++i)
            {
                EXPECT_NEAR(out.energies[i], ref.energies[i], 1.e-12);
            }
            for (std::size_t i = 0; i < ref.pauli.size(); ++i)
            {
                EXPECT_NEAR(out.pauli[i], ref.pauli[i], 1.e-12);
            }
        }
    }
}

TEST(ZoneMath, ResponseUsesPhysicalSubsetAndLeavesNextFullMapIntact)
{
    using namespace module_rt;
    // The subset is defined on a shifted 6^3 grid. Test a nonzero
    // global offset, a short tail and an owner with no sampled points.
    std::vector<zone_sampling::WeightedPoint> points;
    const int nk = 216;
    for (int i = 0; i < nk; ++i)
    {
        points.push_back({{(i % 6 + .5) / 6, ((i / 6) % 6 + .5) / 6, (i / 36 + .5) / 6, 1.0 / nk}});
    }
    const auto sample = zone_sampling::select_points(points);
    ASSERT_EQ(sample.indices.size(), 36u);
    const std::vector<int> records = {12,1, 0,0,2,2,3, 0,1,0,1, 0,0,0, -1,1,0, 1,-1,0};
    const ZoneMap map(2, records, 0, ZoneBasis::Spinor);
    const ZoneGeometry graphs{map, map, map, map, map};
    const ZonePhases fields{{1,0,0}, {0,1,0}, {0,0,1}, 2, {.13,-.02,0}, {.17,.01,0}};
    ZoneBlocks s;
    ZoneBlocks h;
    map.unpack({1,0,0,1, .005,0,0,.005, .005,0,0,.005}, s);
    map.unpack({.15,{.02,.04},{.02,-.04},-.2, .08,.12,.13,.04, .08,.13,.12,.04}, h);
    auto changed = h;
    changed[4] += .043;
    changed[7] -= .028;
    for (int length : {1, 17, 214})
    {
        ZoneDimensions all{2,1,1,.1,{},{}};
        ZoneDimensions subset{2,1,0,.1,{},{}};
        ZoneBlocks full_left;
        ZoneBlocks sampled_left;
        const auto local = sample.local(1, length);
        if (length == 1) { ASSERT_TRUE(local.empty()); }
        for (int i = 0; i < length; ++i)
        {
            const auto& p = points[i + 1];
            all.points.emplace_back(p[0],p[1],p[2]);
            all.weights.push_back(p[3]);
            full_left.emplace_back(.55,.002*i);
            full_left.emplace_back(.003*i,.2);
            if (std::binary_search(local.begin(), local.end(), i))
            {
                subset.points.push_back(all.points.back());
                subset.weights.push_back(p[3] * sample.stride);
                sampled_left.insert(sampled_left.end(), full_left.end() - 2, full_left.end());
            }
        }
        ZoneMath trial(all, graphs, fields, true, false);
        trial.bind_interval(s, h, s, full_left, true);
        ZoneTrial anchor;
        ZoneTrial after;
        ZoneTrial exact;
        trial.propose_interval(h, anchor);
        std::vector<double> delta;
        trial.probe(changed, anchor.coefficients, sample, delta);
        if (local.empty())
        {
            for (const auto value : delta) { EXPECT_EQ(value, 0.0); }
        }
        else
        {
            ZoneMath sampled(subset, graphs, fields);
            ZoneTrial first;
            ZoneTrial second;
            sampled.propose({h, s, h, s}, sampled_left, first);
            sampled.propose({changed, s, h, s}, sampled_left, second);
            ASSERT_EQ(delta.size(), first.pauli.size());
            for (std::size_t j = 0; j < delta.size(); ++j)
            {
                EXPECT_NEAR(delta[j], second.pauli[j] - first.pauli[j], 1.e-12);
            }
        }
        trial.propose_interval(changed, after);
        ZoneMath reference(all, graphs, fields);
        reference.propose({changed, s, h, s}, full_left, exact);
        ASSERT_EQ(after.pauli.size(), exact.pauli.size());
        for (std::size_t j = 0; j < after.pauli.size(); ++j)
        {
            EXPECT_NEAR(after.pauli[j], exact.pauli[j], 1.e-12);
        }
    }
}

TEST(ZoneMath, IntervalReusesLeftAndMetricsAcrossChangedTrials)
{
    check_interval(module_rt::ZoneBasis::Spinor);
}

TEST(ZoneMath, ScalarIntervalMatchesComplexDensityThroughTailAndNewTrials)
{
    check_interval(module_rt::ZoneBasis::Scalar);
}

TEST(ZoneMath, FixedRightBeforeLowdinWithSpinDependentMetric)
{
    module_rt::DenseKWorkspace work(2,1);
    const ZoneBlocks c{{.1,.3},{.2,.7}};
    const ZoneBlocks s{1.1,{0,.01},{0,-.01},1.2};
    const ZoneBlocks end{1.3,.01,.01,1.4};
    const ZoneBlocks old{.9,0,0,.9};
    const ZoneBlocks h0{.1,{.2,.3},{.3,.2},-.1};
    const ZoneBlocks h1{-.4,{.03,-.15},{.01,-.07},.1};
    std::copy(s.begin(), s.end(), work.input.begin() + 4);
    std::copy(end.begin(), end.end(), work.input.begin() + 12);
    std::copy(h0.begin(), h0.end(), work.input.begin() + 16);
    std::copy(old.begin(), old.end(), work.input.begin() + 20);
    module_rt::DenseInterval op;
    work.prepare_interval(c.data(), true, op);
    EXPECT_EQ(op.midpoint.size(), 4u);
    EXPECT_EQ(op.arrival.size(), 4u);
    const double dt = .38;
    const ZoneScalar alpha(0,dt/8);
    auto residual = [&]() {
        std::copy(h1.begin(), h1.end(), work.input.begin());
        std::copy(h1.begin(), h1.end(), work.input.begin() + 8);
        double e = 0;
        work.propagate_interval(dt, &e, c.data(), op);
        double error = 0;
        for (int i = 0; i < 2; ++i)
        {
            ZoneScalar delta = 0;
            for (int j = 0; j < 2; ++j)
            {
                const int p = i + 2*j;
                const ZoneScalar m = .5*(s[p]+old[p]);
                const ZoneScalar t = alpha*(h0[p]+h1[p]);
                delta += (m+t)*work.rhs[j] - (m-t)*c[j];
            }
            error = std::max(error,std::abs(delta));
        }
        return error;
    };
    EXPECT_LT(residual(), 1.e-13);
    op.right[0] *= 1.5;
    EXPECT_GT(residual(), 1.e-3);
}

TEST(ZoneMath, DifferentLeftMetricPauliSignAndTileTail)
{
    const std::vector<int> one = {4,1, 0,0,2,2,1, 0,1,0,1, 0,0,0};
    const std::vector<int> two = {8,1, 0,0,2,2,2, 0,1,0,1, 0,0,0, 1,0,0};
    const ZoneMap history(2, one, 0);
    const ZoneMap live(2, two, 0);
    const ZoneBlocks s{1,0,0,1};
    const ZoneBlocks old_s{2,0,0,2};
    const ZoneBlocks old_h{4,0,0,4};
    const ZoneBlocks h(8);
    const module_rt::ZoneOperators op{h, s, old_h, old_s};
    const module_rt::ZoneGeometry graphs{live, history, history, history, live};
    const module_rt::ZoneVector zero(0,0,0);
    const double pi = std::acos(-1.0);
    const module_rt::ZonePhases fields{{1,0,0},{0,1,0},{0,0,1},1,zero,{pi,0,0}};
    const int nk = 17;
    module_rt::ZoneDimensions size{2,1,0,0.2,{},{}};
    ZoneBlocks previous;
    for (int k = 0; k < nk; ++k)
    {
        size.points.push_back(zero);
        size.weights.push_back(1.0 / nk);
        previous.emplace_back(0.5);
        previous.emplace_back(0.0,0.5);
    }
    module_rt::ZoneMath math(size, graphs, fields);
    module_rt::ZoneTrial out;
    math.propose(op, previous, out);
    const ZoneScalar phase = ZoneScalar(1.5, -0.1) / ZoneScalar(1.5, 0.1);
    const double r = std::sqrt(0.5);
    ASSERT_EQ(out.coefficients.size(), 2 * nk);
    for (int k = 0; k < nk; ++k)
    {
        EXPECT_NEAR(std::abs(out.coefficients[2*k] - r * phase), 0.0, 1e-13);
        EXPECT_NEAR(std::abs(out.coefficients[2*k+1] - ZoneScalar(0,r) * phase), 0.0, 1e-13);
        EXPECT_NEAR(out.energies[k], 0.0, 1e-13);
    }
    const double expected[] = {1,0,1,0,-1,0,-1,0};
    ASSERT_EQ(out.pauli.size(), 8u);
    for (int j = 0; j < 8; ++j)
    {
        EXPECT_NEAR(out.pauli[j], expected[j], 1e-13);
    }
    EXPECT_THROW(math.propose(op, {}, out), std::invalid_argument);
}
#endif

#ifdef __MPI
TEST(ZoneWave, ReuseColumnBufferOverwritesEveryOwnerIncludingEmptyTails)
{
    int rank = 0;
    int count = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, count, rank);
    std::vector<int> workspace(2 * count, -3);
    for (const int samples : {count, 1, 0, count})
    {
        const std::vector<int> local(rank < samples ? 2 : 0, samples * count + rank);
        Parallel_Reduce::allgather_into(local, MPI_COMM_WORLD, workspace);
        ASSERT_EQ(2 * samples, workspace.size());
        for (int i = 0; i < 2 * samples; ++i)
        {
            EXPECT_EQ(samples * count + i / 2, workspace[i]);
        }
    }
    EXPECT_THROW(Parallel_Reduce::allgather_into(workspace, MPI_COMM_WORLD, workspace), std::overflow_error);
}

TEST(ZoneWave, OccupiedOnlyReorderedBlacsAndEmptyKOwner)
{
    int rank = 0;
    int size = 0;
    Cblacs_pinfo(&rank, &size);
    int context = 0;
    Cblacs_get(-1, 0, &context);
    std::vector<int> order(size);
    for (int i = 0; i < size; ++i)
    {
        order[i] = size - 1 - i;
    }
    Cblacs_gridmap(&context, order.data(), 1, 1, size);
    {
        const int n = std::max(size, 8);
        const int nk = 3;
        Parallel_Orbitals ao;
        ao.set(n, n, 1, context);
        ao.nbands = n;
        ao.ncol_bands = ao.ncol;
        ao.nrow_bands = ao.nrow;
        ao.nloc_wfc = ao.nloc;
        ao.nloc_Eij = ao.nloc;
        ao.set_desc_wfc_Eij(n, n, ao.nrow);
        const std::vector<int> ngk(nk,ao.nrow);
        module_rt::ZoneWave::Wave psi(nk,ao.ncol,ao.nrow,ngk,true);
        for (int k = 0; k < nk; ++k)
        {
            psi.fix_k(k);
            for (int j = 0; j < ao.ncol; ++j)
            {
                for (int i = 0; i < n; ++i)
                {
                    psi.get_pointer()[j*n+i] = ZoneScalar(10*k + i, ao.local2global_col(j));
                }
            }
        }
        const auto bias = psi.get_psi_bias();
        module_rt::ZoneWave::Map plan;
        module_rt::ZoneWave first(ao, nk, n, 2, 0, nk, &plan);
        EXPECT_FALSE(first.reused_map());
        module_rt::ZoneWave exchange(ao, nk, n, 2, 0, nk, &plan);
        EXPECT_TRUE(exchange.reused_map());
        const ZoneBlocks initial_columns = first.gather(psi);
        EXPECT_EQ(initial_columns, exchange.gather(psi));
        module_rt::ZoneWave changed(ao, nk, n, 1, 0, nk, &plan);
        EXPECT_FALSE(changed.reused_map());
        ZoneBlocks owned = exchange.gather(psi);
        ZoneBlocks staging(4 * nk * n + 2, ZoneScalar(std::numeric_limits<double>::quiet_NaN(), 1.0));
        const auto* retained = staging.data();
        EXPECT_EQ(owned, exchange.gather(psi, &staging));
        EXPECT_EQ(retained, staging.data());
        staging.resize(1);
        EXPECT_EQ(owned, exchange.gather(psi, &staging));
        EXPECT_EQ(1u, staging.size());
        ASSERT_EQ(owned.size(), std::size_t(exchange.count()) * 2 * n);
        for (int k = 0; k < exchange.count(); ++k)
        {
            const int global = exchange.first() + k;
            for (int j = 0; j < 2; ++j)
            {
                for (int i = 0; i < n; ++i)
                {
                    const ZoneScalar ref(10 * global + i, j);
                    EXPECT_EQ(owned[(2*k+j)*n+i], ref);
                }
            }
        }
        EXPECT_NEAR(exchange.return_columns(owned, psi, true), 0.0, 1e-14);
        for (auto& x : owned)
        {
            x += 0.125;
        }
        EXPECT_NEAR(exchange.return_columns(owned, psi, true), 0.125, 1e-14);
        ZoneBlocks full(nk * 2 * n);
        for (int k = 0; k < nk; ++k)
        {
            for (int b = 0; b < 2; ++b)
            {
                for (int i = 0; i < n; ++i) { full[(k * 2 + b) * n + i] = ZoneScalar(10*k + i + 0.125, b); }
            }
        }
        exchange.return_shared(full, psi);
        EXPECT_EQ(psi.get_psi_bias(), bias);
        EXPECT_NEAR(exchange.return_columns(owned, psi, true), 0.0, 1e-14);
        exchange.return_columns(owned, psi, false);
        EXPECT_EQ(psi.get_psi_bias(), bias);
        for (int k = 0; k < nk; ++k)
        {
            psi.fix_k(k);
            for (int j = 0; j < ao.ncol; ++j)
            {
                const int band = ao.local2global_col(j);
                const double increment = band < 2 ? 0.125 : 0.0;
                for (int i = 0; i < n; ++i)
                {
                    const ZoneScalar ref(10*k+i+increment,band);
                    EXPECT_EQ(psi.get_pointer()[j*n+i], ref);
                }
            }
        }
        // Update just the last k in the combined list as a second channel.
        // Ranks without a local k still join the column exchange.
        module_rt::ZoneWave down(ao, 1, n, 1, nk - 1, nk);
        ZoneBlocks tail = down.gather(psi);
        for (auto& x : tail)
        {
            x += 0.25;
        }
        ZoneBlocks down_columns(n);
        for (int i = 0; i < n; ++i) { down_columns[i] = ZoneScalar(10*(nk-1) + i + 0.375, 0); }
        down.return_shared(down_columns, psi);
        EXPECT_NEAR(down.return_columns(tail, psi, true), 0.0, 1e-14);
        down.return_columns(tail, psi, false);
        EXPECT_EQ(psi.get_psi_bias(), bias);
        for (int k = 0; k < nk; ++k)
        {
            psi.fix_k(k);
            for (int j = 0; j < ao.ncol; ++j)
            {
                const int band = ao.local2global_col(j);
                const double extra = (band < 2 ? .125 : 0.) + (k == nk - 1 && band == 0 ? .25 : 0.);
                for (int i = 0; i < n; ++i)
                {
                    EXPECT_EQ(psi.get_pointer()[j*n+i], ZoneScalar(10*k+i+extra, band));
                }
            }
        }
        // A padded column may be owned by a different BLACS rank. Its
        // communication slot must never overwrite the frozen empty band.
        ModuleBase::matrix weights(nk, n);
        weights.zero_out();
        for (int k = 0; k < nk; ++k) { weights(k, 0) = 0.5; }
        if (size > 1)
        {
            weights(1, 1) = rank ? 1.e-18 : 2.e-18;
            EXPECT_THROW(exchange.limit_returns({1, 2, 1}, weights), std::invalid_argument);
        }
        weights(1, 1) = 1.e-18;
        exchange.limit_returns({1, 2, 1}, weights);
        std::fill(owned.begin(), owned.end(), ZoneScalar(7, 1));
        exchange.return_columns(owned, psi, false);
        EXPECT_NEAR(exchange.return_columns(owned, psi, true), 0.0, 1.e-14);
        std::fill(full.begin(), full.end(), ZoneScalar(8, 1));
        exchange.return_shared(full, psi);
        for (int k = 0; k < nk; ++k)
        {
            psi.fix_k(k);
            for (int j = 0; j < ao.ncol; ++j)
            {
                const int band = ao.local2global_col(j);
                for (int i = 0; i < n; ++i)
                {
                    const auto frozen = ZoneScalar(10*k+i+(band == 1 ? 0.125 : 0.0), band);
                    EXPECT_EQ(psi.get_pointer()[j*n+i], weights(k, band) > 0 ? ZoneScalar(8, 1) : frozen);
                }
            }
        }
    }
    Cblacs_gridexit(context);
}

TEST(ZoneMath, SpinorComplexDensityExtractMatchesConjugateFirstConvention)
{
    // Two ranks split the 4x4 spinor block (atom 0 has 2 spinors, atom 1 has 2 spinors).
    const std::vector<int> records{
        8, 2,
        0, 0, 2, 2, 1, 0, 1, 0, 1, 0, 0, 0,
        0, 1, 2, 2, 1, 0, 1, 2, 3, 1, 0, 0,
        8, 2,
        1, 0, 2, 2, 1, 2, 3, 0, 1, -1, 0, 0,
        1, 1, 2, 2, 1, 2, 3, 2, 3, 0, 0, 0
    };
    const ZoneMap map0(4, records, 0, module_rt::ZoneBasis::Spinor);
    const ZoneMap map1(4, records, 1, module_rt::ZoneBasis::Spinor);
    const module_rt::ZoneGeometry graphs{map0, map0, map0, map0, map0};
    const module_rt::ZoneVector arrival(0.17, 0.0, 0.0);
    const module_rt::ZonePhases fields{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 2.0, arrival, arrival};
    const module_rt::ZoneDimensions shape{4, 1, 0, 0.1, {{0.25, 0.0, 0.0}}, {1.0}};
    ZoneBlocks overlap(16, ZoneScalar(0.0, 0.0));
    overlap[0] = overlap[3] = overlap[12] = overlap[15] = ZoneScalar(1.0, 0.0);
    const ZoneBlocks zero_h(16, ZoneScalar(0.0, 0.0));
    const ZoneBlocks left{
        ZoneScalar(0.5, 0.1), ZoneScalar(-0.2, 0.4),
        ZoneScalar(0.3, -0.5), ZoneScalar(0.4, 0.2)
    };
    double norm = 0.0;
    for (const auto& c : left) { norm += std::norm(c); }
    ZoneBlocks unit_left = left;
    for (auto& c : unit_left) { c /= std::sqrt(norm); }
    const module_rt::ZoneOperators op{zero_h, overlap, zero_h, overlap};
    module_rt::ZoneMath math(shape, graphs, fields);
    module_rt::ZoneTrial trial;
    trial.keep_density = true;
    math.propose(op, unit_left, trial);
    ASSERT_EQ(trial.density.size(), 16u);

    std::vector<ZoneScalar> local0;
    std::vector<ZoneScalar> local1;
    map0.extract_complex(trial.density, local0);
    map1.extract_complex(trial.density, local1);
    ASSERT_EQ(local0.size(), 8u);
    ASSERT_EQ(local1.size(), 8u);
    EXPECT_THROW(map0.extract_complex(ZoneBlocks(4), local0), std::invalid_argument);

    const double two_pi = 2.0 * std::acos(-1.0);
    const ZoneScalar phase_p1 = std::polar(1.0, 0.25 * two_pi + 0.17 * 2.0);
    const ZoneScalar phase_m1 = std::conj(phase_p1);
    // Block (0,0) at R=(0,0,0): local0[0..3]
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            const ZoneScalar expected = std::conj(unit_left[i]) * unit_left[j];
            EXPECT_NEAR(std::abs(local0[i * 2 + j] - expected), 0.0, 1.e-13);
        }
    }
    // Block (0,1) at R=(1,0,0): local0[4..7]
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            const ZoneScalar expected = phase_p1 * std::conj(unit_left[i]) * unit_left[2 + j];
            EXPECT_NEAR(std::abs(local0[4 + i * 2 + j] - expected), 0.0, 1.e-13);
        }
    }
    // Block (1,0) at R=(-1,0,0): local1[0..3]
    for (int i = 0; i < 2; ++i)
    {
        for (int j = 0; j < 2; ++j)
        {
            const ZoneScalar expected = phase_m1 * std::conj(unit_left[2 + i]) * unit_left[j];
            EXPECT_NEAR(std::abs(local1[i * 2 + j] - expected), 0.0, 1.e-13);
        }
    }
}
#endif
} // namespace

#ifdef __MPI
int main(int argc, char** argv)
{
    int process_count = 0;
    int threads_per_process = 0;
    int rank = 0;
    Parallel_Global::read_pal_param(argc,argv,process_count,threads_per_process,rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc,argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
#endif
