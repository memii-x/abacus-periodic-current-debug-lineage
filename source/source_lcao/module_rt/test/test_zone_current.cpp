#include "source_lcao/module_rt/zone_current.h"
#ifdef __MPI
#include "source_lcao/module_rt/accepted.h"
#include "source_lcao/module_rt/route.h"
#endif

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

#if 1 // Run the same oracle with both integer interfaces
namespace
{
using module_rt::CurrentFrame;
using module_rt::ZonePair;
using module_rt::ZoneVector;

CurrentFrame spinor()
{
    CurrentFrame frame;
    frame.n = 2;
    frame.bands = 2;
    frame.lat0 = 1.6;
    frame.field = ZoneVector(.03, -.05, .07);
    frame.lattice = {{ZoneVector(1, .1, .2), ZoneVector(.3, 1, 0), ZoneVector(0, .4, .9)}};
    const ZonePair full{0, 0, 2, 2, 0, {{0, 0, 0}, {-1, 2, 0}}};
    const ZonePair image{0, 0, 2, 2, 0, {{-1, 2, 0}}};
    frame.banks[0].pairs = {full};
    frame.banks[0].values = {.7, {.3, -.4}, {0, .2}, -.9, .1, {0, .4}, {.07, -.2}, -.2};
    frame.banks[1].pairs = {full};
    frame.banks[1].values = {1.1, {0, .02}, {0, -.02}, 1.3, .004, 0., 0., .01};
    for (int d = 1; d <= 3; ++d)
    {
        frame.banks[1 + d].pairs = {image};
        frame.banks[1 + d].values = {.06 * d, .08 * d, .01 * d, -.1 * d};
    }
    for (int k = 0; k < 13; ++k)
    {
        frame.points.emplace_back(.07 * k, .19, 0);
        frame.coefficients.insert(frame.coefficients.end(), {{0, .3}, {.2, -.7}, .41, {0, .05}});
        frame.weights.insert(frame.weights.end(), {.2, .04});
    }
    return frame;
}

#ifdef __MPI
TEST(ZoneCurrent, EmptyOwnerCanTransferOnlyAnIntactAcceptedEndpoint)
{
    ac::Result hand;
    module_rt::zone_sampling::Policy plan;
    plan.handoff = module_rt::zone_sampling::Handoff::Fast;
    plan.read_current = true;
    hand.start(1, plan, false);
    hand.accept();
    hand.source = 7;
    hand.q = 11;
    hand.bands = 2;
    hand.h.values = {1.0};
    hand.s.values = {1.0};
    // One k on two ranks. The first owner has zero columns in both modes.
    for (const bool deferred : {false, true})
    {
        hand.deferred = deferred;
        EXPECT_TRUE(hand.current_ready(7, 11, 1, 2));
    }
    EXPECT_FALSE(hand.current_ready(6, 11, 1, 2));
    EXPECT_FALSE(hand.current_ready(7, 12, 1, 2));
    hand.count = 1;
    EXPECT_FALSE(hand.current_ready(7, 11, 1, 2));
    hand.c.resize(4);
    EXPECT_TRUE(hand.current_ready(7, 11, 1, 2));
    hand.count = 0;
    EXPECT_FALSE(hand.current_ready(7, 11, 1, 2));
    hand.c.clear();
    hand.s.values.clear();
    EXPECT_FALSE(hand.current_ready(7, 11, 1, 2));
    hand.s.values = {1.0};
    module_rt::CurrentFrame frame;
    hand.return_current(frame);
    EXPECT_THROW(hand.return_current(frame), std::logic_error);
    EXPECT_FALSE(hand.current_ready(7, 11, 1, 2));
}

TEST(ZoneCurrent, OperatorCallbacksBorrowOnlyTheBoundSolver)
{
    ac::Result first;
    ac::Result second;
    module_rt::zone_sampling::Policy plan;
    plan.handoff = module_rt::zone_sampling::Handoff::Fast;
    first.start(7, plan, false);
    second.start(12, plan, false);
    EXPECT_EQ(nullptr, ac::OperatorScope::current());
    {
        ac::OperatorScope outer(first);
        EXPECT_EQ(&first, ac::OperatorScope::current());
        try
        {
            ac::OperatorScope inner(second);
            EXPECT_EQ(&second, ac::OperatorScope::current());
            throw std::runtime_error("unwind");
        }
        catch (const std::runtime_error&) {}
        EXPECT_EQ(&first, ac::OperatorScope::current());
    }
    EXPECT_EQ(nullptr, ac::OperatorScope::current());
}

TEST(ZoneCurrent, EndpointOwnerCommitsWithOrWithoutAReader)
{
    for (bool current : {false, true})
    {
        module_rt::zone_sampling::Policy plan;
        plan.handoff = module_rt::zone_sampling::Handoff::Fast;
        plan.read_current = current;
        ac::Result hand;
        hand.begin(11);
        hand.start(11, plan, true);
        hand.source = 7;
        hand.c = {3.0};
        hand.s.values = {4.0};
        hand.h.values = {5.0};
        const auto* data = hand.c.data();
        hand.accept();
        if (current)
        {
            EXPECT_THROW(hand.commit(MPI_COMM_WORLD), std::runtime_error);
            module_rt::CurrentFrame frame;
            frame.coefficients = std::move(hand.c);
            frame.banks[0] = std::move(hand.h);
            frame.banks[1] = std::move(hand.s);
            hand.return_current(frame);
        }
        EXPECT_FALSE(hand.saved);
        hand.commit(MPI_COMM_WORLD);
        EXPECT_TRUE(hand.saved);
        EXPECT_EQ(hand.prev_source, 7u);
        EXPECT_EQ(hand.prev_step, 11);
        EXPECT_EQ(data, hand.left_c.data());
        EXPECT_EQ(hand.left_h.at(0), module_rt::ZoneScalar(5.0));
        EXPECT_EQ(hand.left_s.at(0), module_rt::ZoneScalar(4.0));
        EXPECT_THROW(hand.commit(MPI_COMM_WORLD), std::runtime_error);
    }
}

TEST(ZoneCurrent, PhysicalSliceOutlivesTheObserverButNotASkippedStep)
{
    for (bool current : {false, true})
    {
        module_rt::zone_sampling::Policy plan;
        plan.handoff = module_rt::zone_sampling::Handoff::Fast;
        plan.read_current = current;
        ac::Result hand;
        hand.begin(11);
        hand.start(11, plan, false);
        hand.columns[0].step = 11;
        hand.c = {3.0};
        hand.h.values = {4.0};
        hand.s.values = {5.0};
        const auto* data = hand.c.data();
        hand.accept();
        hand.publish_source(7);
        if (current)
        {
            module_rt::CurrentFrame frame;
            frame.coefficients = std::move(hand.c);
            frame.banks[0] = std::move(hand.h);
            frame.banks[1] = std::move(hand.s);
            hand.return_current(frame);
        }
        hand.commit(MPI_COMM_WORLD);
        hand.change_geometry();
        hand.start(12, plan, false);
        EXPECT_EQ(data, hand.columns[0].values.data());
        EXPECT_EQ(7u, hand.columns[0].source);
        EXPECT_EQ(hand.previous_h.values.at(0), module_rt::ZoneScalar(4.0));
        EXPECT_EQ(hand.previous_s.values.at(0), module_rt::ZoneScalar(5.0));
        EXPECT_FALSE(hand.saved);
        hand.start(13, plan, false);
        EXPECT_TRUE(hand.columns[0].values.empty());
    }
}

TEST(ZoneCurrent, IonicBoundaryCarriesOnlyConsecutiveColumns)
{
    ac::Result hand;
    module_rt::zone_sampling::Policy plan;
    hand.columns[0].step = 3;
    hand.columns[0].values = {2.0};
    hand.columns[0].source = 17;
    hand.previous_h.values = {1.0};
    hand.begin(4);
    hand.start(4, plan, false);
    EXPECT_EQ(17u, hand.columns[0].source);
    EXPECT_EQ(1u, hand.columns[0].values.size());
    EXPECT_TRUE(hand.previous_h.values.empty());
    hand.clear_columns();
    EXPECT_TRUE(hand.columns[0].values.empty());
    hand.columns[0].step = 4;
    hand.columns[0].values = {3.0};
    hand.begin(6);
    hand.start(6, plan, false);
    EXPECT_TRUE(hand.columns[0].values.empty());
}

TEST(ZoneCurrent, AcceptedArtifactsEnforceVersionFreshnessAndSingleBorrow)
{
    ac::Result hand;
    module_rt::zone_sampling::Policy off_plan;
    hand.start(1, off_plan, false);
    {
        ac::OperatorScope scope(hand);
        ac::OperatorScope::record_pauli_call();
        ac::OperatorScope::record_pauli_call();
    }
    EXPECT_EQ(hand.counters.pauli_calls, 2u);

    hand.artifacts.publish(1, 10, true, false, true);
    EXPECT_TRUE(hand.artifacts.psi_matches(1, 10, true));
    EXPECT_FALSE(hand.artifacts.psi_matches(1, 9, true));
    EXPECT_FALSE(hand.artifacts.psi_matches(2, 10, true));
    EXPECT_FALSE(hand.artifacts.psi_matches(1, 0, true));
    EXPECT_TRUE(hand.artifacts.psi_matches(1, 0, false));
    EXPECT_FALSE(hand.artifacts.dmk_matches(1, 10, true));

    hand.artifacts.publish(1, 10, true, true, true);
    EXPECT_TRUE(hand.artifacts.dmk_matches(1, 10, true));

    // Counters and last accepted artifacts survive interval/geometry transitions,
    // while step 2 cannot read step 1's artifacts before step 2 publishes.
    hand.begin(2);
    EXPECT_EQ(hand.counters.pauli_calls, 2u);
    module_rt::zone_sampling::Policy fast_plan;
    fast_plan.handoff = module_rt::zone_sampling::Handoff::Fast;
    fast_plan.read_current = true;
    hand.start(2, fast_plan, true);
    EXPECT_FALSE(hand.artifacts.psi_matches(2, 11, true));
    EXPECT_FALSE(hand.artifacts.dmk_matches(2, 11, true));

    hand.source = 11;
    hand.c = {2.0};
    hand.h.values = {3.0};
    hand.s.values = {4.0};
    hand.accept();
    hand.mark_current_borrowed();
    EXPECT_THROW(hand.mark_current_borrowed(), std::logic_error);
    EXPECT_THROW(hand.commit(MPI_COMM_WORLD), std::runtime_error);
    module_rt::CurrentFrame frame;
    frame.coefficients = std::move(hand.c);
    frame.banks[0] = std::move(hand.h);
    frame.banks[1] = std::move(hand.s);
    hand.return_current(frame);
    EXPECT_FALSE(hand.artifacts.current_borrowed);
    EXPECT_TRUE(hand.artifacts.current_done);
    hand.commit(MPI_COMM_WORLD);
    hand.change_geometry();
    EXPECT_EQ(hand.counters.pauli_calls, 2u);
}

TEST(ZoneCurrent, AcceptedSlicesReproduceFullSpinorCurrentAcrossOwnerBoundary)
{
    int size = 0;
    int rank = 0;
    Parallel_Reduce::communicator_info(MPI_COMM_WORLD, size, rank);
    const auto all = spinor();
    module_rt::CurrentTimes timing;
    const auto reference = module_rt::dual_current(all, timing);
    for (int nk : {size - 1, size, size + 1})
    {
        if (nk < 1 || nk > static_cast<int>(all.points.size())) { continue; }
        auto slice = all;
        const int first = nk * rank / size;
        const int end = nk * (rank + 1) / size;
        slice.points.assign(all.points.begin() + first, all.points.begin() + end);
        slice.weights.assign(all.weights.begin() + 2 * first, all.weights.begin() + 2 * end);
        slice.coefficients.assign(all.coefficients.begin() + 4 * first, all.coefficients.begin() + 4 * end);
        ac::Result hand;
        module_rt::zone_sampling::Policy plan;
        plan.handoff = module_rt::zone_sampling::Handoff::Fast;
        plan.read_current = true;
        hand.start(1, plan, false);
        hand.accept();
        hand.source = 3;
        hand.q = 7;
        hand.first = first;
        hand.count = end - first;
        hand.bands = slice.bands;
        hand.h = slice.banks[0];
        hand.s = slice.banks[1];
        hand.c = slice.coefficients;
        int invalid = !hand.current_ready(3, 7, nk, slice.n);
        Parallel_Reduce::reduce_all(invalid);
        ASSERT_EQ(invalid, 0);
        const auto local = module_rt::dual_current(slice, timing);
        std::vector<double> current(3 * nk);
        for (int k = first; k < end; ++k)
        {
            for (int d = 0; d < 3; ++d)
            {
                current[3 * k + d] = local.at(k - first)[d];
            }
        }
        const int length = 3 * nk;
        Parallel_Reduce::reduce_all(current.data(), length);
        for (int i = 0; i < length; ++i) { EXPECT_NEAR(current[i], reference[i / 3][i % 3], 1.e-12); }
    }
}

TEST(ZoneCurrent, EmptyLocalGridHasNoMissingDensityIndices)
{
    Parallel_Orbitals layout;
    grid_transfer::D empty(1);
    module_rt::ZoneMap graph;
    grid_transfer::Cache cache;
    cache.geometry = &graph;
    EXPECT_NO_THROW(cache.prepare_density(empty, layout));
    EXPECT_TRUE(cache.take.empty());
}
#endif

TEST(ZoneCurrent, EmptySpinorSliceHasNoCurrentButStillChecksDimensions)
{
    auto frame = spinor();
    frame.points.clear();
    frame.weights.clear();
    frame.coefficients.clear();
    module_rt::CurrentTimes timing;
    EXPECT_TRUE(module_rt::dual_current(frame, timing).empty());
    frame.coefficients.push_back(1.0);
    EXPECT_THROW(module_rt::dual_current(frame, timing), std::invalid_argument);
}

TEST(ZoneCurrent, NonHermitianUnequalWeightsAndTail)
{
    // Independent direct 2x2 inverse, full velocity and diagonal band trace.
    const auto frame = spinor();
    module_rt::CurrentTimes timing;
    const auto values = module_rt::local_current(frame, timing);
    ASSERT_EQ(13u, values.size());
    const int index[] = {0, 1, 12};
    const double expected[][3] = {{.00242850895948414, -.0106088439088694, .00155742990517919},
                                  {.00265583698699668, -.0220397603796082, -.00216264991071426},
                                  {-.000552381815104668, .0174982880923864, .00523287371120292}};
    for (int i = 0; i < 3; ++i)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(expected[i][d], values[index[i]][d], 1.e-13);
        }
    }
}

TEST(ZoneCurrent, ScalarOverlapAndPositionsKeepSpinMixingInH)
{
    auto frame = spinor();
    frame.banks[1].values = {1.2, 0., 0., 1.2, .04, 0., 0., .04};
    for (int d = 1; d <= 3; ++d)
    {
        frame.banks[1 + d].values = {.1 * d, 0., 0., .1 * d};
    }
    module_rt::CurrentTimes timing;
    const auto small = module_rt::local_current(frame, timing);
    EXPECT_EQ(2, timing.spin);
    // Even a tiny spin mixing term must disable compression.
    frame.banks[4].values[1] = 1.e-200;
    const auto full = module_rt::local_current(frame, timing);
    EXPECT_EQ(1, timing.spin);
    for (std::size_t k = 0; k < full.size(); ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(small[k][d], full[k][d], 1.e-13);
        }
    }
}

TEST(ZoneCurrent, RejectsSingularOverlapAndIncompleteColumns)
{
    auto frame = spinor();
    module_rt::CurrentTimes timing;
    auto& s = frame.banks[1].values;
    std::fill(s.begin(), s.end(), module_rt::ZoneScalar{});
    EXPECT_THROW(module_rt::local_current(frame, timing), std::runtime_error);
    auto odd = spinor();
    odd.n = 3;
    odd.coefficients.resize(odd.points.size() * 3 * odd.bands);
    EXPECT_THROW(module_rt::local_current(odd, timing), std::invalid_argument);
    frame.coefficients.pop_back();
    EXPECT_THROW(module_rt::local_current(frame, timing), std::invalid_argument);
}

TEST(ZoneCurrent, OddScalarBasisUsesActualWeightsAndArrivalPhase)
{
    CurrentFrame frame;
    frame.n = 3;
    frame.bands = 2;
    frame.lat0 = 1.7;
    frame.field = ZoneVector(.13, -.07, .04);
    frame.lattice = {{ZoneVector(1, .2, -.3), ZoneVector(0, 1, 0), ZoneVector(0, 0, 1)}};
    const ZonePair origin{0, 0, 3, 3, 0, {{0, 0, 0}}};
    const ZonePair image{0, 0, 3, 3, 0, {{1, 0, 0}}};
    frame.banks[0].pairs = {image};
    frame.banks[0].values = {.7, 0., 0., 0., .3, 0., 0., 0., -.4};
    frame.banks[1].pairs = {origin};
    frame.banks[1].values = {1., 0., 0., 0., 1., 0., 0., 0., 1.};
    // H is a single image. With S=I and r=0, only dH/dk contributes.
    for (int i = 0; i < 33; ++i)
    {
        const double x = .015 * i;
        frame.points.emplace_back(x, 0., 0.);
        frame.coefficients.insert(frame.coefficients.end(), {1., 0., 0., 0., 0., 1.});
        frame.weights.push_back(.35);
        const double second = i % 2 ? .12 : 0.;
        frame.weights.push_back(second);
    }
    module_rt::CurrentTimes timer;
    const auto current = module_rt::scalar_current(frame, timer);
    ASSERT_EQ(frame.points.size(), current.size());
    EXPECT_EQ(1, timer.spin);
    const auto shift = frame.lat0 * frame.lattice[0];
    const double two_pi = 2.0 * std::acos(-1.0);
    for (std::size_t k = 0; k < current.size(); ++k)
    {
        const double angle = two_pi * frame.points[k].x + frame.field * shift;
        const double expectation = .7 * frame.weights[2 * k] - .4 * frame.weights[2 * k + 1];
        for (int axis = 0; axis < 3; ++axis)
        {
            const double expected = .5 * shift[axis] * std::sin(angle) * expectation;
            EXPECT_NEAR(expected, current[k][axis], 1.e-13);
        }
    }
}

TEST(ZoneCurrent, ScalarColumnContractionMatchesNonHermitianFullVelocity)
{
    const auto frame = spinor();
    module_rt::CurrentTimes timer;
    const auto reference = module_rt::local_current(frame, timer);
    const auto columns = module_rt::scalar_current(frame, timer);
    ASSERT_EQ(reference.size(), columns.size());
    for (std::size_t k = 0; k < columns.size(); ++k)
    {
        for (int d = 0; d < 3; ++d)
        {
            EXPECT_NEAR(reference[k][d], columns[k][d], 1.e-13);
        }
    }
}
} // namespace
#endif
