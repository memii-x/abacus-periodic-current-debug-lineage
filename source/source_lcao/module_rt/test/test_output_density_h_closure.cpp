#include "../output_density_h_closure.h"
#include "source_base/matrix.h"

#include <gtest/gtest.h>

#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
ModuleBase::matrix make_potential(const std::initializer_list<double> values)
{
    const int grid_size = static_cast<int>(values.size());
    ModuleBase::matrix potential(1, grid_size);
    int column = 0;
    for (const double value : values)
    {
        potential(0, column) = value;
        ++column;
    }
    return potential;
}

void expect_difference(const module_rt::OutputDensityPotentialTrial& snapshot,
                       const ModuleBase::matrix& output,
                       const int grid_size,
                       const int electronic_step,
                       const int iteration,
                       const std::vector<double>& expected)
{
    const std::vector<double> actual = snapshot.difference(output, grid_size, electronic_step, iteration);
    EXPECT_EQ(actual, expected);
}
} // namespace

TEST(OutputDensityPotentialTrial, OwnsCopyAndAllowsRepeatedConstMeasurement)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix output = make_potential({1.5, 1.0, -1.0});
    {
        ModuleBase::matrix trial = make_potential({1.0, -2.0, 0.5});
        snapshot.capture(trial, 3, 4, 2);
        trial(0, 0) = 100.0;
        trial(0, 1) = 200.0;
        trial(0, 2) = 300.0;
        expect_difference(snapshot, output, 3, 4, 2, {0.5, 3.0, -1.5});
    }

    // The source has been destroyed. The owned snapshot and returned deltas
    // must be independent, and const measurement must not consume the stamp.
    const module_rt::OutputDensityPotentialTrial& view = snapshot;
    std::vector<double> first_delta = view.difference(output, 3, 4, 2);
    ASSERT_EQ(first_delta.size(), 3u);
    first_delta[0] = 999.0;
    expect_difference(view, output, 3, 4, 2, {0.5, 3.0, -1.5});
    expect_difference(view, output, 3, 4, 2, {0.5, 3.0, -1.5});
    EXPECT_TRUE(snapshot.ready());
}

TEST(OutputDensityPotentialTrial, DifferenceRequiresExactStepAndIteration)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix trial = make_potential({1.0, -2.0});
    const ModuleBase::matrix output = make_potential({1.5, 1.0});
    snapshot.capture(trial, 2, 4, 3);

    EXPECT_THROW(snapshot.difference(output, 2, 3, 3), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(output, 2, 5, 3), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(output, 2, 4, 2), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(output, 2, 4, 4), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(output, 2, -1, 3), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(output, 2, 4, 0), std::invalid_argument);

    EXPECT_TRUE(snapshot.ready());
    expect_difference(snapshot, output, 2, 4, 3, {0.5, 3.0});
}

TEST(OutputDensityPotentialTrial, SameStampRetryUsesLastCapture)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix first = make_potential({1.0, -2.0});
    ModuleBase::matrix replacement = make_potential({4.0, 8.0});
    const ModuleBase::matrix output = make_potential({5.0, 7.0});
    snapshot.capture(first, 2, 6, 2);
    snapshot.capture(replacement, 2, 6, 2);
    replacement(0, 0) = 100.0;
    expect_difference(snapshot, output, 2, 6, 2, {1.0, -1.0});

    // Chronology is lexicographic: an iteration can increase within a step,
    // and the next electronic step may restart its iteration counter at one.
    snapshot.capture(first, 2, 6, 3);
    EXPECT_THROW(snapshot.difference(output, 2, 6, 2), std::invalid_argument);
    expect_difference(snapshot, output, 2, 6, 3, {4.0, 9.0});
    snapshot.capture(first, 2, 7, 1);
    EXPECT_THROW(snapshot.difference(output, 2, 6, 3), std::invalid_argument);
    expect_difference(snapshot, output, 2, 7, 1, {4.0, 9.0});
}

TEST(OutputDensityPotentialTrial, InvalidCaptureChronologyPreservesSnapshot)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix trial = make_potential({1.0, -2.0});
    const ModuleBase::matrix replacement = make_potential({10.0, 20.0});
    const ModuleBase::matrix output = make_potential({1.5, 1.0});
    snapshot.capture(trial, 2, 4, 3);

    const int bad_steps[] = {3, 4, -1, 4, 4};
    const int bad_iterations[] = {99, 2, 1, 0, -1};
    for (int index = 0; index < 5; ++index)
    {
        SCOPED_TRACE(index);
        const int bad_step = bad_steps[index];
        const int bad_iteration = bad_iterations[index];
        EXPECT_THROW(snapshot.capture(replacement, 2, bad_step, bad_iteration), std::invalid_argument);
        EXPECT_TRUE(snapshot.ready());
        expect_difference(snapshot, output, 2, 4, 3, {0.5, 3.0});
    }
}

TEST(OutputDensityPotentialTrial, InvalidShapesPreserveSnapshot)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix trial = make_potential({1.0, -2.0});
    const ModuleBase::matrix output = make_potential({1.5, 1.0});
    const ModuleBase::matrix two_spins(2, 2);
    const ModuleBase::matrix wrong_columns(1, 3);
    const ModuleBase::matrix absent;
    snapshot.capture(trial, 2, 4, 3);

    const ModuleBase::matrix* bad_potentials[] = {&two_spins, &wrong_columns, &absent, &trial, &trial};
    const int bad_grid_sizes[] = {2, 2, 2, -1, 0};
    for (int index = 0; index < 5; ++index)
    {
        SCOPED_TRACE(index);
        const ModuleBase::matrix& bad_potential = *bad_potentials[index];
        const int bad_grid_size = bad_grid_sizes[index];
        EXPECT_THROW(snapshot.capture(bad_potential, bad_grid_size, 5, 1), std::invalid_argument);
        EXPECT_THROW(snapshot.difference(bad_potential, bad_grid_size, 4, 3), std::invalid_argument);
        EXPECT_TRUE(snapshot.ready());
        expect_difference(snapshot, output, 2, 4, 3, {0.5, 3.0});
    }

    // A well-formed output grid still cannot be paired with a snapshot of a
    // different size, even when the electronic-step/iteration stamp matches.
    EXPECT_THROW(snapshot.difference(wrong_columns, 3, 4, 3), std::invalid_argument);
    expect_difference(snapshot, output, 2, 4, 3, {0.5, 3.0});
}

TEST(OutputDensityPotentialTrial, NonfiniteInputsPreserveSnapshot)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix trial = make_potential({1.0, -2.0});
    const ModuleBase::matrix output = make_potential({1.5, 1.0});
    ModuleBase::matrix invalid = make_potential({10.0, 20.0});
    snapshot.capture(trial, 2, 4, 3);

    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double nonfinite_values[] = {nan, infinity, -infinity};
    for (const double value : nonfinite_values)
    {
        // Put the bad entry last to catch partial replacement during a copy.
        invalid(0, 1) = value;
        EXPECT_THROW(snapshot.capture(invalid, 2, 5, 1), std::invalid_argument);
        EXPECT_THROW(snapshot.difference(invalid, 2, 4, 3), std::invalid_argument);
        EXPECT_TRUE(snapshot.ready());
        expect_difference(snapshot, output, 2, 4, 3, {0.5, 3.0});
    }
}

TEST(OutputDensityPotentialTrial, EmptyLocalGridIsAValidSnapshot)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix empty;
    EXPECT_FALSE(snapshot.ready());
    snapshot.capture(empty, 0, 0, 1);
    EXPECT_TRUE(snapshot.ready());
    expect_difference(snapshot, empty, 0, 0, 1, {});
    expect_difference(snapshot, empty, 0, 0, 1, {});

    const ModuleBase::matrix nonempty = make_potential({1.0});
    EXPECT_THROW(snapshot.capture(nonempty, 0, 1, 1), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(nonempty, 0, 0, 1), std::invalid_argument);
    EXPECT_THROW(snapshot.difference(empty, 0, 0, 2), std::invalid_argument);
    expect_difference(snapshot, empty, 0, 0, 1, {});
}

TEST(OutputDensityPotentialTrial, FiniteSubtractionOverflowPreservesSnapshot)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const double largest = std::numeric_limits<double>::max();
    const double negative_largest = -largest;
    const double signs[] = {1.0, -1.0};
    for (const double sign : signs)
    {
        const double trial_extreme = sign * negative_largest;
        const double output_extreme = sign * largest;
        const ModuleBase::matrix trial = make_potential({1.0, trial_extreme});
        const ModuleBase::matrix output = make_potential({2.0, output_extreme});
        snapshot.capture(trial, 2, 4, 3);
        // Both stored inputs are finite. Only the second subtraction overflows.
        EXPECT_THROW(snapshot.difference(output, 2, 4, 3), std::overflow_error);
        EXPECT_TRUE(snapshot.ready());
        expect_difference(snapshot, trial, 2, 4, 3, {0.0, 0.0});
    }
}

TEST(OutputDensityPotentialTrial, ResetRejectsMeasurementUntilRecaptured)
{
    module_rt::OutputDensityPotentialTrial snapshot;
    const ModuleBase::matrix trial = make_potential({1.0, -2.0});
    const ModuleBase::matrix output = make_potential({1.5, 1.0});
    EXPECT_THROW(snapshot.difference(output, 2, 4, 3), std::invalid_argument);
    snapshot.capture(trial, 2, 4, 3);
    snapshot.reset();
    EXPECT_FALSE(snapshot.ready());
    EXPECT_THROW(snapshot.difference(output, 2, 4, 3), std::invalid_argument);
    snapshot.reset();
    EXPECT_FALSE(snapshot.ready());

    // Reset discards chronology as well as the values. Runtime code owns the
    // consume-and-reset policy; the snapshot API has no separate consume call.
    snapshot.capture(trial, 2, 0, 1);
    EXPECT_TRUE(snapshot.ready());
    expect_difference(snapshot, output, 2, 0, 1, {0.5, 3.0});
}
