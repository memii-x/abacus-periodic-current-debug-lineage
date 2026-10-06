#include "source_io/module_unk/berryphase.h"
#include "source_io/module_parameter/parameter.h"
#include <gtest/gtest.h>

TEST(BerryPhaseOutput, DirectionSelectionKeepsLegacyAndAddsAll)
{
    EXPECT_EQ(berryphase::polarization_directions(0), std::vector<int>({1, 2, 3}));
    for (int direction = 1; direction <= 3; ++direction)
    {
        EXPECT_EQ(berryphase::polarization_directions(direction), std::vector<int>({direction}));
    }
    EXPECT_THROW(berryphase::polarization_directions(-1), std::invalid_argument);
    EXPECT_THROW(berryphase::polarization_directions(4), std::invalid_argument);
}

TEST(BerryPhaseOutput, CartesianSumUsesObliqueLatticeNotAxisLabels)
{
    UnitCell cell;
    cell.a1 = {1.0, 0.0, 0.0};
    cell.a2 = {-0.5, 0.8, 0.0};
    cell.a3 = {0.1, 0.2, 2.0};
    cell.lat0 = 2.0;
    cell.omega = 8.0;
    const auto sum = berryphase::cartesian_sum(cell, {0.2, -0.3, 0.4});
    EXPECT_NEAR(sum.x, 0.0975, 1e-15);
    EXPECT_NEAR(sum.y, -0.04, 1e-15);
    EXPECT_NEAR(sum.z, 0.2, 1e-15);
    EXPECT_THROW(berryphase::cartesian_sum(cell, {0.2}), std::invalid_argument);
}

TEST(BerryPhaseOutput, DirectionSwitchRebuildsClosedStringsIncludingSinglePoint)
{
    berryphase phase;
    K_Vectors kv;
    kv.nmp[0] = 2;
    kv.nmp[1] = 3;
    kv.nmp[2] = 1;
    kv.set_nkstot(6);
    const int nspin = PARAM.inp.nspin;
    auto& input = const_cast<Input_para&>(PARAM.inp);
    input.nspin = 1;
    const int expected_strings[] = {3, 2, 6};
    const int expected_points[] = {3, 4, 2};
    for (const int direction : {1, 2, 3, 1, 3})
    {
        phase.set_kpoints(kv, direction);
        EXPECT_EQ(phase.total_string, expected_strings[direction - 1]);
        EXPECT_EQ(phase.nppstr, expected_points[direction - 1]);
        for (const auto& indices : phase.k_index)
        {
            EXPECT_EQ(indices.front(), indices.back());
            EXPECT_EQ(indices.size(), phase.nppstr);
            for (int i : indices)
            {
                EXPECT_GE(i, 0);
                EXPECT_LT(i, 6);
            }
        }
    }
    input.nspin = nspin;
}
