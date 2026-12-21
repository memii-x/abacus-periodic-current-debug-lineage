#include "source_lcao/rt_force_policy.h"

#include <gtest/gtest.h>
#include <stdexcept>

namespace LCAO_domain
{
TEST(RTForcePolicy, ExplicitAndConsistent)
{
    Input_para input;
    input.esolver_type = "tddft";
    input.calculation = "md";
    EXPECT_EQ(0, raw_force_request(nullptr));
    EXPECT_EQ(0, raw_force_request("0"));
    EXPECT_EQ(1, raw_force_request("1"));
    EXPECT_EQ(-1, raw_force_request(""));
    EXPECT_EQ(-1, raw_force_request("10"));
    EXPECT_EQ(0, checkpoint_force_mode(input, nullptr));
    EXPECT_EQ(1, checkpoint_force_mode(input, "1"));
    EXPECT_TRUE(rt_force_policy(input, true, 0, 0).remove_mean);
    EXPECT_FALSE(rt_force_policy(input, true, 1, 1).remove_mean);
    input.gate_flag = true;
    EXPECT_EQ(2, checkpoint_force_mode(input, "0"));
    EXPECT_FALSE(rt_force_policy(input, true, 0, 0).remove_mean);
    input.gate_flag = false;
    input.efield_flag = true;
    EXPECT_FALSE(rt_force_policy(input, true, 0, 0).remove_mean);
    EXPECT_THROW(rt_force_policy(input, true, -1, -1), std::invalid_argument);
    EXPECT_THROW(rt_force_policy(input, true, 0, 1), std::invalid_argument);
}

TEST(RTForcePolicy, RequiresOrdinaryMobileIons)
{
    Input_para input;
    input.esolver_type = "tddft";
    input.calculation = "md";
    EXPECT_FALSE(rt_force_policy(input, false, 0, 0).keep_raw);
    EXPECT_THROW(rt_force_policy(input, false, 1, 1), std::invalid_argument);
    for (bool* flag : {&input.fixed_atoms, &input.td_fixed_sewing_frame, &input.td_kpoint_symmetry,
                       &input.shg_imag_time})
    {
        *flag = true;
        EXPECT_FALSE(rt_force_policy(input, true, 0, 0).keep_raw);
        EXPECT_THROW(rt_force_policy(input, true, 1, 1), std::invalid_argument);
        *flag = false;
    }
}
} // namespace LCAO_domain
