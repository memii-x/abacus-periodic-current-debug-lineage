#include "source_io/module_parameter/read_input.h"
#include <gtest/gtest.h>
#include <string>

TEST(ReadInpTDDFT, OccupiedLowdinDefaultMetadataAndBooleanParser)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_FALSE(parameters.inp.td_orthonormalize);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_orthonormalize")
        {
            continue;
        }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type, "Boolean");
        EXPECT_EQ(item.default_value, "False");
        EXPECT_NE(item.description.find("explicit arrival-endpoint overlap"), std::string::npos);
        EXPECT_EQ(item.get_availability(), "basis_type==lcao and esolver_type==tddft");
        item.str_values = {"true"};
        item.read_value(item, parameters);
        EXPECT_TRUE(parameters.inp.td_orthonormalize);
        item.str_values = {"0"};
        item.read_value(item, parameters);
        EXPECT_FALSE(parameters.inp.td_orthonormalize);
    }
    EXPECT_TRUE(found);
}
