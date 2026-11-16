#include "source_io/module_parameter/read_input.h"
#include "source_io/input_help.h"

#include <gtest/gtest.h>
#include <limits>
#include <string>
#include <vector>

TEST(ReadInpFftGrid, IndependentSpacingAndMetadata)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_DOUBLE_EQ(input.lcao_fft_dr, 0.02);
    const double legacy_spacing = input.lcao_dr;
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "lcao_fft_dr") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.default_value, "0.02");
        EXPECT_EQ(item.unit, "Bohr");
        item.str_values = {"0.01"};
        item.read_value(item, parameters);
        item.check_value(item, parameters);
        EXPECT_DOUBLE_EQ(input.lcao_fft_dr, 0.01);
        EXPECT_DOUBLE_EQ(input.lcao_dr, legacy_spacing);
    }
    EXPECT_TRUE(found);
    ModuleIO::ParameterHelp::initialize();
    const auto metadata = ModuleIO::ParameterHelp::get_metadata("lcao_fft_dr");
    EXPECT_EQ(metadata.type, "Real");
    EXPECT_EQ(metadata.default_value, "0.02");
}

TEST(ReadInpFftGrid, RejectsMalformedAndNonpositiveSpacing)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "lcao_fft_dr") { continue; }
        found = true;
        auto item = entry.second;
        const std::vector<std::vector<std::string>> tokens = {{}, {"0.01", "0.02"}, {"oops"}, {"0.01junk"}, {"1e999"}};
        for (const auto& values : tokens)
        {
            item.str_values = values;
            EXPECT_EXIT(item.read_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        const double invalid[] = {0.0, -0.01, std::numeric_limits<double>::infinity(),
                                  std::numeric_limits<double>::quiet_NaN()};
        for (const double value : invalid)
        {
            input.lcao_fft_dr = value;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
    }
    EXPECT_TRUE(found);
}
