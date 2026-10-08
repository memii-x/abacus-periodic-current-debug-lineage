#include "source_io/module_parameter/read_input.h"
#include <gtest/gtest.h>
#include <string>

TEST(ReadInpTDDFT, BerryAllowsLcaoRealTimeMdAndStaticNscf)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    input.berry_phase = true;
    input.basis_type = "lcao";
    input.calculation = "md";
    input.esolver_type = "tddft";
    input.gdir = 2;
    input.symmetry = "-1";
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "berry_phase") { continue; }
        found = true;
        const auto& item = entry.second;
        item.check_value(item, parameters);
        input.esolver_type = "ksdft";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.calculation = "nscf";
        item.check_value(item, parameters);
        input.calculation = "md";
        input.esolver_type = "tddft";
        input.basis_type = "pw";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, BerryOrderInputAndAllDirections)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_EQ(input.berry_link_order, 1);
    EXPECT_EQ(input.gdir, 3);
    input.basis_type = "lcao";
    input.calculation = "md";
    input.esolver_type = "tddft";
    input.berry_phase = true;
    input.symmetry = "-1";
    bool found_order = false;
    bool found_direction = false;
    for (const auto& entry : reader.get_input_lists())
    {
        auto item = entry.second;
        if (entry.first == "berry_link_order")
        {
            found_order = true;
            EXPECT_EQ(item.type, "Integer");
            EXPECT_EQ(item.default_value, "1");
            item.str_values = {"2"};
            item.read_value(item, parameters);
            EXPECT_EQ(input.berry_link_order, 2);
            item.check_value(item, parameters);
            for (int value : {0, 3})
            {
                input.berry_link_order = value;
                EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
            }
            input.berry_link_order = 2;
            input.basis_type = "pw";
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
            input.basis_type = "lcao";
        }
        if (entry.first == "berry_phase")
        {
            found_direction = true;
            for (int direction : {0, 1, 2, 3})
            {
                input.gdir = direction;
                item.check_value(item, parameters);
            }
            input.gdir = 4;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
            input.gdir = -1;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
    }
    EXPECT_TRUE(found_order);
    EXPECT_TRUE(found_direction);
}

TEST(ReadInpTDDFT, ErfCanonicalAndLegacyNamesShareStorageAndRejectConflicts)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& items = const_cast<std::vector<std::pair<std::string, ModuleIO::Input_Item>>&>(reader.get_input_lists());
    const std::vector<std::pair<std::string, std::string>> names = {
        {"td_erf_rate", "td_error_k"}, {"td_erf_t0", "td_error_t0"}, {"td_erf_amp", "td_error_amp"}};
    for (const auto& names_pair : names)
    {
        ModuleIO::Input_Item* canonical = nullptr;
        ModuleIO::Input_Item* alias = nullptr;
        for (auto& entry : items)
        {
            if (entry.first == names_pair.first) { canonical = &entry.second; }
            if (entry.first == names_pair.second) { alias = &entry.second; }
        }
        ASSERT_NE(canonical, nullptr);
        ASSERT_NE(alias, nullptr);
        EXPECT_EQ(canonical->unit, alias->unit);
        canonical->str_values = {"0.5", "0.25"};
        canonical->read_value(*canonical, parameters);
        EXPECT_EQ(alias->get_final_value, nullptr);
        canonical->get_final_value(*canonical, parameters);
        EXPECT_EQ(canonical->final_value.str(), "0.5 0.25 ");
        canonical->final_value.str("");
        canonical->check_value(*canonical, parameters);
        alias->str_values = {"0.3"};
        EXPECT_EXIT(canonical->check_value(*canonical, parameters), testing::ExitedWithCode(1), "");
        canonical->str_values.clear();
        alias->read_value(*alias, parameters);
        alias->check_value(*alias, parameters);
        canonical->get_final_value(*canonical, parameters);
        EXPECT_EQ(canonical->final_value.str(), "0.3 ");
        alias->str_values.clear();
    }
    EXPECT_EQ(parameters.inp.td_erf_rate, std::vector<double>({0.3}));
    EXPECT_EQ(parameters.inp.td_erf_t0, std::vector<double>({0.3}));
    EXPECT_EQ(parameters.inp.td_erf_amp, std::vector<double>({0.3}));
}

TEST(ReadInpTDDFT, ErfRejectsInvalidValuesAndOccurrenceCounts)
{
    Input_para input;
    input.td_ttype = {5};
    input.td_vext_dire = {2};
    input.td_erf_rate = {0.5};
    input.td_erf_t0 = {2.0};
    input.td_erf_amp = {-0.016};
    ModuleIO::check_td_efield_parameters(input);
    input.td_erf_rate = {0.0};
    EXPECT_EXIT(ModuleIO::check_td_efield_parameters(input), testing::ExitedWithCode(1), "");
    input.td_erf_rate = {0.5};
    input.td_erf_t0 = {-1.0};
    EXPECT_EXIT(ModuleIO::check_td_efield_parameters(input), testing::ExitedWithCode(1), "");
    input.td_erf_t0 = {2.0};
    input.td_ttype = {5, 5};
    input.td_vext_dire = {2, 2};
    EXPECT_EXIT(ModuleIO::check_td_efield_parameters(input), testing::ExitedWithCode(1), "");
}

TEST(ReadInpTDDFT, ConservativeKGridDefaultParserAndEligibility)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_FALSE(parameters.inp.td_kpoint_symmetry);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_kpoint_symmetry") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type, "Boolean");
        EXPECT_EQ(item.default_value, "False");
        EXPECT_NE(item.description.find("not scientifically accepted"), std::string::npos);
        item.str_values = {"true"};
        item.read_value(item, parameters);
        EXPECT_TRUE(parameters.inp.td_kpoint_symmetry);
        auto& input = const_cast<Input_para&>(parameters.inp);
        input.basis_type = "lcao";
        input.esolver_type = "tddft";
        input.calculation = "md";
        input.td_stype = 2;
        input.device = "cpu";
        input.symmetry = "1";
        input.nspin = 1;
        item.check_value(item, parameters);
        input.nspin = 2;
        item.check_value(item, parameters);
        input.kpar = 2;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.kpar = 1;
        input.device = "gpu";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        item.str_values = {"0"};
        item.read_value(item, parameters);
        EXPECT_FALSE(input.td_kpoint_symmetry);
        item.check_value(item, parameters); // off preserves existing backend choices
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, BerryRestrictedRtConfigurationDoesNotRelaxStaticRule)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    input.berry_phase = true;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.gdir = 0;
    input.symmetry = "1";
    input.td_kpoint_symmetry = true;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "berry_phase") { continue; }
        const auto& item = entry.second;
        item.check_value(item, parameters);
        input.td_kpoint_symmetry = false;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.td_kpoint_symmetry = true;
        input.calculation = "nscf";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
    }
}

TEST(ReadInpTDDFT, ConservativeRtSymmetryResetPreservesOptInOnly)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.berry_phase = true;
    input.td_kpoint_symmetry = true;
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "symmetry") { continue; }
        found = true;
        const auto& item = entry.second;
        input.symmetry = "1";
        item.reset_value(item, parameters);
        EXPECT_EQ(input.symmetry, "1");
        input.td_kpoint_symmetry = false;
        item.reset_value(item, parameters);
        EXPECT_EQ(input.symmetry, "-1");
        input.td_kpoint_symmetry = true;
        input.symmetry = "1";
        input.calculation = "nscf";
        item.reset_value(item, parameters);
        EXPECT_EQ(input.symmetry, "-1");
    }
    EXPECT_TRUE(found);
}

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

TEST(ReadInpTDDFT, OccupiedOrthonormalizationCadenceAndDiagnostics)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_EQ(parameters.inp.td_orthonormalize_every, 1);
    EXPECT_FALSE(parameters.inp.td_orthonormalize_diagnostics);
    bool found_cadence = false;
    bool found_diagnostics = false;
    for (const auto& entry : reader.get_input_lists())
    {
        auto item = entry.second;
        if (entry.first == "td_orthonormalize_every")
        {
            found_cadence = true;
            EXPECT_EQ(item.type, "Integer");
            EXPECT_EQ(item.default_value, "1");
            item.str_values = {"3"};
            item.read_value(item, parameters);
            EXPECT_EQ(parameters.inp.td_orthonormalize_every, 3);
            item.check_value(item, parameters);
            item.str_values = {"0"};
            item.read_value(item, parameters);
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        else if (entry.first == "td_orthonormalize_diagnostics")
        {
            found_diagnostics = true;
            EXPECT_EQ(item.type, "Boolean");
            EXPECT_EQ(item.default_value, "False");
            item.str_values = {"true"};
            item.read_value(item, parameters);
            EXPECT_TRUE(parameters.inp.td_orthonormalize_diagnostics);
        }
    }
    EXPECT_TRUE(found_cadence);
    EXPECT_TRUE(found_diagnostics);
}

TEST(ReadInpTDDFT, EndpointPotentialDiagnosticsDefaultMetadataAndBooleanParser)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_FALSE(parameters.inp.td_endpoint_potential_diagnostics);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_endpoint_potential_diagnostics") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type, "Boolean");
        EXPECT_EQ(item.default_value, "False");
        EXPECT_EQ(item.get_availability(), "basis_type==lcao and esolver_type==tddft");
        EXPECT_NE(item.description.find("td_endpoint_potential_diagnostics.tsv"), std::string::npos);
        EXPECT_NE(item.description.find("metadata only; no phase folding"), std::string::npos);
        item.check_value(item, parameters); // Default-off imposes no RT-specific restriction.
        item.str_values = {"true"};
        item.read_value(item, parameters);
        EXPECT_TRUE(parameters.inp.td_endpoint_potential_diagnostics);
        item.str_values = {"0"};
        item.read_value(item, parameters);
        EXPECT_FALSE(parameters.inp.td_endpoint_potential_diagnostics);
        item.check_value(item, parameters);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, EndpointPotentialDiagnosticsEnforcesRestrictedRtScope)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    input.td_endpoint_potential_diagnostics = true;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.td_stype = 2;
    input.device = "cpu";
    input.kpar = 1;
    input.bndpar = 1;
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_endpoint_potential_diagnostics") { continue; }
        found = true;
        const auto& item = entry.second;
        for (const int spin : {1, 2})
        {
            input.nspin = spin;
            item.check_value(item, parameters);
        }
        for (const int spin : {0, 4})
        {
            input.nspin = spin;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        input.nspin = 1;
        for (const int gauge : {0, 1})
        {
            input.td_stype = gauge;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        input.td_stype = 2;
        input.basis_type = "pw";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.basis_type = "lcao";
        input.esolver_type = "ksdft";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.esolver_type = "tddft";
        input.calculation = "scf";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.calculation = "md";
        input.device = "gpu";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.device = "cpu";
        input.kpar = 2;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.kpar = 1;
        input.bndpar = 2;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.bndpar = 1;
        input.mdp.md_restart = true;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.mdp.md_restart = false;
        input.restart_load = true;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.restart_load = false;
        input.init_wfc = "file";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.init_wfc = "atomic";
        input.init_chg = "file";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.init_chg = "atomic";
        item.check_value(item, parameters);
        // An unsupported configuration must remain valid when diagnostics are disabled.
        input.device = "gpu";
        input.restart_load = true;
        input.td_endpoint_potential_diagnostics = false;
        item.check_value(item, parameters);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, UnitaryCovarianceDiagnosticsDefaultsMetadataAndCadence)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_FALSE(parameters.inp.td_unitary_covariance_diagnostics);
    EXPECT_EQ(parameters.inp.td_unitary_covariance_every, 80);
    bool found_diagnostics = false;
    bool found_every = false;
    for (const auto& entry : reader.get_input_lists())
    {
        auto item = entry.second;
        if (entry.first == "td_unitary_covariance_diagnostics")
        {
            found_diagnostics = true;
            EXPECT_EQ(item.type, "Boolean");
            EXPECT_EQ(item.default_value, "False");
            EXPECT_EQ(item.get_availability(), "basis_type==lcao and esolver_type==tddft");
            EXPECT_NE(item.description.find("td_unitary_covariance.tsv"), std::string::npos);
            EXPECT_NE(item.description.find("basis-dependent"), std::string::npos);
            item.check_value(item, parameters);
            item.str_values = {"true"};
            item.read_value(item, parameters);
            EXPECT_TRUE(parameters.inp.td_unitary_covariance_diagnostics);
            item.str_values = {"0"};
            item.read_value(item, parameters);
            EXPECT_FALSE(parameters.inp.td_unitary_covariance_diagnostics);
        }
        else if (entry.first == "td_unitary_covariance_every")
        {
            found_every = true;
            EXPECT_EQ(item.type, "Integer");
            EXPECT_EQ(item.default_value, "80");
            item.check_value(item, parameters);
            item.str_values = {"1"};
            item.read_value(item, parameters);
            EXPECT_EQ(parameters.inp.td_unitary_covariance_every, 1);
            item.check_value(item, parameters);
            for (const std::string value : {"0", "-1"})
            {
                item.str_values = {value};
                item.read_value(item, parameters);
                EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
            }
            EXPECT_FALSE(parameters.inp.td_unitary_covariance_diagnostics);
        }
    }
    EXPECT_TRUE(found_diagnostics);
    EXPECT_TRUE(found_every);
}

TEST(ReadInpTDDFT, UnitaryCovarianceDiagnosticsRequiresRestrictedSubgroupScope)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    input.td_unitary_covariance_diagnostics = true;
    input.td_kpoint_symmetry = true;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.td_stype = 2;
    input.device = "cpu";
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_unitary_covariance_diagnostics") { continue; }
        found = true;
        const auto& item = entry.second;
        for (const int spin : {1, 2})
        {
            input.nspin = spin;
            item.check_value(item, parameters);
        }
        input.td_kpoint_symmetry = false;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.td_kpoint_symmetry = true;
        input.device = "gpu";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.device = "cpu";
        input.nspin = 4;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.nspin = 1;
        input.basis_type = "pw";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.basis_type = "lcao";
        input.esolver_type = "ksdft";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.esolver_type = "tddft";
        input.calculation = "scf";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.calculation = "md";
        input.td_stype = 1;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.td_stype = 2;
        input.kpar = 2;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.kpar = 1;
        input.bndpar = 2;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.bndpar = 1;
        input.mdp.md_restart = true;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.mdp.md_restart = false;
        input.restart_load = true;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.restart_load = false;
        input.init_wfc = "file";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.init_wfc = "atomic";
        input.init_chg = "file";
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.td_unitary_covariance_diagnostics = false;
        item.check_value(item, parameters);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, SHGOccupiedOrthonormalizationRejectsSkippedSteps)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    const auto& items = reader.get_input_lists();
    bool found = false;
    for (const auto& entry : items)
    {
        if (entry.first != "td_orthonormalize_every") { continue; }
        found = true;
        const auto& item = entry.second;
        input.td_orthonormalize = true;
        input.td_stype = 2;
        input.td_orthonormalize_every = 1;
        item.check_value(item, parameters);
        for (int cadence : {2, 3})
        {
            input.td_orthonormalize_every = cadence;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        // The restriction is confined to the optional sHG occupied contract.
        for (int gauge : {0, 1})
        {
            input.td_stype = gauge;
            item.check_value(item, parameters);
        }
        input.td_stype = 2;
        input.td_orthonormalize = false;
        item.check_value(item, parameters);
    }
    EXPECT_TRUE(found);
}
