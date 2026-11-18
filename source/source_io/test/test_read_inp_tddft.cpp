#include "source_io/module_parameter/read_input.h"
#include "source_io/input_help.h"
#include <sstream>
#include <gtest/gtest.h>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace
{
void configure_pt_compensation(Input_para& input)
{
    input.td_pt_compensation = true;
    input.td_quasistatic_compensation = false;
    input.td_compensation_adaptive = false;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.device = "cpu";
    input.precision = "double";
    input.gint_precision = "double";
    input.nspin = 1;
    input.td_stype = 2;
    input.kpar = 1;
    input.bndpar = 1;
    input.symmetry = "-1";
}
void configure_quasistatic_compensation(Input_para& input)
{
    input.td_quasistatic_compensation = true;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.device = "cpu";
    input.precision = "double";
    input.gint_precision = "double";
    input.nspin = 1;
    input.td_stype = 2;
    input.propagator = 3;
    input.td_orthonormalize = true;
    input.td_orthonormalize_every = 1;
}
}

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
    EXPECT_FALSE(parameters.inp.td_h_closure_diagnostics);
    bool found_cadence = false;
    bool found_diagnostics = false;
    bool found_h_closure = false;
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
        else if (entry.first == "td_h_closure_diagnostics")
        {
            found_h_closure = true;
            EXPECT_NE(item.description.find("successive assembled"), std::string::npos);
            EXPECT_NE(item.description.find("Neither diagnostic is a certified fixed-point error bound"), std::string::npos);
            EXPECT_NE(item.description.find("td_output_h_closure.tsv"), std::string::npos);
            EXPECT_NE(item.description.find("pre-propagation trial-potential snapshot"), std::string::npos);
            EXPECT_EQ(item.type, "Boolean");
            EXPECT_EQ(item.default_value, "False");
            item.str_values = {"true"};
            item.read_value(item, parameters);
            EXPECT_TRUE(parameters.inp.td_h_closure_diagnostics);
        }
    }
    EXPECT_TRUE(found_cadence);
    EXPECT_TRUE(found_diagnostics);
    EXPECT_TRUE(found_h_closure);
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

TEST(ReadInpTDDFT, QuasistaticCompensationDefaultMetadataAndBooleanParser)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_FALSE(parameters.inp.td_quasistatic_compensation);
    EXPECT_DOUBLE_EQ(parameters.inp.td_compensation_h_closure_thr,1e-10);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_quasistatic_compensation") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type,"Boolean");
        EXPECT_EQ(item.default_value,"False");
        EXPECT_EQ(item.get_availability(),"basis_type==lcao and esolver_type==tddft");
        EXPECT_NE(item.description.find("Unpublished exploratory"),std::string::npos);
        EXPECT_NE(item.description.find("GS0"),std::string::npos);
        EXPECT_NE(item.description.find("raw1 and raw2"),std::string::npos);
        EXPECT_NE(item.description.find("starts at step3"),std::string::npos);
        EXPECT_NE(item.description.find("does not guarantee global fourth-order"),std::string::npos);
        EXPECT_NE(item.description.find("checked at runtime"),std::string::npos);
        EXPECT_NE(item.get_final_value,nullptr);
        item.check_value(item,parameters);
        item.str_values = {"true"};
        item.read_value(item,parameters);
        EXPECT_TRUE(parameters.inp.td_quasistatic_compensation);
        item.get_final_value(item,parameters);
        EXPECT_EQ(item.final_value.str(),"1");
        item.str_values = {"0"};
        item.read_value(item,parameters);
        EXPECT_FALSE(parameters.inp.td_quasistatic_compensation);
        item.str_values = {"maybe"};
        EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, AdaptiveCompensationDefaultMetadataAndDependency)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_compensation_adaptive") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type,"Boolean");
        EXPECT_EQ(item.default_value,"False");
        EXPECT_EQ(item.get_availability(),"basis_type==lcao and esolver_type==tddft");
        EXPECT_NE(item.description.find("stability continuation"),std::string::npos);
        EXPECT_NE(item.description.find("not an accuracy"),std::string::npos);
        EXPECT_FALSE(parameters.inp.td_compensation_adaptive);
        item.str_values = {"true"};
        item.read_value(item,parameters);
        EXPECT_TRUE(parameters.inp.td_compensation_adaptive);
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_quasistatic_compensation = true;
        item.check_value(item,parameters);
        item.str_values = {"0"};
        item.read_value(item,parameters);
        EXPECT_FALSE(parameters.inp.td_compensation_adaptive);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, QuasistaticClosureThresholdHasIndependentFinitePositiveDomain)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_compensation_h_closure_thr") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type,"Real");
        EXPECT_EQ(item.default_value,"1e-10");
        EXPECT_EQ(item.get_availability(),"basis_type==lcao and esolver_type==tddft");
        EXPECT_NE(item.description.find("native Ry/NAO/R"),std::string::npos);
        EXPECT_NE(item.description.find("not a fixed-point error bound"),std::string::npos);
        EXPECT_NE(item.description.find("independent of the density SCF tolerance scf_thr"),std::string::npos);
        EXPECT_NE(item.get_final_value,nullptr);
        item.check_value(item,parameters);
        item.str_values = {"2.5e-11"};
        item.read_value(item,parameters);
        EXPECT_DOUBLE_EQ(input.td_compensation_h_closure_thr,2.5e-11);
        input.scf_thr = 1e-3;
        item.check_value(item,parameters);
        EXPECT_DOUBLE_EQ(input.td_compensation_h_closure_thr,2.5e-11);
        for (const double value : {0.0,-1.0,std::numeric_limits<double>::infinity(),
                                   std::numeric_limits<double>::quiet_NaN()})
        {
            input.td_compensation_h_closure_thr = value;
            // The threshold has its own domain even while compensation is off.
            EXPECT_FALSE(input.td_quasistatic_compensation);
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        const std::vector<std::vector<std::string>> invalid_tokens = {
            {}, {"bad"}, {"1e-10junk"}, {"1e-10","2e-10"}};
        for (const auto& tokens : invalid_tokens)
        {
            item.str_values = tokens;
            EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        }
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, QuasistaticCompensationRejectsUnsupportedStaticCombinationsOnlyWhenEnabled)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    configure_quasistatic_compensation(input);
    struct InvalidCase
    {
        const char* name;
        std::function<void(Input_para&)> change;
    };
    const std::vector<InvalidCase> invalid = {
        {"basis",[](Input_para& p) { p.basis_type = "pw"; }},
        {"solver",[](Input_para& p) { p.esolver_type = "ksdft"; }},
        {"calculation",[](Input_para& p) { p.calculation = "scf"; }},
        {"device",[](Input_para& p) { p.device = "gpu"; }},
        {"precision",[](Input_para& p) { p.precision = "single"; }},
        {"Gint precision",[](Input_para& p) { p.gint_precision = "single"; }},
        {"spin",[](Input_para& p) { p.nspin = 2; }},
        {"SOC",[](Input_para& p) { p.lspinorb = true; }},
        {"noncollinear",[](Input_para& p) { p.noncolin = true; }},
        {"gauge",[](Input_para& p) { p.td_stype = 1; }},
        {"propagator",[](Input_para& p) { p.propagator = 0; }},
        {"kpar",[](Input_para& p) { p.kpar = 2; }},
        {"bndpar",[](Input_para& p) { p.bndpar = 2; }},
        {"occupied orthonormalization",[](Input_para& p) { p.td_orthonormalize = false; }},
        {"orthonormalization cadence",[](Input_para& p) { p.td_orthonormalize_every = 2; }},
        {"legacy Gram diagnostics",[](Input_para& p) { p.td_orthonormalize_diagnostics = true; }},
        {"subgroup",[](Input_para& p) { p.td_kpoint_symmetry = true; }},
        {"TD restart",[](Input_para& p) { p.mdp.md_restart = true; }},
        {"read wavefunctions",[](Input_para& p) { p.init_wfc = "file"; }},
        {"file vector potential",[](Input_para& p) { p.init_vecpot_file = true; }},
        {"NPT",[](Input_para& p) { p.mdp.md_type = "npt"; }},
        {"MSST",[](Input_para& p) { p.mdp.md_type = "msst"; }},
        {"ML EXX",[](Input_para& p) { p.ml_exx = true; }},
        {"DFT+U",[](Input_para& p) { p.dft_plus_u = 1; }},
        {"DMFT",[](Input_para& p) { p.dft_plus_dmft = true; }},
        {"DeepKS",[](Input_para& p) { p.deepks_scf = true; }},
        {"implicit solvent",[](Input_para& p) { p.imp_sol = true; }},
        {"DeltaSpin",[](Input_para& p) { p.sc_mag_switch = true; }},
        {"RDMFT",[](Input_para& p) { p.rdmft = true; }},
        {"local potential",[](Input_para& p) { p.vl_in_h = false; }},
        {"Hartree",[](Input_para& p) { p.vh_in_h = false; }},
        {"exchange override",[](Input_para& p) { p.xc_exch_ext = {1.0}; }},
        {"correlation override",[](Input_para& p) { p.xc_corr_ext = {1.0}; }}};
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_quasistatic_compensation") { continue; }
        found = true;
        const auto& item = entry.second;
        item.check_value(item,parameters);
        const auto baseline = input;
        for (const auto& test : invalid)
        {
            SCOPED_TRACE(test.name);
            input = baseline;
            test.change(input);
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_quasistatic_compensation = false;
            item.check_value(item,parameters);
        }
        input = baseline;
        // Normal GS density initializers still perform a fresh accepted SCF.
        // Resolved PBE/NCPP, fixed ions and equal weights remain runtime gates.
        input.restart_load = true;
        for (const std::string initial_charge : {"atomic","file","dm","hr"})
        {
            input.init_chg = initial_charge;
            item.check_value(item,parameters);
        }
    }
    EXPECT_TRUE(found);
}


TEST(ReadInpTDDFT, PtCompensationDefaultMetadataBooleanParserAndCliHelp)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_FALSE(input.td_pt_compensation);
    EXPECT_FALSE(input.td_quasistatic_compensation);
    EXPECT_FALSE(input.td_compensation_adaptive);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_pt_compensation") { continue; }
        found = true;
        auto item = entry.second;
        EXPECT_EQ(item.type,"Boolean");
        EXPECT_EQ(item.category,"Real-Time TDDFT (LCAO)");
        EXPECT_EQ(item.default_value,"False");
        EXPECT_EQ(item.get_availability(),"basis_type==lcao and esolver_type==tddft");
        EXPECT_NE(item.description.find("first propagation interval"),std::string::npos);
        EXPECT_NE(item.description.find("no additional endpoint Lowdin"),std::string::npos);
        EXPECT_NE(item.description.find("restart_save=True is rejected"),std::string::npos);
        EXPECT_NE(item.description.find("Berry output requires both the GS weights and future RT weights"),std::string::npos);
        EXPECT_NE(item.description.find("explicitly selects GeneralAmbient"),std::string::npos);
        EXPECT_NE(item.description.find("source compatibility tolerance remains 1e-10"),std::string::npos);
        EXPECT_NE(item.description.find("checked at runtime"),std::string::npos);
        EXPECT_NE(item.description.find("not a material accuracy"),std::string::npos);
        item.check_value(item,parameters);
        item.str_values = {"true"};
        item.read_value(item,parameters);
        EXPECT_TRUE(input.td_pt_compensation);
        EXPECT_FALSE(input.td_quasistatic_compensation);
        EXPECT_FALSE(input.td_compensation_adaptive);
        item.get_final_value(item,parameters);
        EXPECT_EQ(item.final_value.str(),"1");
        item.str_values = {"0"};
        item.read_value(item,parameters);
        EXPECT_FALSE(input.td_pt_compensation);
        item.str_values = {"maybe"};
        EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        const auto meta = ModuleIO::ParameterHelp::get_metadata("td_pt_compensation");
        EXPECT_EQ(meta.name,item.label);
        EXPECT_EQ(meta.type,item.type);
        EXPECT_EQ(meta.default_value,item.default_value);
        EXPECT_EQ(meta.availability,item.get_availability());
        EXPECT_EQ(meta.description,item.description);
        std::ostringstream help;
        ASSERT_TRUE(ModuleIO::ParameterHelp::show_parameter_help("td_pt_compensation",help));
        EXPECT_NE(help.str().find("Parameter: td_pt_compensation"),std::string::npos);
        EXPECT_NE(help.str().find("Default:   False"),std::string::npos);
        EXPECT_NE(help.str().find("symmetry=-1"),std::string::npos);
        std::cout << "PT_HELP_BEGIN\n" << help.str() << "PT_HELP_END\n";
    }
    EXPECT_TRUE(found);
    EXPECT_EQ(ModuleIO::ParameterHelp::get_metadata("td_orthonormalize").category,"Real-Time TDDFT (LCAO)");
    std::ostringstream yaml;
    ModuleIO::ParameterHelp::generate_yaml(yaml);
    const std::string text = yaml.str();
    for (const std::string name : {"td_pt_compensation","td_orthonormalize","td_compensation_h_closure_thr"})
    {
        const std::string marker = "  - name: "+name+"\n";
        const auto begin = text.find(marker);
        ASSERT_NE(begin,std::string::npos);
        const auto end = text.find("  - name: ",begin+marker.size());
        std::cout << "PT_METADATA_YAML_BEGIN " << name << "\n"
                  << text.substr(begin,end-begin) << "PT_METADATA_YAML_END " << name << "\n";
    }
}

TEST(ReadInpTDDFT, PtCompensationRejectsUnsupportedEnabledDomainsButFalseAddsNoRestriction)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    configure_pt_compensation(input);
    struct Invalid
    {
        const char* name;
        std::function<void(Input_para&)> change;
    };
    const std::vector<Invalid> invalid = {
        {"PW",[](Input_para& p) { p.basis_type="pw"; }},
        {"KS",[](Input_para& p) { p.esolver_type="ksdft"; }},
        {"SCF",[](Input_para& p) { p.calculation="scf"; }},
        {"GPU",[](Input_para& p) { p.device="gpu"; }},
        {"single",[](Input_para& p) { p.precision="single"; }},
        {"single grid",[](Input_para& p) { p.gint_precision="single"; }},
        {"spin2",[](Input_para& p) { p.nspin=2; }},
        {"SOC",[](Input_para& p) { p.lspinorb=true; }},
        {"noncollinear",[](Input_para& p) { p.noncolin=true; }},
        {"velocity gauge",[](Input_para& p) { p.td_stype=1; }},
        {"kpar",[](Input_para& p) { p.kpar=2; }},
        {"bndpar",[](Input_para& p) { p.bndpar=2; }},
        {"TR",[](Input_para& p) { p.symmetry="0"; }},
        {"point symmetry",[](Input_para& p) { p.symmetry="1"; }},
        {"orth diagnostics",[](Input_para& p) { p.td_orthonormalize_diagnostics=true; }},
        {"subgroup",[](Input_para& p) { p.td_kpoint_symmetry=true; }},
        {"general restart_save",[](Input_para& p) { p.restart_save=true; }},
        {"restart",[](Input_para& p) { p.mdp.md_restart=true; }},
        {"file psi",[](Input_para& p) { p.init_wfc="file"; }},
        {"file A",[](Input_para& p) { p.init_vecpot_file=true; }},
        {"npt",[](Input_para& p) { p.mdp.md_type="npt"; }},
        {"msst",[](Input_para& p) { p.mdp.md_type="msst"; }},
        {"ML EXX",[](Input_para& p) { p.ml_exx=true; }},
        {"U",[](Input_para& p) { p.dft_plus_u=true; }},
        {"DMFT",[](Input_para& p) { p.dft_plus_dmft=true; }},
        {"DeepKS",[](Input_para& p) { p.deepks_scf=true; }},
        {"solvent",[](Input_para& p) { p.imp_sol=true; }},
        {"DeltaSpin",[](Input_para& p) { p.sc_mag_switch=true; }},
        {"RDMFT",[](Input_para& p) { p.rdmft=true; }},
        {"no local",[](Input_para& p) { p.vl_in_h=false; }},
        {"no Hartree",[](Input_para& p) { p.vh_in_h=false; }},
        {"exchange override",[](Input_para& p) { p.xc_exch_ext={1.0}; }},
        {"correlation override",[](Input_para& p) { p.xc_corr_ext={1.0}; }}};
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_pt_compensation") { continue; }
        found = true;
        const auto& item = entry.second;
        item.check_value(item,parameters);
        const auto baseline = input;
        for (const auto& test : invalid)
        {
            SCOPED_TRACE(test.name);
            input=baseline;
            test.change(input);
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_pt_compensation=false;
            item.check_value(item,parameters);
        }
        input=baseline;
        // Old knobs retain their own domain checks but do not select the PT map.
        for (const bool orth : {false,true})
        {
            input.td_orthonormalize=orth;
            for (const int propagator : {0,1,2,3})
            {
                input.propagator=propagator;
                item.check_value(item,parameters);
            }
        }
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, PtInnerToleranceParsesChecksDomainAndPublishesMetadata)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_DOUBLE_EQ(input.td_pt_inner_thr, 2.0e-14);
    configure_pt_compensation(input);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_pt_inner_thr") { continue; }
        found = true;
        auto item = entry.second;
        for (const std::string value : {"1e-12", "1e-13", "2e-14"})
        {
            item.str_values = {value};
            item.read_value(item, parameters);
            item.check_value(item, parameters);
            EXPECT_DOUBLE_EQ(input.td_pt_inner_thr, std::stod(value));
        }
        item.str_values = {"1e-12"};
        item.read_value(item, parameters);
        item.get_final_value(item, parameters);
        EXPECT_DOUBLE_EQ(std::stod(item.final_value.str()), 1.0e-12);
        for (const double invalid : {-1.0, 0.0, 1.0, std::numeric_limits<double>::infinity(),
                                     std::numeric_limits<double>::quiet_NaN()})
        {
            input.td_pt_inner_thr = invalid;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        for (const std::vector<std::string> invalid : {std::vector<std::string>{},
                 std::vector<std::string>{"bad"}, std::vector<std::string>{"1e-12junk"},
                 std::vector<std::string>{"1e-12", "2e-12"}})
        {
            item.str_values = invalid;
            EXPECT_EXIT(item.read_value(item, parameters), testing::ExitedWithCode(1), "");
        }
        input.td_pt_inner_thr = 1.0e-12;
        input.td_pt_compensation = false;
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.td_pt_inner_thr = 2.0e-14;
        item.check_value(item, parameters);
        const auto metadata = ModuleIO::ParameterHelp::get_metadata(entry.first);
        EXPECT_EQ(metadata.description, item.description);
        EXPECT_EQ(metadata.default_value, "2e-14");
        EXPECT_EQ(metadata.availability, item.get_availability());
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, PtInnerLimitAndRepeatCheckParseAndEnforceTheirDomain)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_EQ(input.td_pt_inner_nmax,200);
    EXPECT_FALSE(input.td_pt_repeat_check);
    configure_pt_compensation(input);
    bool found_limit = false;
    bool found_repeat = false;
    for (const auto& entry : reader.get_input_lists())
    {
        auto item = entry.second;
        if (entry.first == "td_pt_inner_nmax")
        {
            found_limit = true;
            item.str_values = {"1"};
            item.read_value(item,parameters);
            EXPECT_EQ(input.td_pt_inner_nmax,1);
            item.check_value(item,parameters);
            item.get_final_value(item,parameters);
            EXPECT_EQ(item.final_value.str(),"1");
            for (const int invalid : {-1,0,100001})
            {
                input.td_pt_inner_nmax = invalid;
                EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            }
            input.td_pt_inner_nmax = 1;
            input.td_pt_compensation = false;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_pt_inner_nmax = 200;
            item.check_value(item,parameters);
            input.td_pt_compensation = true;
        }
        if (entry.first == "td_pt_repeat_check")
        {
            found_repeat = true;
            item.str_values = {"true"};
            item.read_value(item,parameters);
            EXPECT_TRUE(input.td_pt_repeat_check);
            item.check_value(item,parameters);
            input.td_pt_compensation = false;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_pt_compensation = true;
            item.str_values = {"false"};
            item.read_value(item,parameters);
            EXPECT_FALSE(input.td_pt_repeat_check);
            item.check_value(item,parameters);
            item.str_values = {"maybe"};
            EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        if (entry.first == "td_pt_inner_nmax" || entry.first == "td_pt_repeat_check")
        {
            const auto metadata = ModuleIO::ParameterHelp::get_metadata(entry.first);
            EXPECT_EQ(metadata.description,item.description);
            EXPECT_EQ(metadata.default_value,item.default_value);
            EXPECT_EQ(metadata.availability,item.get_availability());
        }
    }
    EXPECT_TRUE(found_limit);
    EXPECT_TRUE(found_repeat);
}

TEST(ReadInpTDDFT, EndpointDensityPredictorDefaultOffMetadataAndBooleanParser)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    Input_para& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_FALSE(input.td_endpoint_predictor);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_endpoint_predictor") { continue; }
        found = true;
        auto item = entry.second;
        item.check_value(item,parameters);
        configure_pt_compensation(input);
        input.td_pt_compensation = false;
        input.scf_nmax = 2;
        item.str_values = {"true"};
        item.read_value(item,parameters);
        EXPECT_TRUE(input.td_endpoint_predictor);
        item.check_value(item,parameters);
        item.get_final_value(item,parameters);
        EXPECT_EQ(item.final_value.str(),"1");
        input.td_pt_compensation = true;
        item.check_value(item,parameters);
        input.td_pt_evaluation = "model";
        item.check_value(item,parameters);
        item.str_values = {"false"};
        item.read_value(item,parameters);
        EXPECT_FALSE(input.td_endpoint_predictor);
        item.str_values = {"invalid"};
        EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        const auto metadata = ModuleIO::ParameterHelp::get_metadata(entry.first);
        EXPECT_EQ(metadata.default_value,"False");
        EXPECT_EQ(metadata.description,item.description);
        EXPECT_EQ(metadata.availability,item.get_availability());
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, EndpointDensityPredictorRequiresCorrectorBudgetAndSupportedDomain)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    Input_para& input = const_cast<Input_para&>(parameters.inp);
    const std::vector<std::function<void(Input_para&)>> faults{
        [](Input_para& i) { i.scf_nmax = 1; },
        [](Input_para& i) { i.basis_type = "pw"; },
        [](Input_para& i) { i.esolver_type = "ksdft"; },
        [](Input_para& i) { i.calculation = "scf"; },
        [](Input_para& i) { i.device = "gpu"; },
        [](Input_para& i) { i.precision = "single"; },
        [](Input_para& i) { i.gint_precision = "single"; },
        [](Input_para& i) { i.nspin = 2; },
        [](Input_para& i) { i.lspinorb = true; },
        [](Input_para& i) { i.noncolin = true; },
        [](Input_para& i) { i.td_stype = 1; },
        [](Input_para& i) { i.kpar = 2; },
        [](Input_para& i) { i.bndpar = 2; },
        [](Input_para& i) { i.td_quasistatic_compensation = true; },
        [](Input_para& i) { i.td_compensation_adaptive = true; },
        [](Input_para& i) { i.td_kpoint_symmetry = true; },
        [](Input_para& i) { i.init_wfc = "file"; },
        [](Input_para& i) { i.init_vecpot_file = true; },
        [](Input_para& i) { i.mdp.md_restart = true; },
        [](Input_para& i) { i.mdp.md_type = "npt"; },
    };
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_endpoint_predictor") { continue; }
        found = true;
        const auto item = entry.second;
        for (const auto& fault : faults)
        {
            configure_pt_compensation(input);
            input.td_endpoint_predictor = true;
            fault(input);
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_endpoint_predictor = false;
            item.check_value(item,parameters);
            input = Input_para();
        }
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, PtEvaluationModeDefaultsToFullAndRequiresExplicitModelEnablement)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    Input_para& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_EQ(input.td_pt_evaluation,"full");
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_pt_evaluation") { continue; }
        found = true;
        auto item = entry.second;
        item.check_value(item,parameters);
        item.str_values = {"model"};
        item.read_value(item,parameters);
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        configure_pt_compensation(input);
        item.check_value(item,parameters);
        item.get_final_value(item,parameters);
        EXPECT_EQ(item.final_value.str(),"model");
        item.str_values = {"single_stage"};
        item.read_value(item,parameters);
        item.check_value(item,parameters);
        EXPECT_EQ(input.td_pt_evaluation,"single_stage");
        input.td_pt_compensation = false;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        item.str_values = {"interaction_picture"};
        item.read_value(item,parameters);
        EXPECT_EQ(input.td_pt_evaluation,"interaction_picture");
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_pt_compensation = true;
        item.check_value(item,parameters);
        item.str_values = {"interaction_lobatto"};
        item.read_value(item,parameters);
        EXPECT_EQ(input.td_pt_evaluation,"interaction_lobatto");
        item.check_value(item,parameters);
        item.str_values = {"interaction_lobatto_predict"};
        item.read_value(item,parameters);
        input.td_endpoint_predictor = false;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_endpoint_predictor = true;
        item.check_value(item,parameters);
        input.td_pt_compensation = false;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_pt_compensation = true;
        for (const std::string invalid : {"bad","FULL","Model",""})
        {
            input.td_pt_evaluation = invalid;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        for (const std::vector<std::string> invalid : {std::vector<std::string>{},
                 std::vector<std::string>{"full","model"}})
        {
            item.str_values = invalid;
            EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        const auto metadata = ModuleIO::ParameterHelp::get_metadata(entry.first);
        EXPECT_EQ(metadata.default_value,"full");
        EXPECT_EQ(metadata.description,item.description);
        EXPECT_EQ(metadata.availability,item.get_availability());
        std::ostringstream help;
        ASSERT_TRUE(ModuleIO::ParameterHelp::show_parameter_help(entry.first,help));
        EXPECT_NE(help.str().find("td_pt_model_thr"),std::string::npos);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, PtModelToleranceParsesRejectsMalformedTokensAndEnforcesMode)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    Input_para& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_DOUBLE_EQ(input.td_pt_model_thr,1e-9);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_pt_model_thr") { continue; }
        found = true;
        auto item = entry.second;
        item.check_value(item,parameters);
        configure_pt_compensation(input);
        input.td_pt_evaluation = "model";
        for (const std::string value : {"1e-8","1e-9","1e-10"})
        {
            item.str_values = {value};
            item.read_value(item,parameters);
            item.check_value(item,parameters);
            EXPECT_DOUBLE_EQ(input.td_pt_model_thr,std::stod(value));
        }
        item.get_final_value(item,parameters);
        EXPECT_DOUBLE_EQ(std::stod(item.final_value.str()),1e-10);
        for (const double invalid : {-1.0,0.0,1.0,std::numeric_limits<double>::infinity(),
                                     std::numeric_limits<double>::quiet_NaN()})
        {
            input.td_pt_model_thr = invalid;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        for (const std::vector<std::string> invalid : {std::vector<std::string>{},
                 std::vector<std::string>{"bad"},std::vector<std::string>{"1e-9junk"},
                 std::vector<std::string>{"1e-9","1e-10"}})
        {
            item.str_values = invalid;
            EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        input.td_pt_model_thr = 1e-10;
        input.td_pt_evaluation = "full";
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_pt_evaluation = "model";
        input.td_pt_compensation = false;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_pt_model_thr = 1e-9;
        item.check_value(item,parameters);
        const auto metadata = ModuleIO::ParameterHelp::get_metadata(entry.first);
        EXPECT_EQ(metadata.default_value,"1e-9");
        EXPECT_EQ(metadata.description,item.description);
        EXPECT_EQ(metadata.availability,item.get_availability());
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, PtModelBudgetRejectsMalformedIntegersAndEnforcesMode)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    Input_para& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_EQ(input.td_pt_model_nmax,20);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_pt_model_nmax") { continue; }
        found = true;
        auto item = entry.second;
        item.check_value(item,parameters);
        configure_pt_compensation(input);
        input.td_pt_evaluation = "model";
        item.str_values = {"1"};
        item.read_value(item,parameters);
        EXPECT_EQ(input.td_pt_model_nmax,1);
        item.check_value(item,parameters);
        item.get_final_value(item,parameters);
        EXPECT_EQ(item.final_value.str(),"1");
        for (const int invalid : {-1,0,100001})
        {
            input.td_pt_model_nmax = invalid;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        for (const std::vector<std::string> invalid : {std::vector<std::string>{},
                 std::vector<std::string>{"bad"},std::vector<std::string>{"1junk"},
                 std::vector<std::string>{"1.2"},std::vector<std::string>{"99999999999999999999999"},
                 std::vector<std::string>{"1","2"}})
        {
            item.str_values = invalid;
            EXPECT_EXIT(item.read_value(item,parameters),testing::ExitedWithCode(1),"");
        }
        input.td_pt_model_nmax = 2;
        input.td_pt_evaluation = "full";
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_pt_evaluation = "model";
        input.td_pt_compensation = false;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_pt_model_nmax = 20;
        item.check_value(item,parameters);
        const auto metadata = ModuleIO::ParameterHelp::get_metadata(entry.first);
        EXPECT_EQ(metadata.default_value,"20");
        EXPECT_EQ(metadata.description,item.description);
        EXPECT_EQ(metadata.availability,item.get_availability());
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, PtCompensationCannotCombineWithLegacyOrAdaptive)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    configure_pt_compensation(input);
    bool found_pt = false;
    bool found_old = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first == "td_pt_compensation")
        {
            found_pt=true;
            const auto& item=entry.second;
            input.td_quasistatic_compensation=true;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_quasistatic_compensation=false;
            input.td_compensation_adaptive=true;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_compensation_adaptive=false;
            item.check_value(item,parameters);
        }
        if (entry.first == "td_quasistatic_compensation")
        {
            found_old=true;
            const auto& item=entry.second;
            configure_quasistatic_compensation(input);
            input.td_pt_compensation=true;
            EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
            input.td_pt_compensation=false;
            item.check_value(item,parameters);
            configure_pt_compensation(input);
        }
    }
    EXPECT_TRUE(found_pt);
    EXPECT_TRUE(found_old);
}
