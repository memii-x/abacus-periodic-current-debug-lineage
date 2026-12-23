#include "source_io/module_parameter/read_input.h"
#include "source_io/module_restart/td_generation.h"
#include "source_lcao/module_rt/native_restart_contract.h"
#include "source_lcao/module_rt/spinor_policy.h"
#include "source_lcao/module_rt/zone_policy.h"
#include <gtest/gtest.h>
#include <string>
#include <vector>

static Input_para full_zone_spinor_input()
{
    Input_para input;
    input.shg_imag_time = true;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.td_stype = 2;
    input.device = "cpu";
    input.ks_solver = "scalapack_gvx";
    input.kpar = 1;
    input.bndpar = 1;
    input.nspin = 4;
    input.lspinorb = true;
    input.dft_plus_u = 1;
    input.out_current = 2;
    input.dft_functional = "pbe";
    input.td_orthonormalize = true;
    input.propagator = 3;
    input.init_wfc = "file";
    input.init_wfc_file_format = "binary";
    input.init_chg = "atomic";
    input.out_wfc_lcao = 2;
    input.out_app_flag = false;
    input.out_freq_td = 1;
    input.chg_extrap = "first-order";
    input.mdp.md_nstep = 4;
    input.mdp.md_type = "nve";
    input.td_vext = true;
    input.td_tstart = 0;
    input.td_tend = 4;
    input.td_ttype = {3, 0, 3};
    input.td_heavi_t0 = {10, 10};
    input.mdp.md_restartfreq = 1;
    input.symmetry = "-1";
    input.fixed_atoms = false;
    input.cal_force = true;
    return input;
}

TEST(ReadInpTDDFT, OrdinarySpinorRestartIsIndependentOfBias)
{
    auto input = full_zone_spinor_input();
    input.smearing_method = "fixed";
    input.td_ttype = {5};
    input.td_heavi_t0.clear();
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(input));
    input.shg_imag_time = false;
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(input));
    input.dft_plus_u = 0;
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary_spinor(input));
    input.init_chg = "file";
    input.mdp.md_restart = true;
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary_spinor(input));
    EXPECT_FALSE(ModuleRT::native_mobile_restart(input));
    input.td_orthonormalize = false;
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(input));
    input.td_orthonormalize = true;
    input.ocp = true;
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(input));
}

TEST(ReadInpTDDFT, MobileSeedUsesAbsoluteClockAndAlignedCheckpoints)
{
    auto input = full_zone_spinor_input();
    input.estep_per_md = 5;
    input.mdp.md_nstep = 801;
    input.mdp.md_restartfreq = 200;
    input.out_freq_td = 1000;
    input.td_ion_release_step = 3000;
    input.td_tend = 4000;
    input.td_heavi_t0 = {4001, 4001};
    EXPECT_TRUE(ModuleRT::native_imaginary_seed(input));
    EXPECT_TRUE(ModuleRT::mobile_ions_held(input, 600));
    EXPECT_FALSE(ModuleRT::mobile_ions_held(input, 601));
    input.mdp.md_restart = true;
    EXPECT_FALSE(ModuleRT::native_imaginary_seed(input));
    EXPECT_TRUE(ModuleRT::native_mobile_restart(input));
    input.td_ion_release_step = 3001;
    EXPECT_FALSE(ModuleRT::native_mobile_restart(input));
    input.td_ion_release_step = 0;
    EXPECT_FALSE(ModuleRT::mobile_ions_held(input, 1));
    input.mdp.md_restartfreq = 199;
    EXPECT_FALSE(ModuleRT::native_mobile_restart(input));
    input.mdp.md_restartfreq = 200;
    input.td_tend = 3999;
    EXPECT_FALSE(ModuleRT::native_mobile_restart(input));
    input.td_tend = 4000;
    input.td_heavi_t0[1] = 4000;
    EXPECT_FALSE(ModuleRT::native_mobile_restart(input));
    input.estep_per_md = 0;
    EXPECT_FALSE(ModuleRT::native_mobile_restart(input));
}

TEST(ReadInpTDDFT, ImaginarySeedUsesFullZoneWithBiasAndGaussianLight)
{
    auto input = full_zone_spinor_input();
    input.td_fixed_sewing_frame = true;
    input.symmetry = "1";
    input.cal_force = false;
    input.mdp.dump_force = false;
    EXPECT_TRUE(ModuleRT::native_fixed_frame_imaginary_seed(input));
    input.td_kpoint_symmetry = true;
    EXPECT_FALSE(ModuleRT::native_imaginary_seed(input));
    input.td_kpoint_symmetry = false;
    input.td_fixed_sewing_frame = false;
    input.symmetry = "-1";
    input.fixed_atoms = false;
    input.cal_force = true;
    input.mdp.dump_force = true;
    EXPECT_TRUE(ModuleRT::native_imaginary_seed(input));
    EXPECT_FALSE(ModuleRT::native_fixed_frame_imaginary_seed(input));
    input.mdp.md_restart = true;
    EXPECT_FALSE(ModuleRT::native_imaginary_seed(input));
    input.mdp.md_restart = false;
    input.td_heavi_t0[1] = 3;
    EXPECT_FALSE(ModuleRT::native_imaginary_seed(input));
    input.td_heavi_t0[1] = 10;
    input.td_ttype[1] = 5;
    EXPECT_FALSE(ModuleRT::native_imaginary_seed(input));
}

TEST(ReadInpTDDFT, ExplicitImaginaryTimeConfirmationsOverrideTheIonicDefault)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_EQ(parameters.inp.shg_imag_consecutive, 2);
    EXPECT_FALSE(parameters.inp.shg_imag_consecutive_explicit);
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first == "shg_imag_consecutive")
        {
            auto item = entry.second;
            item.str_values = {"2"};
            item.read_value(item, parameters);
            EXPECT_TRUE(parameters.inp.shg_imag_consecutive_explicit);
            EXPECT_EQ(parameters.inp.shg_imag_consecutive, 2);
            return;
        }
    }
    FAIL() << "Missing shg_imag_consecutive input item";
}

TEST(ReadInpTDDFT, ImaginaryTimeInitialScfCanBeSkipped)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    EXPECT_FALSE(parameters.inp.shg_imag_skip_init_scf);
    const auto& items = reader.get_input_lists();
    for (const auto& entry : items)
    {
        if (entry.first == "shg_imag_skip_init_scf")
        {
            auto item = entry.second;
            EXPECT_EQ(item.type, "Boolean");
            EXPECT_EQ(item.default_value, "False");
            item.str_values = {"1"};
            item.read_value(item, parameters);
            EXPECT_TRUE(parameters.inp.shg_imag_skip_init_scf);
            item.str_values = {"0"};
            item.read_value(item, parameters);
            EXPECT_FALSE(parameters.inp.shg_imag_skip_init_scf);
            return;
        }
    }
    FAIL() << "Missing shg_imag_skip_init_scf input item";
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

TEST(ReadInpTDDFT, SewingDiagnosticsIsReadOnlyExplicitOptIn)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_FALSE(input.td_sewing_diagnostics);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first!="td_sewing_diagnostics") { continue; }
        found=true;
        auto item=entry.second;
        EXPECT_EQ(item.type,"Boolean");
        EXPECT_EQ(item.default_value,"False");
        EXPECT_NE(item.description.find("read-only"),std::string::npos);
        item.check_value(item,parameters);
        item.str_values={"true"};
        item.read_value(item,parameters);
        EXPECT_TRUE(input.td_sewing_diagnostics);
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.td_fixed_sewing_frame=true;
        item.check_value(item,parameters);
        item.str_values={"false"};
        item.read_value(item,parameters);
        EXPECT_FALSE(input.td_sewing_diagnostics);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, SewingTimingIsLightweightExplicitOptIn)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_FALSE(input.td_sewing_timing);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_sewing_timing") { continue; }
        found = true;
        EXPECT_EQ(entry.second.type, "Boolean");
        EXPECT_EQ(entry.second.default_value, "False");
        EXPECT_NE(entry.second.description.find("small"), std::string::npos);
        auto item = entry.second;
        item.check_value(item, parameters);
        item.str_values = {"true"};
        item.read_value(item, parameters);
        EXPECT_TRUE(input.td_sewing_timing);
        EXPECT_FALSE(input.td_sewing_diagnostics);
        EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        input.td_fixed_sewing_frame = true;
        item.check_value(item, parameters);
        input.td_fixed_sewing_frame = false;
        input.td_kpoint_symmetry = true;
        item.check_value(item, parameters);
        item.str_values = {"false"};
        item.read_value(item, parameters);
        EXPECT_FALSE(input.td_sewing_timing);
    }
    EXPECT_TRUE(found);
}

TEST(ReadInpTDDFT, FixedSewingFrameIsExplicitExperimentalOptIn)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    EXPECT_FALSE(input.td_fixed_sewing_frame);
    bool found = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "td_fixed_sewing_frame") { continue; }
        found = true;
        EXPECT_EQ(entry.second.type,"Boolean");
        EXPECT_EQ(entry.second.default_value,"False");
        EXPECT_NE(entry.second.description.find("experimental"),std::string::npos);
        auto item = entry.second;
        item.str_values = {"true"};
        item.read_value(item,parameters);
        EXPECT_TRUE(input.td_fixed_sewing_frame);
        input.basis_type = "lcao";
        input.esolver_type = "tddft";
        input.calculation = "md";
        input.td_stype = 2;
        input.device = "cpu";
        input.propagator = 3;
        input.td_orthonormalize = true;
        item.check_value(item,parameters);
        input.nspin = 2;
        item.check_value(item,parameters);
        input.nspin = 4;
        item.check_value(item,parameters);
        input.mdp.md_type = "npt";
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.mdp.md_type = "msst";
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.mdp.md_type = "nvt";
        input.init_vecpot_file = true;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.init_vecpot_file = false;
        input.propagator = 0;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        input.propagator = 3;
        input.td_orthonormalize = false;
        EXPECT_EXIT(item.check_value(item,parameters),testing::ExitedWithCode(1),"");
        item.str_values = {"false"};
        item.read_value(item,parameters);
        item.check_value(item,parameters);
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

TEST(ReadInpTDDFT, ImaginarySeedAllowsRelaxAndKeepsExplicitFieldUnits)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    input.shg_imag_time = true;
    input.basis_type = "lcao";
    input.esolver_type = "ksdft";
    input.calculation = "relax";
    input.nspin = 4;
    input.symmetry = "-1";
    input.kpar = 1;
    input.device = "cpu";
    input.cal_stress = false;
    input.td_stype = 0;
    input.out_wfc_lcao = 2;
    input.out_app_flag = false;
    EXPECT_FALSE(input.shg_imag_debug);
    EXPECT_EQ(input.shg_imag_field_unit, "au");
    bool seed = false;
    bool units = false;
    for (const auto& entry : reader.get_input_lists())
    {
        const auto& item = entry.second;
        if (entry.first == "shg_imag_time")
        {
            seed = true;
            item.check_value(item, parameters);
            input.symmetry = "1";
            item.check_value(item, parameters);
            input.symmetry = "0";
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
            input.symmetry = "-1";
            input.out_app_flag = true;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
            input.out_app_flag = false;
        }
        if (entry.first == "shg_imag_field_unit")
        {
            units = true;
            input.shg_imag_field_unit = "V/Angstrom";
            item.check_value(item, parameters);
            input.shg_imag_field_unit = "Ry";
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
    }
    EXPECT_TRUE(seed);
    EXPECT_TRUE(units);
}

TEST(ReadInpTDDFT, SpinorAndFixedFrameLayoutsCoverPbesolAndRejectExxAndTau)
{
    auto spinor = full_zone_spinor_input();
    spinor.smearing_method = "fixed";
    spinor.dft_functional = "PBEsol";
    EXPECT_TRUE(ModuleRT::imaginary_rt_layout(spinor));

    spinor.mixing_tau = true;
    EXPECT_FALSE(ModuleRT::imaginary_rt_layout(spinor));
    spinor.mixing_tau = false;
    spinor.dft_functional = "scan";
    EXPECT_FALSE(ModuleRT::imaginary_rt_layout(spinor));
    spinor.dft_functional = "hse";
    EXPECT_FALSE(ModuleRT::imaginary_rt_layout(spinor));

    spinor.shg_imag_time = false;
    spinor.dft_plus_u = 0;
    spinor.dft_functional = "PBEsol";
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary_spinor(spinor));
    // Noncollinear spinor without SOC shares the same 4-component archival contract.
    spinor.lspinorb = false;
    spinor.noncolin = true;
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary_spinor(spinor));
    // Collinear-z spinor without SOC/noncolin stays excluded.
    spinor.noncolin = false;
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(spinor));
    // SOC without noncolin remains enabled.
    spinor.lspinorb = true;
    EXPECT_TRUE(ModuleIO::TDGeneration::ordinary_spinor(spinor));
    // Onsite +U stays excluded from ordinary spinor archival contract.
    spinor.dft_plus_u = 1;
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(spinor));
    spinor.dft_plus_u = 0;
    spinor.mixing_tau = true;
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(spinor));
    spinor.mixing_tau = false;
    spinor.dft_functional = "hse";
    EXPECT_FALSE(ModuleIO::TDGeneration::ordinary_spinor(spinor));

    Input_para fixed;
    fixed.device = "cpu";
    fixed.precision = "double";
    fixed.gint_precision = "double";
    fixed.basis_type = "lcao";
    fixed.esolver_type = "tddft";
    fixed.calculation = "md";
    fixed.td_stype = 2;
    fixed.nspin = 1;
    fixed.kpar = 1;
    fixed.bndpar = 1;
    fixed.propagator = 3;
    fixed.td_orthonormalize = true;
    fixed.td_orthonormalize_every = 1;
    fixed.td_fixed_sewing_frame = true;
    fixed.symmetry = "1";
    fixed.ks_solver = "scalapack_gvx";
    // Match the MD default after ReadInput resolves chg_extrap.
    fixed.chg_extrap = "second-order";
    fixed.dft_functional = "PBEsol";
    EXPECT_TRUE(ModuleRT::native_fixed_frame_io_supported(fixed));
    fixed.mixing_tau = true;
    EXPECT_FALSE(ModuleRT::native_fixed_frame_io_supported(fixed));
    fixed.mixing_tau = false;
    fixed.dft_functional = "scan";
    EXPECT_FALSE(ModuleRT::native_fixed_frame_io_supported(fixed));
    fixed.dft_functional = "hse";
    fixed.cal_force = false;
    fixed.mdp.dump_force = false;
    EXPECT_TRUE(ModuleRT::native_fixed_frame_io_supported(fixed));
    fixed.cal_force = true;
    EXPECT_FALSE(ModuleRT::native_fixed_frame_io_supported(fixed));
}

TEST(ReadInpTDDFT, SmearingMethodValidationMatchesOccupyAliasesAndRejectsMp3)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameters;
    auto& input = const_cast<Input_para&>(parameters.inp);
    bool checked = false;
    for (const auto& entry : reader.get_input_lists())
    {
        if (entry.first != "smearing_method")
        {
            continue;
        }
        checked = true;
        const auto& item = entry.second;
        const std::vector<std::string> accepted = {"gauss",
                                                   "gaussian",
                                                   "fd",
                                                   "fermi-dirac",
                                                   "fixed",
                                                   "mp",
                                                   "methfessel-paxton",
                                                   "mp2",
                                                   "marzari-vanderbilt",
                                                   "cold",
                                                   "mv"};
        for (const auto& method : accepted)
        {
            input.smearing_method = method;
            item.check_value(item, parameters);
        }
        for (const std::string& rejected : {"mp3", "mp3marzari-vanderbilt", "unknown"})
        {
            input.smearing_method = rejected;
            EXPECT_EXIT(item.check_value(item, parameters), testing::ExitedWithCode(1), "");
        }
    }
    EXPECT_TRUE(checked);
}

TEST(ReadInpTDDFT, SpinorPolicyDecouplesMechanismsAcrossObservables)
{
    namespace sp = module_rt::spinor_policy;
    for (const bool lspinorb : {false, true})
    {
        for (const bool noncolin : {false, true})
        {
            const bool spinor_basis = sp::spinor_wavefunction(4, lspinorb, noncolin);
            const bool noncollinear_mag = sp::noncollinear_magnetization(4, noncolin);
            EXPECT_EQ(spinor_basis, lspinorb || noncolin);
            EXPECT_EQ(noncollinear_mag, noncolin);
            // PauliGrid and 4-channel DensityPredictor strictly require domag (noncolin=true),
            // keeping z-only SOC (noncolin=false, lspinorb=true -> domag_z=true) distinct.
            EXPECT_EQ(sp::pauli_grid(true, false, noncollinear_mag, true, false, false, false), noncollinear_mag);
            EXPECT_EQ(sp::density_predictor(noncollinear_mag, 20, false, true, false, 0, 0), noncollinear_mag);
            // Two-component spinor basis gates cover both SOC and non-SOC noncollinear spinors,
            // while rejecting collinear-z nspin=4 (lspinorb=false, noncolin=false).
            EXPECT_EQ(sp::position_sharing(true, false, spinor_basis, true, true, false, false), spinor_basis);
            EXPECT_EQ(sp::zone_propagation(spinor_basis, true, true, true, true, true), spinor_basis);
            EXPECT_EQ(sp::zone_readout(spinor_basis, true, true, true, true), spinor_basis);
        }
    }

    // Orthogonal observable and output switches only govern per-step host DMK demand,
    // never killing PauliGrid, DensityPredictor, ZoneStep, or Handoff::Fast.
    for (const bool out_mul : {false, true})
    {
        for (const bool out_dmk : {false, true})
        {
            for (const int out_freq_td : {0, 5})
            {
                for (const bool periodic_due : {false, true})
                {
                    for (const bool final_substep : {false, true})
                    {
                        const bool due = sp::host_dmk_due(
                            out_freq_td, periodic_due, out_mul, out_dmk,
                            false, false, true, final_substep);
                        const bool ctrl_due = (out_freq_td == 0) || periodic_due;
                        const bool expected_due = final_substep || (ctrl_due && (out_mul || out_dmk));
                        EXPECT_EQ(due, expected_due);

                        for (const int out_current : {0, 1, 2})
                        {
                            const bool fast = out_current != 1;
                            const bool reads_or_absent = (out_current == 2) || (out_current == 0);
                            const bool deferred = sp::defer_host_dmk(
                                true, fast, !final_substep, reads_or_absent, due);
                            EXPECT_EQ(deferred, fast && !final_substep && !expected_due);
                        }
                    }
                }
            }
        }
    }

    // Negative boundaries remain strictly guarded.
    EXPECT_FALSE(sp::pauli_grid(true, false, true, true, false, true, false));   // EXX
    EXPECT_FALSE(sp::pauli_grid(true, false, true, true, false, false, true));   // tau
    EXPECT_FALSE(sp::density_predictor(true, 20, true, true, false, 0, 0));      // split / moving
    EXPECT_FALSE(sp::density_predictor(true, 3, false, true, false, 0, 0));      // estep_max < 4
    EXPECT_FALSE(sp::density_predictor(true, 20, false, false, false, 0, 0));    // open SCF state (+U/EXX/tau)
    EXPECT_FALSE(sp::zone_propagation(true, true, true, true, false, true));     // non-fixed occupations / ocp
    EXPECT_FALSE(sp::zone_propagation(true, true, true, true, true, false));     // +U / EXX / tau / deepks
    EXPECT_FALSE(sp::zone_readout(true, true, true, true, false));               // legacy +U (not in H(R))
}

TEST(ReadInpTDDFT, Batch2OperatorTraitsStaticOnsiteUAndPositiveSmearing)
{
    namespace zp = module_rt::zone_policy;
    // Live XC traits: LDA (1) and GGA (2) without EXX/ked/Laplacian/mixing_tau pass;
    // mGGA (3), hybrid (4), hybrid-mGGA (5), none (0), and any extra operator fail.
    EXPECT_TRUE(zp::semilocal_operator(1, false, false, false, false));
    EXPECT_TRUE(zp::semilocal_operator(2, false, false, false, false));
    for (const int bad_type : {0, 3, 4, 5})
    {
        EXPECT_FALSE(zp::semilocal_operator(bad_type, false, false, false, false));
    }
    EXPECT_FALSE(zp::semilocal_operator(2, true, false, false, false));
    EXPECT_FALSE(zp::semilocal_operator(2, false, true, false, false));
    EXPECT_FALSE(zp::semilocal_operator(2, false, false, true, false));
    EXPECT_FALSE(zp::semilocal_operator(2, false, false, false, true));

    // Static onsite +U (dft_plus_u==1) vs legacy dft_plus_u==2 and stateful U modes.
    EXPECT_TRUE(zp::static_onsite_u(1, false, 0.0, 0, false));
    EXPECT_FALSE(zp::static_onsite_u(0, false, 0.0, 0, false));
    EXPECT_FALSE(zp::static_onsite_u(2, false, 0.0, 0, false));
    EXPECT_FALSE(zp::static_onsite_u(1, true, 0.0, 0, false));
    EXPECT_FALSE(zp::static_onsite_u(1, false, 0.5, 0, false));
    EXPECT_FALSE(zp::static_onsite_u(1, false, 0.0, 1, false));
    EXPECT_FALSE(zp::static_onsite_u(1, false, 0.0, 0, true));

    // Non-negative smearing allows Gaussian/FD/MV frozen positive weights; excludes MP.
    for (const char* name : {"gauss", "gaussian", "fd", "fermi-dirac", "mv", "cold", "marzari-vanderbilt"})
    {
        EXPECT_TRUE(zp::nonnegative_smearing(name));
        EXPECT_TRUE(zp::frozen_positive_smearing(name, 1, true, true));
    }
    for (const char* rejected : {"mp", "methfessel-paxton", "mp2", "fixed"})
    {
        EXPECT_FALSE(zp::nonnegative_smearing(rejected));
        EXPECT_FALSE(zp::frozen_positive_smearing(rejected, 1, true, true));
    }
}
