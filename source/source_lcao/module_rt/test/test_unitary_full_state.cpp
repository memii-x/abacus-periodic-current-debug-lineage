#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_lcao/module_rt/native_restart_contract.h"
#include "source_base/parallel_2d.h"
#include "source_base/parallel_reduce.h"
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <utility>

namespace
{
Input_para native_restart_input()
{
    Input_para input;
    input.device = "cpu";
    input.precision = "double";
    input.gint_precision = "double";
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.symmetry = "1";
    input.dft_functional = "pbesol";
    input.ks_solver = "genelpa";
    input.td_fixed_sewing_frame = true;
    input.td_stype = 2;
    input.propagator = 3;
    input.td_orthonormalize = true;
    input.td_orthonormalize_every = 1;
    input.chg_extrap = "first-order";
    input.init_wfc = "file";
    input.init_wfc_file_format = "binary";
    input.mdp.md_restart = true;
    return input;
}
}

TEST(NativeFixedFrameRestart, BinaryWavefunctionsAndNativeFieldCanUseFullOrReducedMap)
{
    auto input = native_restart_input();
    for (const bool reduced : {false, true})
    {
        input.td_kpoint_symmetry = reduced;
        EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
        EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    }
    for (const std::string method : {"none", "first-order", "second-order"})
    {
        input.chg_extrap = method;
        EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
        EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    }
}

TEST(NativeFixedFrameRestart, SpinorHubbardSupportsFullAndReducedWithAStableOnsiteConfiguration)
{
    auto input = native_restart_input();
    input.nspin = 4;
    input.lspinorb = true;
    input.dft_plus_u = 1;
    input.cal_force = false;
    input.mdp.dump_force = false;
    input.out_current = 2;
    for (const bool reduced : {false, true})
    {
        input.td_kpoint_symmetry = reduced;
        EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
        EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    }
    auto unsupported = input;
    unsupported.dft_plus_u = 2;
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(unsupported));
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(unsupported, false), nullptr);
    unsupported = input;
    unsupported.out_current = 1;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(unsupported, false), nullptr);
    unsupported = input;
    unsupported.occ_mat_ctrl = 1;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(unsupported, false), nullptr);
    unsupported = input;
    unsupported.td_fixed_sewing_frame = false;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(unsupported, false), nullptr);
}

TEST(NativeFixedFrameRestart, IncompleteOrLowPrecisionRestartCannotPassTheConsumerGate)
{
    auto input = native_restart_input();
    input.init_wfc_file_format = "txt";
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.mdp.md_restart = false;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.init_wfc = "atomic";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.nspin = 2;
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.td_fixed_sewing_frame = false;
    input.td_kpoint_symmetry = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.gint_precision = "single";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.init_vecpot_file = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.chg_extrap = "unsupported-order";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
}

TEST(NativeFixedFrameRestart, WavefunctionOutputIsNarrowAndOtherUnsupportedPhysicsRemainClosed)
{
    auto input = native_restart_input();
    input.mdp.md_restart = false;
    input.init_wfc = "atomic";
    input.init_wfc_file_format.clear();
    input.out_freq_td = 20;
    input.out_wfc_lcao = 2;
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input.out_wfc_lcao = 1;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input.out_wfc_lcao = 2;
    input.dft_functional = "hse";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.dft_plus_u = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.cal_stress = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.restart_save = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
    input = native_restart_input();
    input.init_chg = "dm";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, false), nullptr);
}

TEST(UnitaryExxConsumer, FixedFrameHseSupportsScalarAndSpinorComplexExchange)
{
    Input_para input;
    input.td_fixed_sewing_frame = true;
    input.dft_functional = "hse";
    input.nspin = 1;
    input.cal_force = false;
    input.mdp.dump_force = false;
    for (const bool reduced : {false, true})
    {
        input.td_kpoint_symmetry = reduced;
        EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    }
    input.nspin = 4;
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.cal_force = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.cal_force = false;
    input.mdp.dump_force = true;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.mdp.dump_force = false;
    input.nspin = 2;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.nspin = 1;
    input.exx_real_number = "1";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.exx_real_number = "0";
    input.dft_functional = "pbe0";
    input.exx_singularity_correction = "spencer";
    EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.exx_singularity_correction = "massidda";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.exx_singularity_correction = "default";
    input.dft_functional = "b3lyp";
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
    input.dft_functional = "hse";
    input.td_fixed_sewing_frame = false;
    EXPECT_NE(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
}

TEST(BerryOccupationCompatibility, RecordedAlAsAndMoS2WeightsRemainUnchanged)
{
    for (const int spin : {1, 2})
    {
        for (const bool alas : {false, true})
        {
            const int occupied = alas ? 36 : 13;
            const double full = alas ? 0.002 : 0.01388888888888892;
            const double valence = alas ? 0.001999999656999727 : 0.01388888883756510;
            const double tail = alas ? 8.617636815255730e-10 : 0.0;
            ModuleBase::matrix weights(1, occupied + 1);
            for (int band = 0; band < occupied; ++band) { weights(0, band) = full; }
            weights(0, occupied - 1) = valence;
            weights(0, occupied) = tail;
            const ModuleBase::matrix before(weights);
            const std::vector<double> wk = {full};
            const double electrons = 2.0 * occupied;
            const auto descriptor = ModuleRT::classify_berry_occupations(weights, wk, electrons, spin, 1e-12);
            EXPECT_TRUE(descriptor.supported());
            EXPECT_EQ(descriptor.occupied_bands, occupied);
            EXPECT_EQ(descriptor.kind, ModuleRT::BerryOccupationKind::LeadingBandManifold);
            for (int band = 0; band <= occupied; ++band)
            {
                EXPECT_DOUBLE_EQ(weights(0, band), before(0, band));
            }
        }
    }
}

TEST(BerryOccupationCompatibility, InvalidMetadataStillRejected)
{
    ModuleBase::matrix weights(1, 2);
    weights(0, 0) = 1.0;
    weights(0, 1) = 0.0;
    const std::vector<double> wk = {1.0};
    EXPECT_TRUE(ModuleRT::valid_insulating_berry_weights(weights, wk, 2.0, 1, 1e-12));
    EXPECT_FALSE(ModuleRT::classify_berry_occupations(weights, wk, 6.0, 1, 1e-12).supported());
    weights(0, 1) = -1e-10;
    EXPECT_FALSE(ModuleRT::classify_berry_occupations(weights, wk, 2.0, 1, 1e-12).supported());
    weights(0, 1) = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(ModuleRT::classify_berry_occupations(weights, wk, 2.0, 1, 1e-12).supported());
}

TEST(UnitaryFullState, IdentityFullBzMapIsStrictlyRecognized)
{
    K_Vectors representatives;
    const ModuleBase::Vector3<double> first(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> second(0.25, 0.0, 0.0);
    representatives.kstars.resize(2);
    representatives.kstars[0].emplace(0, first);
    representatives.kstars[1].emplace(0, second);

    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {first, second};
    mapping.full_weights = {0.5, 0.5};
    mapping.representative_points = mapping.full_points;
    mapping.representative_indices = {0, 1};
    mapping.member_operations = {0, 0};
    mapping.restoration_indices = {0, 1};
    mapping.star_sizes = {1, 1};
    mapping.permitted_operations = {0};
    EXPECT_TRUE(ModuleRT::is_identity_full_bz_map(representatives, mapping));

    mapping.member_operations[1] = 1;
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.member_operations[1] = 0;
    mapping.permitted_operations = {0, 1};
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));

    // An unreduced point count is not sufficient for the full-BZ bypass.
    mapping.permitted_operations = {0};
    mapping.restoration_indices = {1, 0};
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.restoration_indices = {0, 1};
    mapping.representative_indices = {1, 0};
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.representative_indices = {0, 1};
    representatives.kstars[1][0] = first;
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    representatives.kstars[1][0] = second;
    mapping.full_weights[1] = -0.5;
    EXPECT_FALSE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
    mapping.full_weights[1] = 0.5;
    EXPECT_TRUE(ModuleRT::is_identity_full_bz_map(representatives, mapping));
}

namespace
{
K_Vectors::UnitaryStarMap identity_map(K_Vectors& representatives)
{
    const ModuleBase::Vector3<double> first(0.0, 0.0, 0.0);
    const ModuleBase::Vector3<double> second(0.25, 0.0, 0.0);
    representatives.kstars = {{{0, first}}, {{0, second}}};
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = {first, second};
    mapping.full_weights = {0.5, 0.5};
    mapping.representative_points = mapping.full_points;
    mapping.representative_indices = {0, 1};
    mapping.member_operations = {0, 0};
    mapping.restoration_indices = {0, 1};
    mapping.star_sizes = {1, 1};
    mapping.permitted_operations = {0};
    return mapping;
}

void identity_layouts(Parallel_2D& ao, Parallel_2D& coefficients, const int rows, const int bands)
{
#ifdef __MPI
    const int block_size = 1;
    ao.init(rows, rows, block_size, MPI_COMM_WORLD);
    coefficients.set(rows, bands, block_size, ao.blacs_ctxt);
#else
    ao.set_serial(rows, rows);
    coefficients.set_serial(rows, bands);
#endif
}
}

TEST(UnitaryFullState, IdentityTransfersPackedCoefficientsButCopiesLiveDensity)
{
    using Complex = std::complex<double>;
    // The rectangular coefficient layout differs from the AO layout. With
    // multiple ranks the one-band case also exercises empty coefficient blocks.
    for (const int rows : {1, 3})
    {
        Parallel_2D ao;
        Parallel_2D coefficients;
        const int bands = 1;
        identity_layouts(ao, coefficients, rows, bands);
        K_Vectors representatives;
        const auto mapping = identity_map(representatives);
        ModuleBase::matrix weights(2, bands);
        weights(0, 0) = 0.5;
        weights(1, 0) = 0.5;
        ModuleRT::UnitaryStateIdentity identity;
        identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
        identity.electronic_step = 7;
        identity.scf_iteration = 2;
        identity.source_version = 123;
        identity.sewing_generation = 456;
        identity.time = 0.7;
        identity.a_ha = {0.01, -0.02, 0.03};
        const std::size_t coefficient_size = coefficients.get_local_size();
        const std::size_t density_size = ao.get_local_size();
        const Complex coefficient_value(0.25, -0.75);
        const Complex density_value(0.125, 0.375);
        std::vector<const Complex*> packed_addresses;
        const auto capture = [&]() {
            std::vector<std::vector<Complex>> packed(2, std::vector<Complex>(coefficient_size, coefficient_value));
            std::vector<std::vector<Complex>> density(2, std::vector<Complex>(density_size, density_value));
            for (const auto& block : packed) { packed_addresses.push_back(block.data()); }
            auto state = ModuleRT::restore_identity_full_state(representatives, mapping,
                weights, std::move(packed), density, identity, ao, coefficients);
            if (density_size > 0)
            {
                EXPECT_NE(state.dmk()[0].data(), density[0].data());
                density[0][0] = Complex(9.0, 9.0);
            }
            return state;
        };
        // Both source containers have retired before reading the snapshot.
        const auto state = capture();
        EXPECT_EQ(state.restored_dm_gemm_calls(), 0U);
        EXPECT_EQ(state.restored_wfc_gemm_calls(), 0U);
        state.require_accepted();
        EXPECT_EQ(state.identity().source_version, identity.source_version);
        EXPECT_EQ(state.identity().sewing_generation, identity.sewing_generation);
        EXPECT_EQ(state.identity().electronic_step, identity.electronic_step);
        EXPECT_DOUBLE_EQ(state.identity().time, identity.time);
        for (int point = 0; point < 2; ++point)
        {
            if (coefficient_size > 0)
            {
                // Pointer equality verifies that this path does not replace the
                // removed deep copy with a second allocation of equal values.
                EXPECT_EQ(state.coefficients()[point].data(), packed_addresses[point]);
            }
            for (const auto value : state.coefficients()[point]) { EXPECT_EQ(value, coefficient_value); }
            for (const auto value : state.dmk()[point]) { EXPECT_EQ(value, density_value); }
        }
        // The contiguous consumer Psi remains a separate owning snapshot.
        int empty_row = coefficients.get_row_size() == 0;
#ifdef __MPI
        int any_empty_row = 0;
        Parallel_Reduce::reduce_comm(&empty_row, &any_empty_row, 1, MPI_MAX, ao.comm());
        empty_row = any_empty_row;
#endif
        if (!empty_row)
        {
            auto full_psi = ModuleRT::make_unitary_psi(state, ao, coefficients);
            if (coefficient_size > 0)
            {
                full_psi->fix_k(0);
                EXPECT_NE(full_psi->get_pointer(), state.coefficients()[0].data());
                EXPECT_EQ(full_psi->get_pointer()[0], coefficient_value);
                full_psi->get_pointer()[0] = Complex(8.0, 8.0);
                EXPECT_EQ(state.coefficients()[0][0], coefficient_value);
            }
        }
    }
}

TEST(UnitaryFullState, IdentityLvalueCoefficientsRemainIndependentForTwoSpinChannels)
{
    using Complex = std::complex<double>;
    Parallel_2D ao;
    Parallel_2D coefficients;
    const int rows = 3;
    const int bands = 2;
    identity_layouts(ao, coefficients, rows, bands);
    K_Vectors representatives;
    const auto mapping = identity_map(representatives);
    ModuleBase::matrix weights(4, bands);
    const Complex value(0.25, -0.5);
    std::vector<std::vector<Complex>> packed(4, std::vector<Complex>(coefficients.get_local_size(), value));
    std::vector<std::vector<Complex>> density(4, std::vector<Complex>(ao.get_local_size(), value));
    ModuleRT::UnitaryStateIdentity identity;
    identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
    const auto state = ModuleRT::restore_identity_full_state(representatives, mapping,
        weights, packed, density, identity, ao, coefficients);
    ASSERT_EQ(state.coefficients().size(), 4u);
    for (int point = 0; point < 4; ++point)
    {
        EXPECT_EQ(state.coefficients()[point], packed[point]);
        if (!packed[point].empty())
        {
            EXPECT_NE(state.coefficients()[point].data(), packed[point].data());
            packed[point][0] = Complex(7.0, 7.0);
            EXPECT_EQ(state.coefficients()[point][0], value);
        }
    }
}

TEST(UnitaryFullState, IdentityTransferRejectsNonidentityRoutingAndInvalidBlockSize)
{
    using Complex = std::complex<double>;
    Parallel_2D ao;
    Parallel_2D coefficients;
    const int rows = 3;
    const int bands = 1;
    identity_layouts(ao, coefficients, rows, bands);
    K_Vectors representatives;
    auto mapping = identity_map(representatives);
    ModuleBase::matrix weights(2, bands);
    std::vector<std::vector<Complex>> packed(2, std::vector<Complex>(coefficients.get_local_size()));
    const std::vector<std::vector<Complex>> density(2, std::vector<Complex>(ao.get_local_size()));
    ModuleRT::UnitaryStateIdentity identity;
    identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
    mapping.restoration_indices = {1, 0};
    EXPECT_THROW(ModuleRT::restore_identity_full_state(representatives, mapping,
        weights, packed, density, identity, ao, coefficients), std::invalid_argument);
    mapping.restoration_indices = {0, 1};
    mapping.star_sizes = {2, 1};
    EXPECT_THROW(ModuleRT::restore_identity_full_state(representatives, mapping,
        weights, packed, density, identity, ao, coefficients), std::invalid_argument);
    mapping.star_sizes = {1, 1};
    packed[0].push_back(Complex());
    EXPECT_THROW(ModuleRT::restore_identity_full_state(representatives, mapping,
        weights, std::move(packed), density, identity, ao, coefficients), std::invalid_argument);
}


TEST(NativeFixedFrameRestart, SpinorDiskIoUsesOneKSlotWithTwoSpinComponents)
{
    auto input = native_restart_input();
    input.nspin = 4;
    input.lspinorb = true;
    input.noncolin = true;
    for (const bool reduced : {false, true})
    {
        input.td_kpoint_symmetry = reduced;
        EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
        input.dft_functional = "hse";
        input.exx_real_number = "0";
        input.cal_force = false;
        input.mdp.dump_force = false;
        EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
        EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
        input.dft_functional = "pbe";
    }
    input.nspin = 1;
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
}

TEST(NativeFixedFrameRestart, ScalarNoForceHseSupportsNativeDiskIoOnly)
{
    auto input = native_restart_input();
    input.dft_functional = "hse";
    input.exx_real_number = "0";
    input.cal_force = false;
    input.mdp.dump_force = false;
    for (const bool reduced : {false, true})
    {
        input.td_kpoint_symmetry = reduced;
        for (const std::string order : {"none", "first-order", "second-order"})
        {
            input.chg_extrap = order;
            EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
            EXPECT_EQ(ModuleRT::unitary_consumer_rejection(input, true), nullptr);
        }
    }
    input.exx_real_number = "1";
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
    input.exx_real_number = "0";
    input.mdp.dump_force = true;
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
    input.mdp.dump_force = false;
    input.dft_functional = "pbe0";
    input.exx_singularity_correction = "spencer";
    EXPECT_TRUE(ModuleRT::native_fixed_frame_restart(input));
    input.exx_singularity_correction = "massidda";
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
    input.dft_functional = "b3lyp";
    EXPECT_FALSE(ModuleRT::native_fixed_frame_restart(input));
}
