#include "source_lcao/module_rt/response_solver_state.h"
#include "source_lcao/module_rt/response_memory_image.h"
#include "source_lcao/module_rt/response_k_branch.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_lcao/module_rt/real_space_hs_history.h"
#include "source_cell/unitcell.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_lcao/force_stress_lcao.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"

#include <gtest/gtest.h>
#include <cmath>
#include <memory>

namespace
{
using Complex = std::complex<double>;
int response_test_rank = 0;

// Native owners with synthetic numerical values. No SCF, eigensolve, force,
// field propagation, file restart, or material calculation is performed here.
class NativeStateFixture
{
  public:
    UnitCell cell;
    Input_para input;
    K_Vectors kpoints;
    Parallel_Orbitals layout;
    ModulePW::PW_Basis basis;
    Charge charge;
    elecstate::ElecState electronic;
    std::shared_ptr<elecstate::TDFieldManager> field;
    std::unique_ptr<psi::Psi<Complex>> psi;
    std::unique_ptr<psi::Psi<Complex>> previous;
    std::unique_ptr<module_dm::DensityMatrix<Complex, double>> density;
    hamilt::HContainer<double> h;
    hamilt::HContainer<double> s;
    module_rt::RealSpaceHSHistory<double> history;
    container::Tensor previous_h;
    container::Tensor previous_s;
    int atom_begins[2] = {0, 1};

    NativeStateFixture() : h(1), s(1)
    {
        cell.ntype = 1;
        cell.nat = 1;
        cell.atoms = new Atom[1];
        cell.set_atom_flag = true;
        cell.atoms[0].na = 1;
        cell.atoms[0].nw = 1;
        cell.atoms[0].label = "synthetic";
        cell.atoms[0].mbl = {ModuleBase::Vector3<int>()};
        cell.atoms[0].taud = {ModuleBase::Vector3<double>()};
        cell.lat0 = 1.0;
        cell.latvec = ModuleBase::Matrix3(1, 0, 0, 0, 1, 0, 0, 0, 1);
        input.nelec = 2.0;
        input.nbands = 2;
        input.dft_functional = "pbe";
        input.ks_solver = "genelpa";
        input.chg_extrap = "none";
        input.td_stype = 2;
        input.td_fixed_sewing_frame = true;
        input.propagator = 3;
        input.td_orthonormalize = true;
        input.td_orthonormalize_every = 1;
        input.td_dt = 0.05;
        input.td_ttype.clear();
        layout.set_serial(1, 1);
        layout.set_atomic_trace(atom_begins, 1, 1);
        kpoints.set_nks(2);
        kpoints.set_nkstot(2);
        kpoints.kvec_d = {ModuleBase::Vector3<double>(), ModuleBase::Vector3<double>(0.25, 0, 0)};
        kpoints.wk = {0.5, 0.5};
        kpoints.isk = {0, 0};
        kpoints.ik2iktot = {0, 1};
        basis.nx = 1;
        basis.ny = 1;
        basis.nz = 3;
        basis.nrxx = 3;
        basis.nxyz = 3;
        basis.npw = 2;
        basis.nplane = 3;
        basis.ig2isz = new int[2]{0, 1};
        charge.set_rhopw(&basis);
        charge.allocate(1, false, false, 0);
        electronic.charge = &charge;
        electronic.pot = new elecstate::Potential(&basis, &basis, &cell, nullptr,
            nullptr, nullptr, &electronic.f_en.etxc, &electronic.f_en.vtxc);
        electronic.wg.create(2, 2);
        electronic.ekb.create(2, 2);
        electronic.vnew.create(1, 3);
        electronic.vnew_exist = true;
        electronic.nelec_spin = {2.0};
        electronic.wg(0, 0) = 0.5;
        electronic.wg(1, 0) = 0.5;
        const int begins[] = {0, 1};
        hamilt::AtomPair<double> pair(0, 0, 0, 0, 0, begins, begins, 1);
        pair.set_paraV(&layout);
        h.set_paraV(&layout);
        s.set_paraV(&layout);
        h.insert_pair(pair);
        s.insert_pair(pair);
        h.allocate(nullptr, true);
        s.allocate(nullptr, true);
        h.get_atom_pair(0).get_HR_values(0).get_pointer()[0] = 1.2345678901234567;
        s.get_atom_pair(0).get_HR_values(0).get_pointer()[0] = 1.0;
        density.reset(new module_dm::DensityMatrix<Complex, double>(&layout, 1, kpoints.kvec_d, 2, 1));
        density->init_dmr(h);
        density->get_dmk_vec()[0][0] = Complex(0.75, 0.0);
        density->get_dmk_vec()[1][0] = Complex(0.25, 0.0);
        density->cal_dmr(-1);
        density->save_dmr();
        psi.reset(new psi::Psi<Complex>(2, 2, 1, 1, true));
        previous.reset(new psi::Psi<Complex>(2, 2, 1, 1, true));
        for (int k = 0; k < 2; ++k)
        {
            psi->fix_k(k);
            previous->fix_k(k);
            psi->get_pointer()[0] = Complex(std::nextafter(0.1, 1.0), 0.12345678901234567 + k);
            psi->get_pointer()[1] = Complex(-0.25, 0.125);
            previous->get_pointer()[0] = psi->get_pointer()[0];
            previous->get_pointer()[1] = psi->get_pointer()[1];
        }
        const container::TensorShape hs_shape({2, 1});
        previous_h = container::Tensor(container::DataType::DT_COMPLEX_DOUBLE, container::DeviceType::CpuDevice, hs_shape);
        previous_s = container::Tensor(container::DataType::DT_COMPLEX_DOUBLE, container::DeviceType::CpuDevice, hs_shape);
        for (int k = 0; k < 2; ++k)
        {
            previous_h.data<Complex>()[k] = Complex(1.2345678901234567, k * 0.1);
            previous_s.data<Complex>()[k] = Complex(1.0, 0.0);
        }
        for (int point = 0; point < 3; ++point)
        {
            charge.rho[0][point] = 0.1 + point;
            charge.rho_save[0][point] = 0.05 + point;
            electronic.vnew(0, point) = std::nextafter(0.01, 1.0) + point;
            electronic.pot->get_eff_v()(0, point) = 0.3 + point;
            electronic.pot->get_veff_smooth()(0, point) = 0.4 + point;
            electronic.pot->get_fixed_v()[point] = 0.7 + point;
        }
        electronic.f_en.etot = -5.1234567890123457;
        field = elecstate::create_td_field_manager(input);
        field->prepare_arrival(0);
        history.capture({&h}, s, 0, ModuleBase::Vector3<double>(), 1);
    }

    ModuleRT::ResponseSolverStateView<double> view()
    {
        ModuleRT::ResponseSolverStateView<double> view;
        view.cell = &cell;
        view.input = &input;
        view.kpoints = &kpoints;
        view.layout = &layout;
        view.rho_basis = &basis;
        view.charge = &charge;
        view.electronic = &electronic;
        view.field = field.get();
        view.coefficients = psi.get();
        view.previous_coefficients = previous.get();
        view.previous_h = &previous_h;
        view.previous_s = &previous_s;
        view.density = density.get();
        view.hamiltonian_r = &h;
        view.overlap_r = &s;
        view.history = &history;
        return view;
    }
};

ModuleRT::ResponseMemoryIdentity identity()
{
    ModuleRT::ResponseMemoryIdentity result;
    result.backend_commit = "synthetic-native-owner-test";
    result.backend_abi = "abacus.rt-response.native.v1";
    result.material_fingerprint = "test-only-no-material";
    return result;
}

ModuleRT::ResponseMemoryImage freeze(NativeStateFixture& source)
{
    ModuleRT::ResponseGroundStateMetadata accepted;
    accepted.source_version = 1;
    accepted.scf_iteration = 4;
    return ModuleRT::capture_response_solver_state(source.view(), identity(), accepted);
}

ModuleRT::ResponseBranchLayout identity_layout()
{
    ModuleRT::ResponseBranchLayout result;
    result.reduced = true;
    result.identity_map = true;
    result.full_kpoints = 2;
    result.representative_kpoints = 2;
    result.permitted_operations = {0};
    result.full_to_representative = {0, 1};
    result.member_operations = {0, 0};
    result.restoration_indices = {0, 1};
    result.star_sizes = {1, 1};
    return result;
}

void copy_k_identity(const K_Vectors& original, K_Vectors& result)
{
    result.set_nks(original.get_nks());
    result.set_nkstot(original.get_nkstot());
    result.kvec_d = original.kvec_d;
    result.wk = original.wk;
    result.isk = original.isk;
    result.ik2iktot = original.ik2iktot;
}

ModuleRT::UnitaryFullState accepted_identity_state(NativeStateFixture& owner)
{
#ifdef __MPI
    // Each synthetic owner has a complete one-rank AO tile. Use an explicit
    // native BLACS owner for the accepted-state collective validators.
    owner.layout.init(1, 1, 1, MPI_COMM_SELF);
#endif
    K_Vectors::UnitaryStarMap mapping;
    mapping.full_points = owner.kpoints.kvec_d;
    mapping.full_weights = owner.kpoints.wk;
    mapping.representative_points = mapping.full_points;
    mapping.representative_indices = {0, 1};
    mapping.member_operations = {0, 0};
    mapping.restoration_indices = {0, 1};
    mapping.star_sizes = {1, 1};
    mapping.permitted_operations = {0};
    owner.kpoints.kstars = {{{0, mapping.full_points[0]}}, {{0, mapping.full_points[1]}}};
    Parallel_2D coefficient_layout;
#ifdef __MPI
    coefficient_layout.set(1, 2, 1, owner.layout.blacs_ctxt);
#else
    coefficient_layout.set_serial(1, 2);
#endif
    const std::vector<std::vector<Complex>> coefficients(2, std::vector<Complex>(2, Complex(1.0, 0.0)));
    ModuleRT::UnitaryStateIdentity accepted;
    accepted.layer = ModuleRT::UnitaryStateLayer::Accepted;
    accepted.source_version = 1;
    accepted.scf_iteration = 4;
    return ModuleRT::restore_identity_full_state(owner.kpoints, mapping, owner.electronic.wg,
        coefficients, owner.density->get_dmk_vec(), accepted, owner.layout, coefficient_layout);
}

ModuleRT::ResponseMemoryImage edited_image(const ModuleRT::ResponseMemoryImage& image,
                                           const std::string& missing, const bool change_initial_field,
                                           const ModuleRT::ResponseMemoryIdentity& supplied_identity)
{
    ModuleRT::ResponseMemoryBuilder builder(supplied_identity, image.state());
    for (const auto& field : image.fields())
    {
        if (field.name() == missing) { continue; }
        if (field.scalar() == ModuleRT::ResponseMemoryScalar::real64)
        {
            std::vector<double> values(field.count());
            field.copy_real64(values.data(), values.size());
            if (change_initial_field && field.name() == "field.t0") { values[0] = 1.0; }
            builder.add_real64(field.name(), field.shape(), values.data(), values.size());
        }
        else if (field.scalar() == ModuleRT::ResponseMemoryScalar::complex128)
        {
            std::vector<Complex> values(field.count());
            field.copy_complex128(values.data(), values.size());
            builder.add_complex128(field.name(), field.shape(), values.data(), values.size());
        }
        else
        {
            std::vector<std::int64_t> values(field.count());
            field.copy_int64(values.data(), values.size());
            builder.add_int64(field.name(), field.shape(), values.data(), values.size());
        }
    }
    return builder.finish();
}
}

TEST(ResponseSolverState, NativeNumericalOwnersRoundTripWithoutFileOrScf)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    const Complex expected = source.psi->get_pointer()[0];
    source.psi->get_pointer()[0] = Complex(99, 1);
    NativeStateFixture target;
    target.charge.rho[0][1] = -99;
    target.electronic.vnew(0, 1) = -99;
    const auto restored = ModuleRT::restore_response_solver_state(target.view(), image, identity());
    EXPECT_EQ(target.psi->get_pointer()[0], expected);
    EXPECT_DOUBLE_EQ(target.charge.rho[0][1], 1.1);
    EXPECT_DOUBLE_EQ(target.charge.rho_save[0][1], 1.05);
    EXPECT_DOUBLE_EQ(target.electronic.vnew(0, 1), source.electronic.vnew(0, 1));
    EXPECT_EQ(target.previous_h.data<Complex>()[1], source.previous_h.data<Complex>()[1]);
    EXPECT_EQ(target.density->get_dmr_save(), source.density->get_dmr_save());
    EXPECT_EQ(restored.source_version, 1u);
    EXPECT_EQ(restored.scf_iteration, 4);
    EXPECT_EQ(target.history.layout_owner(), &target.layout);
    EXPECT_NE(target.history.layout_owner(), &source.layout);
    const auto twice = ModuleRT::response_solver_identity(target.view(), image.identity());
    EXPECT_EQ(twice.material_fingerprint, image.identity().material_fingerprint);
    EXPECT_EQ(twice.layout_fingerprint, image.identity().layout_fingerprint);
}

TEST(ResponseSolverState, SeparateBranchOwnersAndImmutableMother)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    const auto original = image.encode();
    NativeStateFixture first;
    NativeStateFixture second;
    ModuleRT::restore_response_solver_state(first.view(), image, identity());
    ModuleRT::restore_response_solver_state(second.view(), image, identity());
    first.charge.rho[0][0] = -500;
    first.psi->get_pointer()[0] = Complex(-600, 0);
    first.density->get_dmk_vec()[0][0] = Complex(-700, 0);
    EXPECT_DOUBLE_EQ(second.charge.rho[0][0], source.charge.rho[0][0]);
    EXPECT_EQ(second.psi->get_pointer()[0], source.psi->get_pointer()[0]);
    EXPECT_EQ(second.density->get_dmk_vec()[0][0], source.density->get_dmk_vec()[0][0]);
    EXPECT_EQ(image.encode(), original);
}

TEST(ResponseSolverState, SameShapeDifferentKOrderingOrGeometryIsRejectedBeforeCopy)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    NativeStateFixture target;
    target.charge.rho[0][0] = -321;
    target.kpoints.kvec_d[1].x = 0.5;
    EXPECT_THROW(ModuleRT::restore_response_solver_state(target.view(), image, image.identity()), std::invalid_argument);
    EXPECT_DOUBLE_EQ(target.charge.rho[0][0], -321);
    target.kpoints.kvec_d[1].x = 0.25;
    target.cell.atoms[0].taud[0].z = 0.125;
    EXPECT_THROW(ModuleRT::restore_response_solver_state(target.view(), image, image.identity()), std::invalid_argument);
    EXPECT_DOUBLE_EQ(target.charge.rho[0][0], -321);
}

TEST(ResponseSolverState, UnsupportedFractionalOccupationsAndPhysicsAreRejected)
{
    NativeStateFixture source;
    source.electronic.wg(0, 0) -= 1e-4;
    EXPECT_THROW(freeze(source), std::logic_error);
    source.input.chg_extrap = "atomic";
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false),
                 std::invalid_argument);
    source.input.chg_extrap = "none";
    EXPECT_NO_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false));
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, true, true, false),
                 std::invalid_argument);
    source.input.efield_flag = true;
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false),
                 std::invalid_argument);
    source.input.efield_flag = false;
    source.input.dip_cor_flag = true;
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false),
                 std::invalid_argument);
    source.input.dip_cor_flag = false;
    source.input.gate_flag = true;
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false),
                 std::invalid_argument);
}

TEST(ResponseSolverState, StructuredKMetadataMatchesTheNativeNumericalOwner)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    const auto mesh = ModuleRT::response_image_kmesh(image);
    EXPECT_EQ(image.field("kmesh.points").shape(), (std::vector<std::uint64_t>{2, 3}));
    EXPECT_EQ(mesh.points[1], (std::array<double, 3>{{0.25, 0.0, 0.0}}));
    EXPECT_EQ(mesh.weights, source.kpoints.wk);
    EXPECT_EQ(mesh.spins, (std::vector<std::int64_t>{0, 0}));
    EXPECT_EQ(mesh.global_indices, (std::vector<std::int64_t>{0, 1}));
    source.input.td_kpoint_symmetry = true;
    EXPECT_NO_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, false, false));
    source.input.td_kpoint_symmetry = false;
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, false, false),
                 std::invalid_argument);
}

TEST(ResponseSolverState, FullModeIndicesRequireTheActualIdentityMap)
{
    auto evidence = identity_layout();
    evidence.reduced = false;
    ModuleRT::set_response_identity_full_indices(evidence);
    EXPECT_EQ(evidence.representative_full_indices, (std::vector<int>{0, 1}));
    evidence.identity_map = false;
    EXPECT_THROW(ModuleRT::set_response_identity_full_indices(evidence), std::invalid_argument);
    evidence.identity_map = true;
    evidence.representative_kpoints = 1;
    EXPECT_THROW(ModuleRT::set_response_identity_full_indices(evidence), std::invalid_argument);
}

TEST(ResponseSolverState, NativeFullGridRoundingIsValidatedBeforeStrictSourceIdentity)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    NativeStateFixture target;
    K_Vectors native_full;
    copy_k_identity(target.kpoints, native_full);
    native_full.wk[0] = std::nextafter(native_full.wk[0], 1.0);
    native_full.kvec_d[1].x = std::nextafter(native_full.kvec_d[1].x, 1.0);
    auto evidence = identity_layout();
    const auto derived = ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence);
    EXPECT_TRUE(evidence.common_layout_verified);
    EXPECT_EQ(evidence.source_layout_id, image.identity().layout_fingerprint);
    EXPECT_EQ(evidence.representative_full_indices, (std::vector<int>{0, 1}));
    EXPECT_NO_THROW(ModuleRT::restore_response_solver_state(target.view(), derived, identity()));
    EXPECT_EQ(ModuleRT::response_image_kmesh(derived).weights, target.kpoints.wk);
    auto forged_identity = image.identity();
    forged_identity.layout_fingerprint += ";forged-source-label";
    const auto forged = edited_image(image, "", false, forged_identity);
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        forged, identity(), evidence), std::invalid_argument);
    target.cell.atoms[0].taud[0].z = 0.125;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
}

TEST(ResponseSolverState, NativeFullGridOrderWeightAndReciprocalShiftMismatchesAreRejected)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    NativeStateFixture target;
    auto evidence = identity_layout();
    K_Vectors native_full;
    copy_k_identity(target.kpoints, native_full);
    std::swap(native_full.kvec_d[0], native_full.kvec_d[1]);
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
    copy_k_identity(target.kpoints, native_full);
    native_full.wk[0] += 1e-8;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
    copy_k_identity(target.kpoints, native_full);
    native_full.kvec_d[1].x += 1.0;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
    copy_k_identity(target.kpoints, native_full);
    native_full.ik2iktot[1] = 99;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
    copy_k_identity(source.kpoints, native_full);
    target.kpoints.kvec_d[1].x -= 1.0;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
}

TEST(ResponseSolverState, RepresentativeImportScalesOnlyWeightedKArraysAndRebindsHistory)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    NativeStateFixture target;
    target.input.td_kpoint_symmetry = true;
    target.kpoints.set_nks(1);
    target.kpoints.set_nkstot(1);
    target.kpoints.kvec_d.resize(1);
    target.kpoints.wk = {1.0};
    target.kpoints.isk = {0};
    target.kpoints.ik2iktot = {0};
    target.psi.reset(new psi::Psi<Complex>(1, 2, 1, 1, true));
    target.previous.reset(new psi::Psi<Complex>(1, 2, 1, 1, true));
    target.electronic.wg.create(1, 2);
    target.electronic.ekb.create(1, 2);
    target.density.reset(new module_dm::DensityMatrix<Complex, double>(
        &target.layout, 1, target.kpoints.kvec_d, 1, 1));
    target.density->init_dmr(target.h);
    const container::TensorShape hs_shape({1, 1});
    target.previous_h = container::Tensor(container::DataType::DT_COMPLEX_DOUBLE,
        container::DeviceType::CpuDevice, hs_shape);
    target.previous_s = container::Tensor(container::DataType::DT_COMPLEX_DOUBLE,
        container::DeviceType::CpuDevice, hs_shape);
    auto evidence = identity_layout();
    evidence.identity_map = false;
    evidence.representative_kpoints = 1;
    evidence.full_to_representative = {0, 0};
    evidence.member_operations = {0, 1};
    evidence.star_sizes = {2};
    evidence.permitted_operations = {0, 1};
    const auto derived = ModuleRT::derive_response_solver_branch(target.view(), source.kpoints,
        image, identity(), evidence);
    const auto restored = ModuleRT::restore_response_solver_state(target.view(), derived, identity());
    EXPECT_DOUBLE_EQ(target.electronic.wg(0, 0), 1.0);
    EXPECT_EQ(target.density->get_dmk_vec()[0][0], source.density->get_dmk_vec()[0][0] * 2.0);
    source.psi->fix_k(0);
    EXPECT_EQ(target.psi->get_pointer()[0], source.psi->get_pointer()[0]);
    EXPECT_DOUBLE_EQ(target.charge.rho[0][1], source.charge.rho[0][1]);
    EXPECT_EQ(target.density->get_dmr_save(), source.density->get_dmr_save());
    EXPECT_EQ(target.history.layout_owner(), &target.layout);
    EXPECT_EQ(restored.source_version, 1u);
    EXPECT_EQ(evidence.representative_full_indices, (std::vector<int>{0}));
}

TEST(ResponseSolverState, RestoredDensityCompatibilityRecordsMeasurementsAndRejectsBrokenState)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    const auto accepted = accepted_identity_state(source);
    auto evidence = identity_layout();
    EXPECT_NO_THROW(ModuleRT::validate_response_branch_density(source.view(), image, accepted, 1e-8, evidence));
    EXPECT_EQ(evidence.compatibility.size(), 6u);
    for (const auto& check : evidence.compatibility)
    {
        EXPECT_TRUE(check.performed);
        EXPECT_DOUBLE_EQ(check.measured, 0.0);
        EXPECT_DOUBLE_EQ(check.tolerance, 1e-8);
    }
    source.density->get_dmk_vec()[1][0] += 1e-3;
    const auto broken = accepted_identity_state(source);
    EXPECT_THROW(ModuleRT::validate_response_branch_density(source.view(), image, broken, 1e-8, evidence),
                 std::invalid_argument);
    EXPECT_THROW(ModuleRT::validate_response_branch_density(source.view(), image, accepted, 1e-7, evidence),
                 std::runtime_error);
}

TEST(ResponseSolverState, InitialFieldMismatchAndIncompleteClosureDoNotCopyDensity)
{
    NativeStateFixture source;
    const auto image = freeze(source);
    NativeStateFixture target;
    target.charge.rho[0][0] = -123;
    const auto wrong_field = edited_image(image, "", true, image.identity());
    EXPECT_THROW(ModuleRT::restore_response_solver_state(target.view(), wrong_field, identity()), std::invalid_argument);
    EXPECT_DOUBLE_EQ(target.charge.rho[0][0], -123);
    const auto incomplete = edited_image(image, "rho_saved", false, image.identity());
    EXPECT_THROW(ModuleRT::restore_response_solver_state(target.view(), incomplete, identity()), std::invalid_argument);
    EXPECT_DOUBLE_EQ(target.charge.rho[0][0], -123);
    EXPECT_DOUBLE_EQ(source.charge.rho[0][0], 0.1);
}

TEST(ResponseSolverState, RawForceObserverOwnsValuesBeforeNativeCorrections)
{
    LCAOForceParts parts;
    ModuleBase::matrix assembled(2, 3);
    assembled(0, 0) = 0.4;
    assembled(1, 0) = 0.6;
    ModuleBase::matrix captured;
    ModuleBase::matrix diagnostic;
    const auto diagnostics = [&diagnostic](const LCAOForceParts&, const ModuleBase::matrix& raw) {
        diagnostic = raw;
    };
    const auto observer = ModuleRT::response_force_observer(&captured, diagnostics);
    observer(parts, assembled);
    // The production assembler's later drift removal must not overwrite raw.
    assembled(0, 0) -= 0.5;
    assembled(1, 0) -= 0.5;
    EXPECT_DOUBLE_EQ(captured(0, 0), 0.4);
    EXPECT_DOUBLE_EQ(captured(1, 0), 0.6);
    EXPECT_DOUBLE_EQ(diagnostic(0, 0), 0.4);
}

TEST(ResponseSolverState, LocalImportFailureReachesEveryRankBeforePublication)
{
    EXPECT_NO_THROW(ModuleRT::require_response_import_stage(0, ""));
    const int root_failure = response_test_rank == 0 ? 1 : 0;
    EXPECT_THROW(ModuleRT::require_response_import_stage(root_failure, "local synthetic failure"), std::runtime_error);
    int world_size = 1;
    Parallel_Reduce::reduce_all(world_size);
    if (world_size > 1)
    {
        const int second_rank_failure = response_test_rank == 1 ? 1 : 0;
        EXPECT_THROW(ModuleRT::require_response_import_stage(second_rank_failure, "rank-one synthetic failure"),
                     std::runtime_error);
    }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int processes = 1;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, processes, threads, response_test_rank);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    // This fixture initialized only MPI_COMM_WORLD, not ABACUS pool/grid
    // communicators. The production finalize wrapper expects those owners.
    MPI_Finalize();
#endif
    return result;
}
