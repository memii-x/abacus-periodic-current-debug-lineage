#include "source_lcao/module_rt/response_solver_state.h"
#include "source_lcao/module_rt/response_memory_image.h"
#include "source_lcao/module_rt/response_k_branch.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_lcao/module_rt/unitary_dmr_workspace.h"
#include "source_lcao/module_rt/unitary_endpoint_hamilt.h"
#include "source_lcao/module_rt/real_space_hs_history.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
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
#include <numeric>

namespace ModuleSymmetry
{
// Reuse the existing narrow geometry test seam, without injecting sewing
// matrices or changing production visibility.
class SymmetrySewingGeometryTestAccess
{
  public:
    static void prepare_atom_map(Symmetry& symmetry, const Atom* atoms)
    {
        symmetry.set_atom_map(atoms);
    }
};
}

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

// A one-s-orbital periodic numerical owner with nontrivial H(R), S(R), and
// k-dependent normalized coefficients. Native Gamma generation, reduction,
// sewing, density folding and endpoint folding are all exercised below.
class NativeGammaStateFixture : public NativeStateFixture
{
  public:
    int atom_counts[1] = {1};
    int atom_starts[1] = {0};
    double positions[3] = {};
    double rotated_positions[3] = {};
    std::map<ModuleBase::Vector3<int>, Complex> phase;

    NativeGammaStateFixture()
    {
#ifdef __MPI
        layout.init(1, 1, 1, MPI_COMM_SELF);
        layout.set_atomic_trace(atom_begins, 1, 1);
#endif
        cell.lmax = 0;
        cell.a1 = {1, 0, 0};
        cell.a2 = {0, 1, 0};
        cell.a3 = {0, 0, 1};
        cell.G = cell.latvec;
        cell.omega = 1.0;
        cell.st.iat2it = new int[1]{0};
        cell.st.iat2ia = new int[1]{0};
        cell.set_iat2iwt_for_test({0}, 1);
        cell.atoms[0].iw2l = {0};
        auto& symmetry = cell.symm;
        symmetry.epsilon = 1e-8;
        symmetry.nat = 1;
        symmetry.ntype = 1;
        symmetry.na = atom_counts;
        symmetry.istart = atom_starts;
        symmetry.newpos = positions;
        symmetry.rotpos = rotated_positions;
        symmetry.nrotk = 2;
        symmetry.nrotk_anti = 0;
        symmetry.gmatrix[0] = cell.latvec;
        symmetry.kgmatrix[0] = cell.latvec;
        const ModuleBase::Matrix3 mirror_x(-1, 0, 0, 0, 1, 0, 0, 0, 1);
        symmetry.gmatrix[1] = mirror_x;
        symmetry.kgmatrix[1] = mirror_x;
        symmetry.gtrans[0] = {0, 0, 0};
        symmetry.gtrans[1] = {0, 0, 0};
        ModuleSymmetry::SymmetrySewingGeometryTestAccess::prepare_atom_map(symmetry, cell.atoms);
        phase[ModuleBase::Vector3<int>()] = 1.0;
        for (int axis = 0; axis < 3; ++axis)
        {
            for (const int sign : {-1, 1})
            {
                ModuleBase::Vector3<int> r;
                r[axis] = sign;
                hamilt::AtomPair<double> pair(0, 0, r.x, r.y, r.z, atom_begins, atom_begins, 1);
                pair.set_paraV(&layout);
                h.insert_pair(pair);
                s.insert_pair(pair);
                phase[r] = 1.0;
            }
        }
        h.allocate(nullptr, true);
        s.allocate(nullptr, true);
        auto& hp = h.get_atom_pair(0);
        auto& sp = s.get_atom_pair(0);
        for (std::size_t image = 0; image < hp.get_R_size(); ++image)
        {
            const auto r = hp.get_R_index(image);
            const bool onsite = r.x == 0 && r.y == 0 && r.z == 0;
            hp.get_HR_values(image).get_pointer()[0] = onsite ? 1.2345678901234567
                : 0.13 + 0.02 * (r.y != 0) + 0.04 * (r.z != 0);
            sp.get_HR_values(image).get_pointer()[0] = onsite ? 1.0 : 0.025;
        }
    }

    Complex fold(const hamilt::HContainer<double>& values, const ModuleBase::Vector3<double>& k) const
    {
        Complex result = 0.0;
        module_rt::folding_HR_td(values, &result, k, ModuleBase::Vector3<double>(), phase, 1, 1);
        return result;
    }

    void initialize_numerical_state()
    {
        const int count = kpoints.get_nks();
        kpoints.set_nkstot_nospin(count);
        kpoints.isk.assign(count, 0);
        kpoints.ik2iktot.resize(count);
        std::iota(kpoints.ik2iktot.begin(), kpoints.ik2iktot.end(), 0);
        int processes = 1;
        int rank = 0;
#ifdef __MPI
        Parallel_Reduce::communicator_info(MPI_COMM_WORLD, processes, rank);
#endif
        int spatial_count = count;
        kpoints.para_k.kinfo(spatial_count, 1, 0, rank, processes, 1);
        psi.reset(new psi::Psi<Complex>(count, 2, 1, 1, true));
        previous.reset(new psi::Psi<Complex>(count, 2, 1, 1, true));
        electronic.wg.create(count, 2);
        electronic.ekb.create(count, 2);
        density.reset(new module_dm::DensityMatrix<Complex, double>(&layout, 1, kpoints.kvec_d, count, 1));
        density->init_dmr(h);
        const container::TensorShape shape({count, 1});
        previous_h = container::Tensor(container::DataType::DT_COMPLEX_DOUBLE,
            container::DeviceType::CpuDevice, shape);
        previous_s = container::Tensor(container::DataType::DT_COMPLEX_DOUBLE,
            container::DeviceType::CpuDevice, shape);
        for (int k = 0; k < count; ++k)
        {
            const Complex hk = fold(h, kpoints.kvec_d[k]);
            const Complex sk = fold(s, kpoints.kvec_d[k]);
            const double c = 1.0 / std::sqrt(sk.real());
            psi->fix_k(k);
            previous->fix_k(k);
            psi->get_pointer()[0] = previous->get_pointer()[0] = c;
            psi->get_pointer()[1] = previous->get_pointer()[1] = 0.0;
            electronic.wg(k, 0) = kpoints.wk[k];
            electronic.ekb(k, 0) = hk.real() / sk.real();
            density->get_dmk_vec()[k][0] = kpoints.wk[k] * c * c;
            previous_h.data<Complex>()[k] = hk;
            previous_s.data<Complex>()[k] = sk;
        }
        psi->fix_k(0);
        previous->fix_k(0);
        density->cal_dmr(-1);
        density->save_dmr();
        history.capture({&h}, s, 0, ModuleBase::Vector3<double>(), 1);
    }
};

K_Vectors::UnitaryStarMap initialize_gamma_three(NativeGammaStateFixture& source,
                                                NativeGammaStateFixture& target, K_Vectors& full)
{
    auto& kpoints = target.kpoints;
    for (int axis = 0; axis < 3; ++axis) { kpoints.nmp[axis] = 3; }
    const double offset[3] = {};
    kpoints.Monkhorst_Pack(kpoints.nmp, offset, 0);
    kpoints.is_mp = true;
    kpoints.set_nks(kpoints.get_nkstot());
    kpoints.set_nkstot_nospin(kpoints.get_nkstot());
    K_Vectors::UnitaryStarMap mapping;
    if (!kpoints.reduce_by_unitary_operations(target.cell.symm, 1, {0, 1}, mapping))
    {
        throw std::runtime_error("Synthetic Gamma3 native reduction failed");
    }
    target.input.td_kpoint_symmetry = true;
    target.initialize_numerical_state();
    full.set_full_unitary_view(kpoints, mapping, 1, target.cell.G);
    source.kpoints = full;
    source.initialize_numerical_state();
    return mapping;
}

ModuleRT::ResponseBranchLayout native_layout(const K_Vectors::UnitaryStarMap& mapping)
{
    ModuleRT::ResponseBranchLayout result;
    result.reduced = true;
    result.full_kpoints = mapping.full_points.size();
    result.representative_kpoints = mapping.representative_points.size();
    result.permitted_operations = mapping.permitted_operations;
    result.full_to_representative = mapping.representative_indices;
    result.member_operations = mapping.member_operations;
    result.restoration_indices = mapping.restoration_indices;
    result.star_sizes = mapping.star_sizes;
    return result;
}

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

TEST(ResponseSolverState, LeadingBandOccupationsSurviveMotherToBranchWithoutNormalization)
{
    NativeStateFixture source;
    source.electronic.wg(0, 0) -= 1e-4;
    source.electronic.wg(0, 1) = 1e-4;
    const auto image = freeze(source);
    NativeStateFixture target;
    ModuleRT::restore_response_solver_state(target.view(), image, identity());
    EXPECT_DOUBLE_EQ(target.electronic.wg(0, 0), source.electronic.wg(0, 0));
    EXPECT_DOUBLE_EQ(target.electronic.wg(0, 1), source.electronic.wg(0, 1));
    EXPECT_EQ(image.encode(), freeze(source).encode());
}

TEST(ResponseSolverState, InvalidOccupationsAndPhysicsAreRejected)
{
    NativeStateFixture source;
    source.electronic.wg(0, 1) = -1e-8;
    EXPECT_THROW(freeze(source), std::logic_error);
    source.electronic.wg(0, 1) = 0.0;
    source.input.nelec = 1.5;
    EXPECT_THROW(freeze(source), std::logic_error);
    source.input.nelec = 2.0;
    source.input.chg_extrap = "atomic";
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false),
                 std::invalid_argument);
    source.input.chg_extrap = "none";
    EXPECT_NO_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false));
    source.input.chg_extrap = "first-order";
    EXPECT_NO_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false));
    source.input.chg_extrap = "second-order";
    EXPECT_THROW(ModuleRT::require_response_memory_input(source.input, source.cell, false, true, false),
                 std::invalid_argument);
    source.input.chg_extrap = "none";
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
    const std::array<std::int64_t, 3> zero = {{0, 0, 0}};
    EXPECT_EQ(evidence.representative_reciprocal_shifts,
              (std::vector<std::array<std::int64_t, 3>>(2, zero)));
    evidence.identity_map = false;
    EXPECT_THROW(ModuleRT::set_response_identity_full_indices(evidence), std::invalid_argument);
    evidence.identity_map = true;
    evidence.representative_kpoints = 1;
    EXPECT_THROW(ModuleRT::set_response_identity_full_indices(evidence), std::invalid_argument);
}

TEST(ResponseSolverState, NativeRestartReconstructsTheActualGammaRepresentativeRoutes)
{
    NativeGammaStateFixture mother;
    NativeGammaStateFixture branch;
    K_Vectors full;
    const auto mapping = initialize_gamma_three(mother, branch, full);
    auto evidence = native_layout(mapping);
    ModuleRT::set_response_native_representatives(evidence, full, branch.kpoints);
    ASSERT_EQ(evidence.representative_full_indices.size(), mapping.representative_points.size());
    const auto mother_image = freeze(mother);
    auto imported_evidence = native_layout(mapping);
    ModuleRT::derive_response_solver_branch(branch.view(), full, mother_image, identity(), imported_evidence);
    EXPECT_EQ(evidence.representative_full_indices, imported_evidence.representative_full_indices);
    EXPECT_EQ(evidence.representative_reciprocal_shifts, imported_evidence.representative_reciprocal_shifts);
    branch.kpoints.kvec_d[0].x += 0.125;
    EXPECT_THROW(ModuleRT::set_response_native_representatives(evidence, full, branch.kpoints), std::invalid_argument);
    // Failed reconstruction leaves the last fully checked evidence intact.
    EXPECT_EQ(evidence.representative_full_indices, imported_evidence.representative_full_indices);
    EXPECT_EQ(evidence.representative_reciprocal_shifts, imported_evidence.representative_reciprocal_shifts);
}

TEST(ResponseSolverState, NativeReducedImportRetainsSmearingTails)
{
    NativeGammaStateFixture mother;
    NativeGammaStateFixture branch;
    K_Vectors full;
    const auto mapping = initialize_gamma_three(mother, branch, full);
    for (int k = 0; k < mother.kpoints.get_nks(); ++k)
    {
        const double tail = 1e-14 * mother.kpoints.wk[k];
        mother.electronic.wg(k, 0) -= tail;
        mother.electronic.wg(k, 1) = tail;
    }
    const auto image = freeze(mother);
    auto evidence = native_layout(mapping);
    const auto derived = ModuleRT::derive_response_solver_branch(branch.view(), full,
        image, identity(), evidence);
    ModuleRT::restore_response_solver_state(branch.view(), derived, identity());
    ASSERT_EQ(branch.kpoints.get_nks(), 18);
    for (int k = 0; k < branch.kpoints.get_nks(); ++k)
    {
        const int selected = evidence.representative_full_indices[k];
        const double scale = branch.kpoints.wk[k] / mother.kpoints.wk[selected];
        for (int band = 0; band < 2; ++band)
        {
            EXPECT_DOUBLE_EQ(branch.electronic.wg(k, band), mother.electronic.wg(selected, band) * scale);
        }
        EXPECT_GT(branch.electronic.wg(k, 1), 0.0);
    }
}

TEST(ResponseSolverState, NativeRestartInputStillRequiresFrozenNcSupportedPhysics)
{
    NativeStateFixture owner;
    auto& input = owner.input;
    input.basis_type = "lcao";
    input.esolver_type = "tddft";
    input.calculation = "md";
    input.symmetry = "1";
    input.mdp.md_restart = true;
    input.init_wfc = "file";
    input.init_wfc_file_format = "binary";
    EXPECT_NO_THROW(ModuleRT::require_response_memory_input(input, owner.cell, false, true, false));
    input.init_wfc_file_format = "txt";
    EXPECT_THROW(ModuleRT::require_response_memory_input(input, owner.cell, false, true, false), std::invalid_argument);
    input.init_wfc_file_format = "binary";
    owner.cell.atoms[0].ncpp.tvanp = true;
    EXPECT_THROW(ModuleRT::require_response_memory_input(input, owner.cell, false, true, false), std::invalid_argument);
    owner.cell.atoms[0].ncpp.tvanp = false;
    EXPECT_THROW(ModuleRT::require_response_memory_input(input, owner.cell, true, true, false), std::invalid_argument);
    EXPECT_THROW(ModuleRT::require_response_memory_input(input, owner.cell, false, true, true), std::invalid_argument);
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

TEST(ResponseSolverState, NativeFullGridIdentityStaysStrictWhileRepresentativesMayShiftByIntegerG)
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
    evidence.identity_map = false;
    target.kpoints.kvec_d[1].x -= 1.0;
    const auto derived = ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence);
    EXPECT_EQ(evidence.representative_reciprocal_shifts[1], (std::array<std::int64_t, 3>{{-1, 0, 0}}));
    EXPECT_NO_THROW(ModuleRT::restore_response_solver_state(target.view(), derived, identity()));
    target.kpoints.kvec_d[1].x += 1e-8;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), native_full,
        image, identity(), evidence), std::invalid_argument);
}

TEST(ResponseSolverState, NativeGammaThreeFoldedImportRestoresFullNumericalOwners)
{
    NativeGammaStateFixture source;
    NativeGammaStateFixture target;
    K_Vectors full;
    const auto mapping = initialize_gamma_three(source, target, full);
    ASSERT_EQ(mapping.full_points.size(), 27u);
    ASSERT_EQ(mapping.representative_points.size(), 18u);
    const auto original_full_points = full.kvec_d;
    const auto image = freeze(source);
    const auto before = image.encode();
    // Destroy target values, retaining every owner/topology/layout. Without
    // this, an omitted live-H/S or accepted-history restore could appear to
    // pass because both fixture constructors initially created equal values.
    auto& target_h = target.h.get_atom_pair(0);
    auto& target_s = target.s.get_atom_pair(0);
    for (std::size_t r = 0; r < target_h.get_R_size(); ++r)
    {
        target_h.get_HR_values(r).get_pointer()[0] = 50.0 + r;
        target_s.get_HR_values(r).get_pointer()[0] = 60.0 + r;
    }
    target.history.capture({&target.h}, target.s, 0, ModuleBase::Vector3<double>(), 1);
    for (int r = 0; r < target.kpoints.get_nks(); ++r)
    {
        target.psi->fix_k(r);
        target.previous->fix_k(r);
        target.psi->get_pointer()[0] = Complex(70.0 + r, 1.0);
        target.previous->get_pointer()[0] = Complex(80.0 + r, 1.0);
        target.previous_h.data<Complex>()[r] = Complex(90.0 + r, 1.0);
        target.previous_s.data<Complex>()[r] = Complex(100.0 + r, 1.0);
        target.density->get_dmk_vec()[r][0] = Complex(110.0 + r, 1.0);
        target.electronic.wg(r, 0) = 120.0 + r;
        target.electronic.ekb(r, 0) = 130.0 + r;
    }
    auto evidence = native_layout(mapping);
    const auto derived = ModuleRT::derive_response_solver_branch(target.view(), full,
        image, identity(), evidence);
    const auto imported = ModuleRT::restore_response_solver_state(target.view(), derived, identity());
    ASSERT_EQ(evidence.representative_reciprocal_shifts.size(), 18u);
    bool saw_nonzero_g = false;
    for (int r = 0; r < target.kpoints.get_nks(); ++r)
    {
        const int selected = evidence.representative_full_indices[r];
        const auto g = evidence.representative_reciprocal_shifts[r];
        saw_nonzero_g |= g != (std::array<std::int64_t, 3>{{0, 0, 0}});
        ASSERT_EQ(mapping.representative_indices[selected], r);
        ASSERT_EQ(mapping.member_operations[selected], 0);
        source.psi->fix_k(selected);
        target.psi->fix_k(r);
        source.previous->fix_k(selected);
        target.previous->fix_k(r);
        EXPECT_EQ(target.psi->get_pointer()[0], source.psi->get_pointer()[0]);
        EXPECT_EQ(target.previous->get_pointer()[0], source.previous->get_pointer()[0]);
        EXPECT_EQ(target.previous_h.data<Complex>()[r], source.previous_h.data<Complex>()[selected]);
        EXPECT_EQ(target.previous_s.data<Complex>()[r], source.previous_s.data<Complex>()[selected]);
        EXPECT_EQ(target.electronic.ekb(r, 0), source.electronic.ekb(selected, 0));
        const double ratio = target.kpoints.wk[r] / source.kpoints.wk[selected];
        EXPECT_EQ(target.electronic.wg(r, 0), source.electronic.wg(selected, 0) * ratio);
        EXPECT_EQ(target.density->get_dmk_vec()[r][0], source.density->get_dmk_vec()[selected][0] * ratio);
        for (int axis = 0; axis < 3; ++axis)
        {
            EXPECT_NEAR(target.kpoints.kvec_d[r][axis] - source.kpoints.kvec_d[selected][axis]
                        - static_cast<double>(g[axis]), 0.0, 1e-12);
        }
    }
    EXPECT_TRUE(saw_nonzero_g);
    EXPECT_EQ(target.history.layout_owner(), &target.layout);
    EXPECT_NE(target.history.layout_owner(), &source.layout);
    EXPECT_EQ(target.density->get_dmr_save(), source.density->get_dmr_save());
    for (std::size_t r = 0; r < target_h.get_R_size(); ++r)
    {
        EXPECT_DOUBLE_EQ(target_h.get_HR_values(r).get_pointer()[0],
                         source.h.get_atom_pair(0).get_HR_values(r).get_pointer()[0]);
        EXPECT_DOUBLE_EQ(target_s.get_HR_values(r).get_pointer()[0],
                         source.s.get_atom_pair(0).get_HR_values(r).get_pointer()[0]);
    }

    ModuleSymmetry::Symmetry_rotation_k sewing;
    const auto a = target.field->A_state_ha();
    const auto snapshot = sewing.make_shg_sewing_snapshot(target.kpoints, target.cell, target.layout,
        1, mapping.permitted_operations, a, 0, ModuleSymmetry::SewingTimeLayer::Endpoint);
    Parallel_2D coefficient_layout;
#ifdef __MPI
    coefficient_layout.set(1, 2, 1, target.layout.blacs_ctxt);
#else
    coefficient_layout.set_serial(1, 2);
#endif
    std::vector<std::vector<Complex>> coefficients(target.kpoints.get_nks());
    for (int r = 0; r < target.kpoints.get_nks(); ++r)
    {
        target.psi->fix_k(r);
        coefficients[r].assign(target.psi->get_pointer(), target.psi->get_pointer() + 2);
    }
    ModuleRT::UnitaryStateIdentity accepted_identity;
    accepted_identity.layer = ModuleRT::UnitaryStateLayer::Accepted;
    accepted_identity.source_version = imported.source_version;
    accepted_identity.scf_iteration = imported.scf_iteration;
    accepted_identity.sewing_generation = sewing.get_sewing_generation();
    accepted_identity.a_ha = a;
    const auto accepted = ModuleRT::restore_shg_unitary_state(sewing, target.kpoints, mapping,
        target.electronic.wg, coefficients, target.density->get_dmk_vec(), accepted_identity,
        target.layout, coefficient_layout, snapshot);
    const auto full_psi = ModuleRT::make_unitary_psi(accepted, target.layout, coefficient_layout);
    ModuleRT::UnitaryDmrWorkspace<double> workspace(ModuleRT::UnitaryStateLayer::Accepted);
    const auto& full_density = workspace.refresh(accepted, target.layout,
        *target.density->get_dmr_ptr(1), target.phase);
    auto endpoint = ModuleRT::fold_unitary_endpoint(accepted, full, target.layout, target.cell, target.history);
    for (int k = 0; k < source.kpoints.get_nks(); ++k)
    {
        source.psi->fix_k(k);
        full_psi->fix_k(k);
        EXPECT_NEAR(std::abs(full_psi->get_pointer()[0] - source.psi->get_pointer()[0]), 0.0, 1e-13);
        EXPECT_EQ(full_psi->get_pointer()[1], source.psi->get_pointer()[1]);
        EXPECT_NEAR(std::abs(accepted.dmk()[k][0] - source.density->get_dmk_vec()[k][0]), 0.0, 1e-13);
        EXPECT_NEAR(accepted.weights()(k, 0), source.electronic.wg(k, 0), 1e-15);
        endpoint->updateHk(k);
        hamilt::MatrixBlock<Complex> hk;
        hamilt::MatrixBlock<Complex> sk;
        endpoint->matrix(hk, sk);
        EXPECT_NEAR(std::abs(hk.p[0] - source.fold(source.h, source.kpoints.kvec_d[k])), 0.0, 1e-13);
        EXPECT_NEAR(std::abs(sk.p[0] - source.fold(source.s, source.kpoints.kvec_d[k])), 0.0, 1e-13);
    }
    const auto& restored_dmr = full_density.get_dmr_ptr(1)->get_atom_pair(0);
    const auto& source_dmr = source.density->get_dmr_ptr(1)->get_atom_pair(0);
    ASSERT_EQ(restored_dmr.get_R_size(), 7u);
    for (std::size_t r = 0; r < restored_dmr.get_R_size(); ++r)
    {
        EXPECT_NEAR(restored_dmr.get_HR_values(r).get_pointer()[0],
                    source_dmr.get_HR_values(r).get_pointer()[0], 1e-13);
    }
    EXPECT_NO_THROW(ModuleRT::validate_response_branch_density(target.view(), image, accepted, 1e-8, evidence));
    EXPECT_NO_THROW(ModuleRT::validate_response_branch_operators(target.view(), full, *endpoint, 1e-8, evidence));
    for (const auto& check : evidence.compatibility)
    {
        EXPECT_TRUE(check.performed);
        EXPECT_LE(check.measured, check.tolerance) << check.name;
    }
    EXPECT_EQ(accepted.full_points(), original_full_points);
    EXPECT_EQ(full.kvec_d, original_full_points);
    EXPECT_EQ(source.kpoints.kvec_d, original_full_points);
    EXPECT_EQ(image.encode(), before);

    // The fixture has isotropic S but deliberately different y/z hoppings.
    // Replacing the allowed x mirror by y/z exchange gives a genuine H-only
    // covariance failure. Its numeric evidence must survive the exception.
    const ModuleBase::Matrix3 exchange_yz(1, 0, 0, 0, 0, 1, 0, 1, 0);
    target.cell.symm.gmatrix[1] = exchange_yz;
    target.cell.symm.kgmatrix[1] = exchange_yz;
    try
    {
        ModuleRT::validate_response_branch_operators(target.view(), full, *endpoint, 1e-8, evidence);
        FAIL() << "An anisotropic H must not pass y/z exchange covariance";
    }
    catch (const std::invalid_argument& error)
    {
        const std::string message = error.what();
        EXPECT_NE(message.find("H_abs_Ry="), std::string::npos);
        EXPECT_NE(message.find("H_rel="), std::string::npos);
        EXPECT_NE(message.find("S_rel="), std::string::npos);
        EXPECT_NE(message.find("unitary_abs="), std::string::npos);
        EXPECT_NE(message.find("first_failing_route=(source="), std::string::npos);
        EXPECT_NE(message.find("operation=1"), std::string::npos);
    }

    // A tiny noncovariant hopping on an O(10 Ry) operator must be judged
    // against the same relative bound, not an unrelated absolute 1e-8 Ry.
    for (std::size_t r = 0; r < target_h.get_R_size(); ++r)
    {
        const auto image_r = target_h.get_R_index(r);
        const bool onsite = image_r.x == 0 && image_r.y == 0 && image_r.z == 0;
        double value = 0.1 + 1e-8 * (image_r.z != 0);
        if (onsite) { value = 10.0; }
        target_h.get_HR_values(r).get_pointer()[0] = value;
    }
    target.history.capture({&target.h}, target.s, 0, ModuleBase::Vector3<double>(), 1);
    auto scaled_endpoint = ModuleRT::fold_unitary_endpoint(accepted, full, target.layout, target.cell, target.history);
    auto scaled_evidence = native_layout(mapping);
    EXPECT_NO_THROW(ModuleRT::validate_response_branch_operators(
        target.view(), full, *scaled_endpoint, 1e-8, scaled_evidence));
    bool saw_scaled_absolute = false;
    for (const auto& check : scaled_evidence.compatibility)
    {
        EXPECT_LE(check.measured, check.tolerance) << check.name;
        if (check.name == "generator_max_abs")
        {
            EXPECT_GT(check.measured, 1e-8);
            EXPECT_GT(check.tolerance, 1e-8);
            saw_scaled_absolute = true;
        }
        if (check.name == "generator_relative") { EXPECT_DOUBLE_EQ(check.tolerance, 1e-8); }
    }
    EXPECT_TRUE(saw_scaled_absolute);
}

TEST(ResponseSolverState, NativeGammaThreeRejectsAmbiguousIdentityRoutesAndFractionalOffsets)
{
    NativeGammaStateFixture source;
    NativeGammaStateFixture target;
    K_Vectors full;
    const auto mapping = initialize_gamma_three(source, target, full);
    const auto image = freeze(source);
    const auto before = image.encode();
    auto ambiguous = native_layout(mapping);
    bool changed = false;
    for (auto& operation : ambiguous.member_operations)
    {
        if (operation != 0) { operation = 0; changed = true; break; }
    }
    ASSERT_TRUE(changed);
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), full, image, identity(), ambiguous),
                 std::invalid_argument);
    auto evidence = native_layout(mapping);
    target.kpoints.kvec_d[0].y += 1e-8;
    EXPECT_THROW(ModuleRT::derive_response_solver_branch(target.view(), full, image, identity(), evidence),
                 std::invalid_argument);
    EXPECT_EQ(image.encode(), before);
}

TEST(ResponseSolverState, NativeSewingWithNonzeroReturnCellIsPeriodicUnderTheRecordedIntegerG)
{
    NativeGammaStateFixture source;
    NativeGammaStateFixture target;
    K_Vectors full;
    const auto mapping = initialize_gamma_three(source, target, full);
    // Mirror x maps the center (1/2,0,0) back to itself with return cell -1.
    // M is then nontrivial at Gamma3's nonzero kx, rather than an injected
    // identity matrix. Its actual native phase must remain periodic in G.
    target.cell.atoms[0].taud[0].x = 0.5;
    ModuleSymmetry::Symmetry_rotation_k sewing;
    const ModuleBase::Vector3<double> a(0, 0.123, 0);
    const auto original = sewing.make_shg_sewing_snapshot(target.kpoints, target.cell, target.layout,
        1, mapping.permitted_operations, a, 0, ModuleSymmetry::SewingTimeLayer::Endpoint);
    EXPECT_DOUBLE_EQ(sewing.get_return_lattice(0, 1).x, -1.0);
    K_Vectors shifted;
    shifted = target.kpoints;
    for (auto& point : shifted.kvec_d) { point += ModuleBase::Vector3<double>(-1, 2, -3); }
    const auto periodic = sewing.make_shg_sewing_snapshot(shifted, target.cell, target.layout,
        1, mapping.permitted_operations, a, 0, ModuleSymmetry::SewingTimeLayer::Endpoint);
    bool nontrivial = false;
    for (std::size_t r = 0; r < original.matrices.size(); ++r)
    {
        const Complex before = original.matrices[r].at(1)[0];
        const Complex after = periodic.matrices[r].at(1)[0];
        nontrivial |= std::abs(before - Complex(1, 0)) > 0.1;
        EXPECT_NEAR(std::abs(before - after), 0.0, 1e-13);
    }
    EXPECT_TRUE(nontrivial);
    EXPECT_EQ(full.kvec_d, mapping.full_points);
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
