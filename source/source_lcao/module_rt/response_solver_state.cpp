#include "response_solver_state.h"

#include "response_memory_image.h"
#include "response_k_branch.h"
#include "real_space_hs_history.h"
#include "unitary_full_state.h"
#include "unitary_endpoint_hamilt.h"
#include "fixed_sewing_frame.h"
#include "native_restart_contract.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"
#include "source_cell/unitcell.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/parallel_reduce.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ModuleRT
{
namespace
{
std::vector<std::uint64_t> shape1(const std::size_t count)
{
    return {static_cast<std::uint64_t>(count)};
}

std::vector<std::uint64_t> shape2(const int rows, const int columns)
{
    if (rows < 0 || columns < 0)
    {
        throw std::invalid_argument("Negative response-state extent");
    }
    return {static_cast<std::uint64_t>(rows), static_cast<std::uint64_t>(columns)};
}

class NumericFields
{
  public:
    ResponseMemoryBuilder* builder = nullptr;
    std::vector<ResponseMemoryTarget> targets;

    void add(const std::string& name, const std::vector<std::uint64_t>& shape,
             double* data, const std::size_t count)
    {
        if (builder)
        {
            builder->add_real64(name, shape, data, count);
        }
        else
        {
            targets.push_back(ResponseMemoryTarget::real64(name, shape, data, count));
        }
    }

    void add(const std::string& name, const std::vector<std::uint64_t>& shape,
             std::complex<double>* data, const std::size_t count)
    {
        if (builder)
        {
            builder->add_complex128(name, shape, data, count);
        }
        else
        {
            targets.push_back(ResponseMemoryTarget::complex128(name, shape, data, count));
        }
    }

    void add(const std::string& name, const std::vector<std::uint64_t>& shape,
             std::int64_t* data, const std::size_t count)
    {
        if (builder)
        {
            builder->add_int64(name, shape, data, count);
        }
        else
        {
            targets.push_back(ResponseMemoryTarget::int64(name, shape, data, count));
        }
    }

    void matrix(const std::string& name, ModuleBase::matrix& matrix)
    {
        const auto shape = shape2(matrix.nr, matrix.nc);
        const std::size_t count = static_cast<std::size_t>(matrix.nr) * matrix.nc;
        add(name, shape, matrix.c, count);
    }
};

struct KMeshFields
{
    std::vector<double> points;
    std::vector<double> weights;
    std::vector<std::int64_t> spins;
    std::vector<std::int64_t> global_indices;

    explicit KMeshFields(const K_Vectors& kpoints)
    {
        const auto mesh = response_native_kmesh(kpoints);
        for (const auto& point : mesh.points)
        {
            points.insert(points.end(), point.begin(), point.end());
        }
        weights = mesh.weights;
        spins = mesh.spins;
        global_indices = mesh.global_indices;
    }

    void add(NumericFields& fields)
    {
        const int count = weights.size();
        const auto point_shape = shape2(count, 3);
        const auto shape = shape1(weights.size());
        fields.add("kmesh.points", point_shape, points.data(), points.size());
        fields.add("kmesh.weights", shape, weights.data(), weights.size());
        fields.add("kmesh.spins", shape, spins.data(), spins.size());
        fields.add("kmesh.global_indices", shape, global_indices.data(), global_indices.size());
    }
};

template <typename TR>
void append_topology(std::ostream& out, const hamilt::HContainer<TR>& container)
{
    out << ";pairs=" << container.size_atom_pairs();
    for (int pair_index = 0; pair_index < container.size_atom_pairs(); ++pair_index)
    {
        const auto& pair = container.get_atom_pair(pair_index);
        out << ';' << pair.get_atom_i() << ',' << pair.get_atom_j() << ','
            << pair.get_begin_row() << ',' << pair.get_begin_col() << ','
            << pair.get_row_size() << ',' << pair.get_col_size();
        for (int image = 0; image < pair.get_R_size(); ++image)
        {
            const auto r = pair.get_R_index(image);
            out << ':' << r.x << ',' << r.y << ',' << r.z;
        }
    }
}

template <typename TR>
void container_fields(NumericFields& fields, const std::string& prefix,
                      hamilt::HContainer<TR>& container)
{
    for (int pair_index = 0; pair_index < container.size_atom_pairs(); ++pair_index)
    {
        auto& pair = container.get_atom_pair(pair_index);
        const auto shape = shape2(pair.get_row_size(), pair.get_col_size());
        for (int image = 0; image < pair.get_R_size(); ++image)
        {
            const std::string name = prefix + ".pair" + std::to_string(pair_index)
                + ".image" + std::to_string(image);
            fields.add(name, shape, pair.get_HR_values(image).get_pointer(), pair.get_size());
        }
    }
}

void coefficient_fields(NumericFields& fields, const std::string& name,
                         psi::Psi<std::complex<double>>& coefficients)
{
    const int original = coefficients.get_current_k();
    struct RestoreCursor
    {
        psi::Psi<std::complex<double>>& coefficients;
        int index;
        ~RestoreCursor() { coefficients.fix_k(index); }
    } restore = {coefficients, original};
    const auto shape = shape2(coefficients.get_nbands(), coefficients.get_nbasis());
    const std::size_t count = static_cast<std::size_t>(coefficients.get_nbands()) * coefficients.get_nbasis();
    for (int k = 0; k < coefficients.get_nk(); ++k)
    {
        coefficients.fix_k(k);
        const std::string field_name = name + ".k" + std::to_string(k);
        fields.add(field_name, shape, coefficients.get_pointer(), count);
    }
}

void energy_fields(NumericFields& fields, elecstate::fenergy& e)
{
    // Named scalar values, never the byte representation of an owner/struct.
    const std::vector<std::pair<std::string, double*>> entries = {
        {"etot", &e.etot}, {"etot_old", &e.etot_old}, {"etot_delta", &e.etot_delta},
        {"eband", &e.eband}, {"deband", &e.deband}, {"etxc", &e.etxc},
        {"etxcc", &e.etxcc}, {"vtxc", &e.vtxc}, {"ewald", &e.ewald_energy},
        {"hartree", &e.hartree_energy}, {"demet", &e.demet}, {"descf", &e.descf},
        {"exx", &e.exx}, {"ml_exx", &e.ml_exx}, {"efield", &e.efield},
        {"gatefield", &e.gatefield}, {"evdw", &e.evdw}, {"correction_el", &e.correction_el},
        {"etot_harris", &e.etot_harris}, {"deband_harris", &e.deband_harris},
        {"esol_el", &e.esol_el}, {"esol_cav", &e.esol_cav}, {"edftu", &e.edftu},
        {"edeepks_scf", &e.edeepks_scf}, {"edeepks_delta", &e.edeepks_delta},
        {"escon", &e.escon}, {"ekinetic", &e.ekinetic}, {"e_local_pp", &e.e_local_pp}};
    const auto shape = shape1(1);
    for (const auto& entry : entries)
    {
        const std::string name = "energy." + entry.first;
        fields.add(name, shape, entry.second, 1);
    }
}

template <typename TR>
void numerical_fields(const ResponseSolverStateView<TR>& view, NumericFields& fields,
                      std::vector<std::int64_t>& metadata, std::vector<double>& field_state,
                      hamilt::HContainer<TR>& history_h, hamilt::HContainer<TR>& history_s,
                      KMeshFields& kmesh)
{
    fields.add("accepted.metadata", shape1(metadata.size()), metadata.data(), metadata.size());
    fields.add("field.t0", shape1(field_state.size()), field_state.data(), field_state.size());
    kmesh.add(fields);
    coefficient_fields(fields, "psi", *view.coefficients);
    coefficient_fields(fields, "psi_previous", *view.previous_coefficients);
    fields.matrix("wg", view.electronic->wg);
    fields.matrix("ekb", view.electronic->ekb);
    fields.matrix("potential.effective", view.electronic->pot->get_eff_v());
    fields.matrix("potential.smooth", view.electronic->pot->get_veff_smooth());
    fields.matrix("potential.tau", view.electronic->pot->get_eff_vofk());
    fields.matrix("potential.tau_smooth", view.electronic->pot->get_vofk_smooth());
    fields.matrix("potential.vnew", view.electronic->vnew);
    fields.add("potential.fixed", shape1(view.charge->nrxx),
               view.electronic->pot->get_fixed_v(), view.charge->nrxx);
    fields.add("rho", shape1(view.charge->nrxx), view.charge->rho[0], view.charge->nrxx);
    fields.add("rho_saved", shape1(view.charge->nrxx), view.charge->rho_save[0], view.charge->nrxx);
    fields.add("rhog", shape1(view.charge->ngmc), view.charge->rhog[0], view.charge->ngmc);
    fields.add("rhog_saved", shape1(view.charge->ngmc), view.charge->rhog_save[0], view.charge->ngmc);
    fields.add("rho_core", shape1(view.charge->nrxx), view.charge->rho_core, view.charge->nrxx);
    fields.add("rhog_core", shape1(view.charge->ngmc), view.charge->rhog_core, view.charge->ngmc);
    energy_fields(fields, view.electronic->f_en);
    const auto scalar_shape = shape1(1);
    fields.add("fermi.ef", scalar_shape, &view.electronic->eferm.ef, 1);
    fields.add("fermi.ef_up", scalar_shape, &view.electronic->eferm.ef_up, 1);
    fields.add("fermi.ef_dw", scalar_shape, &view.electronic->eferm.ef_dw, 1);
    fields.add("bandgap", scalar_shape, &view.electronic->bandgap, 1);
    auto& electrons = view.electronic->nelec_spin;
    fields.add("nelec_spin", shape1(electrons.size()), electrons.data(), electrons.size());
    auto& dmk = view.density->get_dmk_vec();
    const auto matrix_shape = shape2(view.layout->get_row_size(), view.layout->get_col_size());
    for (std::size_t k = 0; k < dmk.size(); ++k)
    {
        const std::string name = "dmk.k" + std::to_string(k);
        fields.add(name, matrix_shape, dmk[k].data(), dmk[k].size());
    }
    auto& saved = view.density->get_dmr_save();
    for (std::size_t spin = 0; spin < saved.size(); ++spin)
    {
        const std::string name = "dmr_saved.spin" + std::to_string(spin);
        fields.add(name, shape1(saved[spin].size()), saved[spin].data(), saved[spin].size());
    }
    container_fields(fields, "dmr", *view.density->get_dmr_ptr(1));
    container_fields(fields, "hamiltonian.live", *view.hamiltonian_r);
    container_fields(fields, "overlap.live", *view.overlap_r);
    container_fields(fields, "hamiltonian.accepted", history_h);
    container_fields(fields, "overlap.accepted", history_s);
    const int local_hs = view.layout->get_row_size() * view.layout->get_col_size();
    const auto history_shape = shape2(view.kpoints->get_nks(), local_hs);
    fields.add("hamiltonian.previous", history_shape,
        view.previous_h->template data<std::complex<double>>(), view.previous_h->NumElements());
    fields.add("overlap.previous", history_shape,
        view.previous_s->template data<std::complex<double>>(), view.previous_s->NumElements());
}

template <typename TR>
void require_view(const ResponseSolverStateView<TR>& view)
{
    if (!view.cell || !view.input || !view.kpoints || !view.layout || !view.rho_basis
        || !view.charge || !view.electronic || !view.electronic->pot || !view.field
        || !view.coefficients || !view.density || !view.hamiltonian_r || !view.overlap_r || !view.history)
    {
        throw std::logic_error("Response worker has not prepared its native owners");
    }
}

std::vector<double> initial_field_state(const elecstate::TDFieldManager& field)
{
    const auto& e = field.efield_ha();
    const auto& a = field.A_state_ha();
    return {e.x, e.y, e.z, a.x, a.y, a.z};
}
}

void require_response_memory_input(const Input_para& input, const UnitCell& cell,
                                   const bool exact_exchange, const bool full_bz,
                                   const bool tensor_backend)
{
    if (input.device != "cpu" || input.precision != "double" || input.gint_precision != "double"
        || input.td_stype != 2 || !input.td_fixed_sewing_frame
        || (!input.td_kpoint_symmetry && !full_bz)
        || tensor_backend || input.nspin != 1 || cell.get_npol() != 1
        || input.propagator != 3 || !input.td_orthonormalize || input.td_orthonormalize_every != 1)
    {
        throw std::invalid_argument("Response memory requires CPU double, nspin=1, native fixed-sewing sHG");
    }
    if (!module_rt::fixed_sewing_atoms_are_frozen(cell)
        || (input.chg_extrap != "none" && input.chg_extrap != "first-order")
        || ((input.init_wfc == "file" || input.mdp.md_restart) && !native_fixed_frame_restart(input))
        || input.init_chg != "atomic" || input.init_vecpot_file || exact_exchange || input.dft_plus_u
        || input.imp_sol || input.sc_mag_switch || input.deepks_scf || input.rdmft
        || input.cal_stress || input.ocp || input.restart_load || input.lspinorb || input.noncolin
        || input.efield_flag || input.dip_cor_flag || input.gate_flag || input.assume_isolated != "none"
        || input.vdw_method != "none" || cell.ntype <= 0 || input.kpar != 1 || input.bndpar != 1)
    {
        throw std::invalid_argument("Unsupported response memory physics, restart, mobile ions, or charge extrapolation");
    }
    std::string functional = input.dft_functional;
    for (char& letter : functional)
    {
        letter = static_cast<char>(std::tolower(static_cast<unsigned char>(letter)));
    }
    if (functional != "pbe" && functional != "pbesol" && functional != "lda"
        && functional != "pz" && functional != "pw")
    {
        throw std::invalid_argument("Response memory v1 supports only the audited LDA/PBE/PBEsol functionals");
    }
    if (input.ks_solver != "genelpa" && input.ks_solver != "elpa"
        && input.ks_solver != "scalapack_gvx" && input.ks_solver != "lapack")
    {
        throw std::invalid_argument("Response memory requires an audited CPU LCAO eigensolver");
    }
    for (int type = 0; type < cell.ntype; ++type)
    {
        if (cell.atoms[type].ncpp.tvanp || cell.atoms[type].ncpp.pp_type == "PAW")
        {
            throw std::invalid_argument("Response memory v1 requires norm-conserving pseudopotentials");
        }
    }
}

std::function<void(const LCAOForceParts&, const ModuleBase::matrix&)> response_force_observer(
    ModuleBase::matrix* raw_force,
    const std::function<void(const LCAOForceParts&, const ModuleBase::matrix&)>& diagnostics)
{
    return [raw_force, diagnostics](const LCAOForceParts& parts, const ModuleBase::matrix& raw) {
        if (raw_force)
        {
            *raw_force = raw;
        }
        if (diagnostics)
        {
            diagnostics(parts, raw);
        }
    };
}

void require_response_import_stage(int local_failure, const std::string& local_error)
{
    Parallel_Reduce::reduce_max(local_failure);
    if (local_failure != 0)
    {
        const std::string reason = local_error.empty()
            ? "Response memory import validation/restoration failed on another rank"
            : local_error;
        throw std::runtime_error(reason);
    }
}

template <typename TR>
ResponseMemoryIdentity response_solver_identity(const ResponseSolverStateView<TR>& view,
                                                const ResponseMemoryIdentity& supplied)
{
    require_view(view);
    ResponseMemoryIdentity result = supplied;
    std::ostringstream layout;
    layout << std::setprecision(std::numeric_limits<double>::max_digits10)
           << "native-response-layout-v1;";
    const auto& pv = *view.layout;
    layout << pv.get_global_row_size() << ',' << pv.get_global_col_size() << ','
           << pv.get_row_size() << ',' << pv.get_col_size() << ',' << pv.get_block_size()
           << ',' << pv.get_dim0() << ',' << pv.get_dim1() << ',' << pv.get_coord_row()
           << ',' << pv.get_coord_col() << ',' << view.coefficients->get_nbands()
           << ',' << view.coefficients->get_nbasis();
    for (int row = 0; row < pv.get_row_size(); ++row) { layout << ";r" << pv.local2global_row(row); }
    for (int column = 0; column < pv.get_col_size(); ++column) { layout << ";c" << pv.local2global_col(column); }
    const auto& basis = *view.rho_basis;
    layout << ";fft=" << basis.nx << ',' << basis.ny << ',' << basis.nz << ','
           << basis.nrxx << ',' << basis.npw << ',' << basis.nplane << ',' << basis.startz_current;
    for (int g = 0; g < basis.npw; ++g) { layout << ';' << basis.ig2isz[g]; }
    const auto& kpoints = *view.kpoints;
    layout << ";nk=" << kpoints.get_nks() << ',' << kpoints.get_nkstot();
    for (int k = 0; k < kpoints.get_nks(); ++k)
    {
        const auto& point = kpoints.kvec_d[k];
        layout << ';' << point.x << ',' << point.y << ',' << point.z << ','
               << kpoints.wk[k] << ',' << kpoints.isk[k] << ',' << kpoints.ik2iktot[k];
    }
    append_topology(layout, *view.hamiltonian_r);
    append_topology(layout, *view.overlap_r);
    append_topology(layout, *view.density->get_dmr_ptr(1));
    result.layout_fingerprint = layout.str();
    const auto marker = supplied.material_fingerprint.find(";native=");
    const std::string material_source = supplied.material_fingerprint.substr(0, marker);
    std::ostringstream material;
    material << std::setprecision(std::numeric_limits<double>::max_digits10)
             << material_source << ";native=" << view.cell->lat0 << ','
             << view.cell->nat << ',' << view.cell->ntype << ',' << view.input->nelec
             << ',' << view.input->nbands << ',' << view.input->dft_functional
             << ',' << view.input->ecutwfc << ',' << view.input->ecutrho
             << ',' << view.input->ks_solver << ',' << view.input->vl_in_h
             << ',' << view.input->t_in_h << ',' << view.input->vnl_in_h
             << ',' << view.input->vh_in_h << ',' << view.input->vion_in_h
             << ',' << view.input->scf_thr << ',' << view.input->chg_extrap;
    const auto& lattice = view.cell->latvec;
    material << ';' << lattice.e11 << ',' << lattice.e12 << ',' << lattice.e13
             << ',' << lattice.e21 << ',' << lattice.e22 << ',' << lattice.e23
             << ',' << lattice.e31 << ',' << lattice.e32 << ',' << lattice.e33;
    for (int type = 0; type < view.cell->ntype; ++type)
    {
        const auto& atoms = view.cell->atoms[type];
        material << ';' << atoms.label << ',' << atoms.nw << ',' << atoms.na
                 << ',' << atoms.ncpp.zv << ',' << atoms.ncpp.pp_type
                 << ',' << atoms.ncpp.xc_func << ',' << atoms.ncpp.nbeta
                 << ',' << atoms.ncpp.mesh << ',' << atoms.ncpp.nlcc;
        for (int atom = 0; atom < atoms.na; ++atom)
        {
            const auto& position = atoms.taud[atom];
            material << ':' << position.x << ',' << position.y << ',' << position.z;
        }
    }
    result.material_fingerprint = material.str();
    return result;
}

template <typename TR>
ResponseMemoryImage capture_response_solver_state(const ResponseSolverStateView<TR>& view,
                                                 const ResponseMemoryIdentity& identity,
                                                 const ResponseGroundStateMetadata& metadata)
{
    require_view(view);
    const auto occupation = classify_berry_occupations(view.electronic->wg, view.kpoints->wk,
        view.input->nelec, view.input->nspin, 1e-12);
    if (!view.previous_coefficients || !view.previous_h || !view.previous_s
        || !view.history->ready() || view.history->electronic_step() != 0
        || view.history->source_version() != metadata.source_version
        || metadata.source_version == 0 || metadata.scf_iteration <= 0
        || metadata.source_version > static_cast<unsigned long long>(std::numeric_limits<std::int64_t>::max())
        || view.field->current_step() != 0 || !view.electronic->vnew_exist)
    {
        throw std::logic_error("Only a converged t=0 insulating ground state can be frozen");
    }
    // The Berry determinant uses the leading occupied manifold. The native
    // density weights can retain smearing tails and must be copied unchanged.
    if (!occupation.supported())
    {
        throw std::logic_error(occupation.reason);
    }
    ResponseMemoryState accepted;
    accepted.accepted_scf = true;
    const auto actual_identity = response_solver_identity(view, identity);
    ResponseMemoryBuilder builder(actual_identity, accepted);
    auto h = view.history->copy_hamiltonian(0, 0, metadata.source_version);
    auto s = view.history->copy_overlap(0, metadata.source_version);
    auto field = initial_field_state(*view.field);
    const auto& saved = view.density->get_dmr_save();
    std::vector<std::int64_t> metadata_values = {
        static_cast<std::int64_t>(metadata.source_version), metadata.scf_iteration,
        view.electronic->skip_weights, view.electronic->vnew_exist,
        static_cast<std::int64_t>(saved.size()), view.coefficients->get_current_k(),
        view.previous_coefficients->get_current_k()};
    NumericFields fields;
    fields.builder = &builder;
    KMeshFields kmesh(*view.kpoints);
    numerical_fields(view, fields, metadata_values, field, *h, *s, kmesh);
    return builder.finish();
}

template <typename TR>
ResponseGroundStateMetadata restore_response_solver_state(const ResponseSolverStateView<TR>& view,
                                                          const ResponseMemoryImage& image,
                                                          const ResponseMemoryIdentity& identity)
{
    require_view(view);
    const auto actual_identity = response_solver_identity(view, identity);
    image.validate_identity(actual_identity);
    const auto source_mesh = response_image_kmesh(image);
    const auto target_mesh = response_native_kmesh(*view.kpoints);
    if (source_mesh.points != target_mesh.points || source_mesh.weights != target_mesh.weights
        || source_mesh.spins != target_mesh.spins || source_mesh.global_indices != target_mesh.global_indices)
    {
        throw std::invalid_argument("Response image K metadata differs from its native target identity");
    }
    if (!image.state().accepted_scf || image.state().electronic_step != 0
        || image.state().ionic_step != 0 || image.state().time_au != 0.0
        || view.field->current_step() != 0 || !view.previous_coefficients
        || !view.previous_h || !view.previous_s)
    {
        throw std::invalid_argument("Response import requires a fresh prepared t=0 worker");
    }
    std::vector<std::int64_t> metadata(7);
    image.field("accepted.metadata").copy_int64(metadata.data(), metadata.size());
    if (metadata[0] <= 0 || metadata[1] <= 0 || metadata[4] < 0 || metadata[4] > 1
        || metadata[5] < 0 || metadata[5] >= view.kpoints->get_nks()
        || metadata[6] < 0 || metadata[6] >= view.kpoints->get_nks()
        || metadata[3] != 1)
    {
        throw std::invalid_argument("Invalid native response acceptance metadata");
    }
    std::vector<double> field(6);
    image.field("field.t0").copy_real64(field.data(), field.size());
    if (field != initial_field_state(*view.field))
    {
        throw std::invalid_argument("Response branch E(0)/A(0) differs from the frozen mother state");
    }
    const std::size_t saved_count = metadata[4];
    auto& saved = view.density->get_dmr_save();
    saved.resize(saved_count);
    for (auto& values : saved) { values.resize(view.density->get_dmr_ptr(1)->get_nnr()); }
    view.electronic->vnew.create(view.input->nspin, view.charge->nrxx);
    hamilt::HContainer<TR> h(*view.hamiltonian_r);
    hamilt::HContainer<TR> s(*view.overlap_r);
    NumericFields fields;
    KMeshFields kmesh(*view.kpoints);
    numerical_fields(view, fields, metadata, field, h, s, kmesh);
    // The transport validates all fields and targets before touching any value.
    image.restore_fields(actual_identity, fields.targets);
    ResponseGroundStateMetadata result;
    result.source_version = static_cast<unsigned long long>(metadata[0]);
    result.scf_iteration = static_cast<int>(metadata[1]);
    view.electronic->skip_weights = metadata[2] != 0;
    view.electronic->vnew_exist = true;
    view.coefficients->fix_k(static_cast<int>(metadata[5]));
    view.previous_coefficients->fix_k(static_cast<int>(metadata[6]));
    const ModuleBase::Vector3<double> lattice_field(
        2.0 * (view.field->efield_ha() * view.cell->a1) * view.cell->lat0,
        2.0 * (view.field->efield_ha() * view.cell->a2) * view.cell->lat0,
        2.0 * (view.field->efield_ha() * view.cell->a3) * view.cell->lat0);
    const std::vector<hamilt::HContainer<TR>*> spin_h = {&h};
    view.history->capture(spin_h, s, 0, lattice_field, result.source_version);
    const auto occupation = classify_berry_occupations(view.electronic->wg, view.kpoints->wk,
        view.input->nelec, view.input->nspin, 1e-12);
    if (!occupation.supported())
    {
        throw std::invalid_argument(occupation.reason);
    }
    return result;
}

ResponseKMeshDescriptor response_native_kmesh(const K_Vectors& kpoints)
{
    const std::size_t count = kpoints.get_nks();
    if (count == 0 || kpoints.kvec_d.size() < count || kpoints.wk.size() < count
        || kpoints.isk.size() < count || kpoints.ik2iktot.size() < count)
    {
        throw std::invalid_argument("Incomplete native response K metadata");
    }
    ResponseKMeshDescriptor mesh;
    for (std::size_t k = 0; k < count; ++k)
    {
        const auto& point = kpoints.kvec_d[k];
        mesh.points.push_back({{point.x, point.y, point.z}});
        mesh.weights.push_back(kpoints.wk[k]);
        mesh.spins.push_back(kpoints.isk[k]);
        mesh.global_indices.push_back(kpoints.ik2iktot[k]);
    }
    return mesh;
}

void set_response_identity_full_indices(ResponseBranchLayout& evidence)
{
    if (!evidence.identity_map || evidence.full_kpoints == 0
        || evidence.full_kpoints != evidence.representative_kpoints)
    {
        throw std::invalid_argument("Response identity indices require a validated native identity map");
    }
    evidence.representative_full_indices.resize(evidence.representative_kpoints);
    std::iota(evidence.representative_full_indices.begin(), evidence.representative_full_indices.end(), 0);
    const std::array<std::int64_t, 3> zero = {{0, 0, 0}};
    evidence.representative_reciprocal_shifts.assign(evidence.representative_kpoints, zero);
}

void set_response_native_representatives(ResponseBranchLayout& evidence,
    const K_Vectors& full_grid, const K_Vectors& representatives)
{
    const auto full = response_native_kmesh(full_grid);
    const auto target = response_native_kmesh(representatives);
    if (evidence.full_kpoints != full.points.size()
        || evidence.representative_kpoints != target.points.size()
        || evidence.full_to_representative.size() != full.points.size()
        || evidence.member_operations.size() != full.points.size())
    {
        throw std::invalid_argument("Incomplete native restart representative route");
    }
    std::vector<int> indices;
    std::vector<std::array<std::int64_t, 3>> shifts;
    for (std::size_t representative = 0; representative < target.points.size(); ++representative)
    {
        int selected = -1;
        for (std::size_t point = 0; point < full.points.size(); ++point)
        {
            if (evidence.full_to_representative[point] == static_cast<int>(representative)
                && evidence.member_operations[point] == 0)
            {
                if (selected >= 0) { throw std::invalid_argument("Ambiguous native restart identity route"); }
                selected = point;
            }
        }
        if (selected < 0) { throw std::invalid_argument("Missing native restart identity route"); }
        double residual = 0.0;
        const auto shift = response_k_reciprocal_shift(full.points[selected], target.points[representative], residual);
        if (residual > 1e-12) { throw std::invalid_argument("Native restart representative differs from its full-grid point"); }
        indices.push_back(selected);
        shifts.push_back(shift);
    }
    evidence.representative_full_indices.swap(indices);
    evidence.representative_reciprocal_shifts.swap(shifts);
}

namespace
{
void append_check(ResponseBranchLayout& evidence, const std::string& name,
                  const double measured, const double tolerance)
{
    ResponseCompatibilityCheck check;
    check.name = name;
    check.performed = true;
    check.measured = measured;
    check.tolerance = tolerance;
    evidence.compatibility.push_back(check);
}

void require_tolerance(const double tolerance)
{
    if (!std::isfinite(tolerance) || tolerance <= 0.0 || tolerance > 1e-8)
    {
        throw std::invalid_argument("Response symmetry compatibility tolerance must be in (0, 1e-8]");
    }
}

double point_distance(const std::array<double, 3>& first, const std::array<double, 3>& second)
{
    double distance = 0.0;
    for (int axis = 0; axis < 3; ++axis)
    {
        if (!std::isfinite(first[axis]) || !std::isfinite(second[axis]))
        {
            throw std::invalid_argument("Nonfinite response K coordinate");
        }
        distance = std::max(distance, std::abs(first[axis] - second[axis]));
    }
    return distance;
}

void verify_source_mesh(const ResponseKMeshDescriptor& source,
                        const ResponseKMeshDescriptor& native, ResponseBranchLayout& evidence)
{
    if (source.points.size() != native.points.size() || source.weights.size() != native.weights.size()
        || source.spins != native.spins || source.global_indices != native.global_indices)
    {
        throw std::invalid_argument("Mother K metadata does not match the native full-grid order/spin/index");
    }
    double coordinate_error = 0.0;
    double weight_error = 0.0;
    for (std::size_t k = 0; k < native.points.size(); ++k)
    {
        coordinate_error = std::max(coordinate_error, point_distance(source.points[k], native.points[k]));
        const double reference = std::abs(native.weights[k]);
        if (!std::isfinite(source.weights[k]) || !std::isfinite(reference) || reference <= 0.0)
        {
            throw std::invalid_argument("Invalid response full-grid K weight");
        }
        const double relative = std::abs(source.weights[k] - native.weights[k]) / reference;
        weight_error = std::max(weight_error, relative);
    }
    append_check(evidence, "source_full_k_coordinates_max_abs", coordinate_error, 1e-12);
    append_check(evidence, "source_full_k_weights_relative", weight_error, 1e-12);
    append_check(evidence, "source_full_k_spins_and_indices", 0.0, 0.0);
    if (coordinate_error > 1e-12 || weight_error > 1e-12)
    {
        throw std::invalid_argument("Mother K metadata differs from the native full grid beyond its compatibility bound");
    }
}

struct Difference
{
    double maximum = 0.0;
    double reference = 0.0;

    template <typename T>
    void compare(const std::vector<T>& actual, const std::vector<T>& expected)
    {
        if (actual.size() != expected.size())
        {
            throw std::invalid_argument("Response compatibility arrays have different extents");
        }
        for (std::size_t index = 0; index < actual.size(); ++index)
        {
            const double difference = std::abs(actual[index] - expected[index]);
            const double magnitude = std::abs(expected[index]);
            if (!std::isfinite(difference) || !std::isfinite(magnitude))
            {
                throw std::invalid_argument("Nonfinite response compatibility value");
            }
            maximum = std::max(maximum, difference);
            reference = std::max(reference, magnitude);
        }
    }

    bool publish(ResponseBranchLayout& evidence, const std::string& name, const double tolerance)
    {
        Parallel_Reduce::reduce_max(maximum);
        Parallel_Reduce::reduce_max(reference);
        double relative = 0.0;
        if (reference > 0.0) { relative = maximum / reference; }
        else if (maximum > 0.0) { relative = std::numeric_limits<double>::infinity(); }
        append_check(evidence, name + "_max_abs", maximum, tolerance);
        append_check(evidence, name + "_relative", relative, tolerance);
        return maximum <= tolerance && relative <= tolerance;
    }
};
}

template <typename TR>
ResponseMemoryImage derive_response_solver_branch(const ResponseSolverStateView<TR>& view,
    const K_Vectors& full_grid, const ResponseMemoryImage& source,
    const ResponseMemoryIdentity& supplied, ResponseBranchLayout& evidence)
{
    require_view(view);
    const auto source_mesh = response_image_kmesh(source);
    const auto native_full_mesh = response_native_kmesh(full_grid);
    verify_source_mesh(source_mesh, native_full_mesh, evidence);

    // The candidate retains every actual target AO/FFT/sparse-layout value.
    // Only K values already checked against the native full view are supplied
    // from the producer, preserving legitimate normalization-rounding bits.
    // K_Vectors has no copy constructor. Construct the narrow view rather than
    // copying its unrelated grid/communicator owners.
    K_Vectors source_grid;
    source_grid.set_nks(full_grid.get_nks());
    source_grid.set_nkstot(full_grid.get_nkstot());
    source_grid.kvec_d.resize(source_mesh.points.size());
    source_grid.wk.resize(source_mesh.points.size());
    source_grid.isk.resize(source_mesh.points.size());
    source_grid.ik2iktot.resize(source_mesh.points.size());
    for (std::size_t k = 0; k < source_mesh.points.size(); ++k)
    {
        const auto& point = source_mesh.points[k];
        source_grid.kvec_d[k] = ModuleBase::Vector3<double>(point[0], point[1], point[2]);
        source_grid.wk[k] = source_mesh.weights[k];
        source_grid.isk[k] = static_cast<int>(source_mesh.spins[k]);
        source_grid.ik2iktot[k] = static_cast<int>(source_mesh.global_indices[k]);
    }
    auto full_view = view;
    full_view.kpoints = &source_grid;
    const auto strict_source_identity = response_solver_identity(full_view, supplied);
    source.validate_identity(strict_source_identity);
    const auto actual_target_identity = response_solver_identity(view, supplied);
    evidence.common_layout_verified = true;
    evidence.source_layout_id = strict_source_identity.layout_fingerprint;
    evidence.target_layout_id = actual_target_identity.layout_fingerprint;
    append_check(evidence, "strict_source_and_common_layout_identity", 0.0, 0.0);

    ResponseKBranchMapping mapping;
    mapping.source = source_mesh;
    mapping.target = response_native_kmesh(*view.kpoints);
    mapping.full_to_representative = evidence.full_to_representative;
    mapping.member_operations = evidence.member_operations;
    mapping.restoration_indices = evidence.restoration_indices;
    mapping.star_sizes = evidence.star_sizes;
    mapping.permitted_operations = evidence.permitted_operations;
    if (mapping.full_to_representative.size() != mapping.source.points.size()
        || mapping.member_operations.size() != mapping.source.points.size())
    {
        throw std::invalid_argument("Incomplete native full-to-representative import route");
    }
    double representative_error = 0.0;
    for (std::size_t representative = 0; representative < mapping.target.points.size(); ++representative)
    {
        int matching_full = -1;
        for (std::size_t full = 0; full < mapping.source.points.size(); ++full)
        {
            if (mapping.full_to_representative[full] == static_cast<int>(representative)
                && mapping.member_operations[full] == 0)
            {
                if (matching_full >= 0) { throw std::invalid_argument("Ambiguous native identity route for a representative mother K point"); }
                matching_full = full;
            }
        }
        if (matching_full < 0)
        {
            throw std::invalid_argument("Representative K point has no native identity route to the mother grid");
        }
        double residual = 0.0;
        const auto shift = response_k_reciprocal_shift(mapping.source.points[matching_full],
            mapping.target.points[representative], residual);
        representative_error = std::max(representative_error, residual);
        mapping.source_full_indices.push_back(matching_full);
        mapping.source_reciprocal_shifts.push_back(shift);
    }
    evidence.representative_full_indices = mapping.source_full_indices;
    evidence.representative_reciprocal_shifts = mapping.source_reciprocal_shifts;
    append_check(evidence, "representative_source_coordinates_max_abs", representative_error, 1e-12);
    return derive_response_k_branch(source, strict_source_identity, actual_target_identity, mapping);
}

template <typename TR>
void validate_response_branch_density(const ResponseSolverStateView<TR>& view,
    const ResponseMemoryImage& source, const UnitaryFullState& accepted,
    const double tolerance, ResponseBranchLayout& evidence)
{
    Difference dmk;
    Difference weights;
    Difference dmr;
    int failure = 0;
    std::string error;
    try
    {
        require_view(view);
        require_tolerance(tolerance);
        accepted.require_accepted();
        const std::size_t full_count = accepted.full_points().size();
        if (accepted.dmk().size() != full_count || source.field("wg").shape()
            != shape2(full_count, view.input->nbands))
        {
            throw std::invalid_argument("Response full-state compatibility shape mismatch");
        }
        std::vector<double> source_weights(source.field("wg").count());
        source.field("wg").copy_real64(source_weights.data(), source_weights.size());
        const auto& restored_weights = accepted.weights();
        const std::size_t weight_count = static_cast<std::size_t>(restored_weights.nr) * restored_weights.nc;
        const std::vector<double> target_weights(restored_weights.c, restored_weights.c + weight_count);
        weights.compare(target_weights, source_weights);
        for (std::size_t k = 0; k < full_count; ++k)
        {
            const auto& field = source.field("dmk.k" + std::to_string(k));
            std::vector<std::complex<double>> values(field.count());
            field.copy_complex128(values.data(), values.size());
            dmk.compare(accepted.dmk()[k], values);
        }
        // Fold the very same accepted full DMK at t=0. No density projection,
        // potential rebuild, history mutation, or additional K weighting.
        const int points = full_count;
        module_dm::DensityMatrix<std::complex<double>, double> restored(
            view.layout, 1, accepted.full_points(), points, 1);
        restored.init_dmr(*view.density->get_dmr_ptr(1));
        restored.get_dmk_vec() = accepted.dmk();
        restored.cal_dmr(-1);
        const auto& container = *restored.get_dmr_ptr(1);
        for (int pair_index = 0; pair_index < container.size_atom_pairs(); ++pair_index)
        {
            const auto& pair = container.get_atom_pair(pair_index);
            for (int image = 0; image < pair.get_R_size(); ++image)
            {
                const std::string name = "dmr.pair" + std::to_string(pair_index)
                    + ".image" + std::to_string(image);
                const auto& field = source.field(name);
                std::vector<double> values(field.count());
                field.copy_real64(values.data(), values.size());
                const auto* data = pair.get_HR_values(image).get_pointer();
                std::vector<double> target;
                if (pair.get_size() > 0) { target.assign(data, data + pair.get_size()); }
                dmr.compare(target, values);
            }
        }
    }
    catch (const std::exception& exception)
    {
        failure = 1;
        error = exception.what();
    }
    require_response_import_stage(failure, error);
    const bool dmk_valid = dmk.publish(evidence, "dmk", tolerance);
    const bool weights_valid = weights.publish(evidence, "weight", tolerance);
    const bool dmr_valid = dmr.publish(evidence, "dmr", tolerance);
    if (!dmk_valid || !weights_valid || !dmr_valid)
    {
        throw std::invalid_argument("Mother state is not covariant under the requested representative-K compression");
    }
}

template <typename TR>
void validate_response_branch_operators(const ResponseSolverStateView<TR>& view,
    const K_Vectors& full_grid, UnitaryEndpointHamilt& endpoint,
    const double tolerance, ResponseBranchLayout& evidence)
{
    int failure = 0;
    std::string error;
    std::vector<std::vector<std::complex<double>>> h;
    std::vector<std::vector<std::complex<double>>> s;
    try
    {
        require_view(view);
        require_tolerance(tolerance);
        const std::size_t count = full_grid.get_nks();
        const std::size_t local_size = view.layout->get_local_size();
        h.resize(count);
        s.resize(count);
        for (std::size_t point = 0; point < count; ++point)
        {
            h[point].resize(local_size);
            s[point].resize(local_size);
        }
    }
    catch (const std::exception& exception)
    {
        failure = 1;
        error = exception.what();
    }
    require_response_import_stage(failure, error);
    const auto& state_a = view.field->A_state_ha();
    const auto audit = ModuleSymmetry::Symmetry_rotation_k::make_full_grid_sewing_audit(
        full_grid, *view.cell, *view.layout, view.input->nspin, evidence.permitted_operations,
        state_a, 0, ModuleSymmetry::SewingTimeLayer::Endpoint);
    const std::size_t count = audit.full_points.size();
    const std::size_t local_size = view.layout->get_local_size();
    std::map<int, std::vector<std::complex<double>>> connections;
    std::vector<const std::vector<std::complex<double>>*> sewing_tiles;
    std::vector<const std::vector<std::complex<double>>*> connection_tiles;
    try
    {
        if (count != h.size() || audit.pairs.empty())
        {
            throw std::invalid_argument("Response operator audit has an incomplete native full grid");
        }
        const auto e = view.field->efield_ha();
        for (const int operation : evidence.permitted_operations)
        {
            auto connection = module_rt::make_center_sewing_connection(
                *view.cell, *view.layout, view.input->nspin, operation, e);
            connections.emplace(operation, std::move(connection));
        }
        for (const auto& pair : audit.pairs)
        {
            if (pair.source < 0 || pair.target < 0
                || static_cast<std::size_t>(pair.source) >= count
                || static_cast<std::size_t>(pair.target) >= count)
            {
                throw std::invalid_argument("Response operator audit has an invalid source/target index");
            }
            const auto& sewing = audit.snapshot.matrices.at(pair.source).at(pair.operation);
            const auto& connection = connections.at(pair.operation);
            if (sewing.size() < local_size || connection.size() < local_size)
            {
                throw std::invalid_argument("Response operator audit has an incomplete local tile");
            }
            sewing_tiles.push_back(&sewing);
            connection_tiles.push_back(&connection);
        }
    }
    catch (const std::exception& exception)
    {
        failure = 1;
        error = exception.what();
    }
    // All local allocation, map access, and connection preparation finishes
    // before the next endpoint/covariance collective is entered.
    require_response_import_stage(failure, error);
    for (std::size_t point = 0; point < count; ++point)
    {
        endpoint.updateHk(point);
        hamilt::MatrixBlock<std::complex<double>> hb;
        hamilt::MatrixBlock<std::complex<double>> sb;
        endpoint.matrix(hb, sb);
        const bool valid_tile = hb.row * hb.col == local_size && sb.row * sb.col == local_size
            && (local_size == 0 || (hb.p != nullptr && sb.p != nullptr));
        if (!valid_tile) { failure = 1; }
        else if (local_size > 0)
        {
            std::copy_n(hb.p, local_size, h[point].begin());
            std::copy_n(sb.p, local_size, s[point].begin());
        }
    }
    endpoint.updateHk(0);
    require_response_import_stage(failure, "Response endpoint has an incompatible local H/S tile");
    module_rt::SewingOperatorResidual maximum;
    double overlap_absolute_bound = tolerance;
    double generator_absolute_bound = tolerance;
    std::ostringstream pair_diagnostics;
    pair_diagnostics << std::setprecision(17);
    for (std::size_t index = 0; index < audit.pairs.size(); ++index)
    {
        const auto& pair = audit.pairs[index];
        const auto& sewing = *sewing_tiles[index];
        const auto& connection = *connection_tiles[index];
        const auto residual = module_rt::measure_sewing_operator_covariance(
            h[pair.source], s[pair.source], h[pair.target], s[pair.target],
            sewing, connection, *view.layout);
        // The compatibility contract is relative to the native operator norm.
        // An additional unscaled absolute veto mixes dimensionless S and H in
        // Ry and changes acceptance with operator size/units. Keep absolute
        // evidence, with bounds consistent with the unchanged relative test.
        const double s_bound = tolerance * std::max(1.0, residual.overlap_reference_frobenius);
        const double h_bound = tolerance * std::max(1.0, residual.generator_reference_frobenius);
        overlap_absolute_bound = std::max(overlap_absolute_bound, s_bound);
        generator_absolute_bound = std::max(generator_absolute_bound, h_bound);
        // Preserve the first failing route before the worker can lose its
        // in-memory layout evidence during exception unwinding.
        if (pair_diagnostics.str().empty()
            && (!std::isfinite(residual.overlap_max) || !std::isfinite(residual.overlap_relative)
                || !std::isfinite(residual.generator_max) || !std::isfinite(residual.generator_relative)
                || !std::isfinite(residual.unitary_max) || residual.overlap_max > s_bound
                || residual.overlap_relative > tolerance || residual.generator_max > h_bound
                || residual.generator_relative > tolerance || residual.unitary_max > tolerance))
        {
            pair_diagnostics << " first_failing_route=(source=" << pair.source
                << ",target=" << pair.target << ",operation=" << pair.operation
                << ",S_abs=" << residual.overlap_max << ",S_rel=" << residual.overlap_relative
                << ",H_abs_Ry=" << residual.generator_max << ",H_rel=" << residual.generator_relative
                << ",S_abs_bound=" << s_bound << ",H_abs_bound_Ry=" << h_bound
                << ",unitary_abs=" << residual.unitary_max << ")";
        }
        maximum.overlap_max = std::max(maximum.overlap_max, residual.overlap_max);
        maximum.overlap_relative = std::max(maximum.overlap_relative, residual.overlap_relative);
        maximum.generator_max = std::max(maximum.generator_max, residual.generator_max);
        maximum.generator_relative = std::max(maximum.generator_relative, residual.generator_relative);
        maximum.unitary_max = std::max(maximum.unitary_max, residual.unitary_max);
    }
    append_check(evidence, "overlap_max_abs", maximum.overlap_max, overlap_absolute_bound);
    append_check(evidence, "overlap_relative", maximum.overlap_relative, tolerance);
    append_check(evidence, "generator_max_abs", maximum.generator_max, generator_absolute_bound);
    append_check(evidence, "generator_relative", maximum.generator_relative, tolerance);
    append_check(evidence, "unitary_max_abs", maximum.unitary_max, tolerance);
    if (!pair_diagnostics.str().empty()
        || !std::isfinite(maximum.overlap_max) || !std::isfinite(maximum.overlap_relative)
        || !std::isfinite(maximum.generator_max) || !std::isfinite(maximum.generator_relative)
        || !std::isfinite(maximum.unitary_max) || maximum.overlap_max > overlap_absolute_bound
        || maximum.overlap_relative > tolerance || maximum.generator_max > generator_absolute_bound
        || maximum.generator_relative > tolerance || maximum.unitary_max > tolerance)
    {
        std::ostringstream message;
        message << std::setprecision(17)
            << "Mother H/S operators fail the requested native sewing covariance bound"
            << ": tolerance=" << tolerance << ", S_abs=" << maximum.overlap_max
            << ", S_rel=" << maximum.overlap_relative << ", H_abs_Ry=" << maximum.generator_max
            << ", H_rel=" << maximum.generator_relative << ", unitary_abs=" << maximum.unitary_max
            << ", S_abs_bound=" << overlap_absolute_bound << ", H_abs_bound_Ry=" << generator_absolute_bound
            << pair_diagnostics.str();
        throw std::invalid_argument(message.str());
    }
}

#define INSTANTIATE_RESPONSE_STATE(TR) \
    template ResponseMemoryIdentity response_solver_identity(const ResponseSolverStateView<TR>&, const ResponseMemoryIdentity&); \
    template ResponseMemoryImage capture_response_solver_state(const ResponseSolverStateView<TR>&, const ResponseMemoryIdentity&, const ResponseGroundStateMetadata&); \
    template ResponseGroundStateMetadata restore_response_solver_state(const ResponseSolverStateView<TR>&, const ResponseMemoryImage&, const ResponseMemoryIdentity&); \
    template ResponseMemoryImage derive_response_solver_branch(const ResponseSolverStateView<TR>&, const K_Vectors&, const ResponseMemoryImage&, const ResponseMemoryIdentity&, ResponseBranchLayout&); \
    template void validate_response_branch_density(const ResponseSolverStateView<TR>&, const ResponseMemoryImage&, const UnitaryFullState&, double, ResponseBranchLayout&); \
    template void validate_response_branch_operators(const ResponseSolverStateView<TR>&, const K_Vectors&, UnitaryEndpointHamilt&, double, ResponseBranchLayout&)

INSTANTIATE_RESPONSE_STATE(double);
INSTANTIATE_RESPONSE_STATE(std::complex<double>);
#undef INSTANTIATE_RESPONSE_STATE
}
