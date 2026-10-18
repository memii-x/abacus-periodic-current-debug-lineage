#include "response_solver_state.h"

#include "response_memory_image.h"
#include "real_space_hs_history.h"
#include "unitary_full_state.h"
#include "fixed_sewing_frame.h"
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
#include <memory>
#include <sstream>
#include <stdexcept>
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
                      hamilt::HContainer<TR>& history_h, hamilt::HContainer<TR>& history_s)
{
    fields.add("accepted.metadata", shape1(metadata.size()), metadata.data(), metadata.size());
    fields.add("field.t0", shape1(field_state.size()), field_state.data(), field_state.size());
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
        || input.td_stype != 2 || !input.td_fixed_sewing_frame || input.td_kpoint_symmetry
        || !full_bz || tensor_backend || input.nspin != 1 || cell.get_npol() != 1
        || input.propagator != 3 || !input.td_orthonormalize || input.td_orthonormalize_every != 1)
    {
        throw std::invalid_argument("Response memory requires CPU double, nspin=1, native full-BZ fixed-sewing sHG");
    }
    if (!module_rt::fixed_sewing_atoms_are_frozen(cell)
        || input.chg_extrap != "none" || input.init_wfc == "file" || input.init_chg != "atomic"
        || input.mdp.md_restart || input.init_vecpot_file || exact_exchange || input.dft_plus_u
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
    if (!view.previous_coefficients || !view.previous_h || !view.previous_s
        || !view.history->ready() || view.history->electronic_step() != 0
        || view.history->source_version() != metadata.source_version
        || metadata.source_version == 0 || metadata.scf_iteration <= 0
        || metadata.source_version > static_cast<unsigned long long>(std::numeric_limits<std::int64_t>::max())
        || view.field->current_step() != 0 || !view.electronic->vnew_exist
        || !valid_insulating_berry_weights(view.electronic->wg, view.kpoints->wk,
            view.input->nelec, view.input->nspin, 1e-12))
    {
        throw std::logic_error("Only a converged t=0 insulating ground state can be frozen");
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
    numerical_fields(view, fields, metadata_values, field, *h, *s);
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
    numerical_fields(view, fields, metadata, field, h, s);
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
    if (!valid_insulating_berry_weights(view.electronic->wg, view.kpoints->wk,
        view.input->nelec, view.input->nspin, 1e-12))
    {
        throw std::invalid_argument("Imported mother state has unsupported occupations");
    }
    return result;
}

#define INSTANTIATE_RESPONSE_STATE(TR) \
    template ResponseMemoryIdentity response_solver_identity(const ResponseSolverStateView<TR>&, const ResponseMemoryIdentity&); \
    template ResponseMemoryImage capture_response_solver_state(const ResponseSolverStateView<TR>&, const ResponseMemoryIdentity&, const ResponseGroundStateMetadata&); \
    template ResponseGroundStateMetadata restore_response_solver_state(const ResponseSolverStateView<TR>&, const ResponseMemoryImage&, const ResponseMemoryIdentity&)

INSTANTIATE_RESPONSE_STATE(double);
INSTANTIATE_RESPONSE_STATE(std::complex<double>);
#undef INSTANTIATE_RESPONSE_STATE
}
