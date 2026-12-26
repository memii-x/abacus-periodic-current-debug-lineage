#if defined(__MPI) && defined(__MKL)
#include "source_lcao/module_dftu/dftu_spinor_state.h"
#include "esolver_ks_lcao.h"
#include "source_estate/module_charge/chg_drho.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_pw/module_pwdft/dftu_base_io.h"
#include "source_lcao/setup_dftu_lcao.h"
#include "source_base/parallel_reduce.h"
#include "source_lcao/module_rt/hg_fft_it.h"
#include "source_lcao/module_rt/band_energy.h"
#include "source_lcao/module_rt/hg_field_mesh.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_base/global_variable.h"
#include "source_base/tool_quit.h"
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_unk/berryphase.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/rho_tau_lcao.h"
#ifdef __EXX
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif
#include "source_io/module_wf/hg_material_frame.h"
#include "source_lcao/module_rt/hg_symmetry.h"
#include "source_lcao/module_rt/link_gradient.h"
#include "source_lcao/module_rt/unitary_full_state.h"
#include "source_lcao/module_rt/zone_policy.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_cell/module_symmetry/symm_rotation_k.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <limits>
#include <mkl_cblas.h>
#include <mkl_lapacke.h>

namespace
{
using Vec = ModuleBase::Vector3<double>;
using Z = std::complex<double>;

void require_hg(bool condition, const std::string &message)
{
    if (!condition)
    {
        ModuleBase::WARNING_QUIT("HG-IT", message);
    }
}

// Metric-independent occupied subspace mismatch: ||(I - Q_a Q_a^H) Q_b||_F / sqrt(occ),
// where Q_a, Q_b are Euclidean-orthonormal QR bases of span(c_a) and span(c_b).
// Returns false if any coefficient is non-finite, either block is rank-deficient, or QR/overlap fails.
bool occupied_subspace_distance(int n, int occ, const Z *c_a, const Z *c_b, double &distance)
{
    distance = 1.0;
    if (n <= 0 || occ < 0 || occ > n)
    {
        return false;
    }
    if (occ == 0)
    {
        distance = 0.0;
        return true;
    }
    const size_t no = static_cast<size_t>(n) * static_cast<size_t>(occ);
    for (size_t i = 0; i < no; ++i)
    {
        if (!std::isfinite(c_a[i].real()) || !std::isfinite(c_a[i].imag())
            || !std::isfinite(c_b[i].real()) || !std::isfinite(c_b[i].imag()))
        {
            return false;
        }
    }
    std::vector<Z> qa(c_a, c_a + no);
    std::vector<Z> qb(c_b, c_b + no);
    std::vector<Z> tau_a(static_cast<size_t>(occ));
    std::vector<Z> tau_b(static_cast<size_t>(occ));
    auto *qa_ptr = reinterpret_cast<lapack_complex_double *>(qa.data());
    auto *qb_ptr = reinterpret_cast<lapack_complex_double *>(qb.data());
    auto *tau_a_ptr = reinterpret_cast<lapack_complex_double *>(tau_a.data());
    auto *tau_b_ptr = reinterpret_cast<lapack_complex_double *>(tau_b.data());
    auto check_qr_full_rank = [&](const std::vector<Z> &qr) -> bool
    {
        double max_r = 0.0;
        double min_r = std::numeric_limits<double>::infinity();
        for (int i = 0; i < occ; ++i)
        {
            const Z diag = qr[static_cast<size_t>(i) + static_cast<size_t>(n) * static_cast<size_t>(i)];
            const double abs_r = std::abs(diag);
            if (!std::isfinite(abs_r))
            {
                return false;
            }
            if (abs_r > max_r)
            {
                max_r = abs_r;
            }
            if (abs_r < min_r)
            {
                min_r = abs_r;
            }
        }
        return std::isfinite(max_r) && std::isfinite(min_r) && max_r > 1.0e-12 && min_r >= 1.0e-8 * max_r;
    };
    const int info_qa = LAPACKE_zgeqrf(LAPACK_COL_MAJOR, n, occ, qa_ptr, n, tau_a_ptr);
    if (info_qa != 0 || !check_qr_full_rank(qa))
    {
        return false;
    }
    if (LAPACKE_zungqr(LAPACK_COL_MAJOR, n, occ, occ, qa_ptr, n, tau_a_ptr) != 0)
    {
        return false;
    }
    const int info_qb = LAPACKE_zgeqrf(LAPACK_COL_MAJOR, n, occ, qb_ptr, n, tau_b_ptr);
    if (info_qb != 0 || !check_qr_full_rank(qb))
    {
        return false;
    }
    if (LAPACKE_zungqr(LAPACK_COL_MAJOR, n, occ, occ, qb_ptr, n, tau_b_ptr) != 0)
    {
        return false;
    }
    std::vector<Z> overlap(static_cast<size_t>(occ) * static_cast<size_t>(occ), Z(0.0, 0.0));
    const Z one(1.0, 0.0);
    const Z zero(0.0, 0.0);
    cblas_zgemm(CblasColMajor, CblasConjTrans, CblasNoTrans, occ, occ, n,
                &one, qa.data(), n, qb.data(), n, &zero, overlap.data(), occ);
    double overlap_norm2 = 0.0;
    for (const Z &v : overlap)
    {
        if (!std::isfinite(v.real()) || !std::isfinite(v.imag()))
        {
            return false;
        }
        overlap_norm2 += std::norm(v);
    }
    if (!std::isfinite(overlap_norm2)
        || overlap_norm2 > static_cast<double>(occ) + 1.0e-8 * static_cast<double>(occ))
    {
        return false;
    }
    const double raw_diff2 = static_cast<double>(occ) - overlap_norm2;
    const double diff2 = raw_diff2 > 0.0 ? raw_diff2 : 0.0;
    distance = std::sqrt(diff2 / static_cast<double>(occ));
    return std::isfinite(distance);
}

} // namespace
namespace ModuleESolver
{
template <>
void ESolver_KS_LCAO<Z, double>::solve_hg(UnitCell &cell, int istep)
{
    solve_hg_material(cell, istep, nullptr);
}

template <>
void ESolver_KS_LCAO<Z, Z>::solve_hg(UnitCell &cell, int istep)
{
    solve_hg_material(cell, istep, nullptr);
}

template <>
void ESolver_KS_LCAO<Z, double>::solve_hg_handoff(UnitCell &cell, int istep, const HgRtHandoffContext *rt_ctx)
{
    solve_hg_material(cell, istep, rt_ctx);
}

template <>
void ESolver_KS_LCAO<Z, Z>::solve_hg_handoff(UnitCell &cell, int istep, const HgRtHandoffContext *rt_ctx)
{
    solve_hg_material(cell, istep, rt_ctx);
}

template <class TK, class TR>
void ESolver_KS_LCAO<TK, TR>::solve_hg_material(UnitCell &cell, int istep, const HgRtHandoffContext *rt_ctx)
{
    const Input_para &in = *this->inp_;
    Plus_U_Base &dftu = *this->dftu_;
    dftu.spinor_state.reset();
    if (in.dft_plus_u && in.nspin == 4)
    {
        dftu.set_occmat_stale();
    }
    const int nk = kv.get_nks();
    const int n = pv.get_global_row_size();
    const int nb = in.nbands;
    const bool handoff = in.rt_imag_time();
    const bool use_wilson = in.imag_time_method == "wilson";
    const int capacity = in.nspin == 1 ? 2 : 1;
    const int channels = in.nspin == 2 ? 2 : 1;
    const int spatial_points = nk / channels;
    require_hg(in.imag_time_method == "wilson" || in.imag_time_method == "fft",
               "imag_time_method must be wilson or fft.");
    require_hg(in.nspin == 1 || in.nspin == 2 || in.nspin == 4, "Unsupported HG spin representation.");
    require_hg(
        channels == 1 || in.static_imag_time() || (in.esolver_type == "tddft" && istep == 0),
        "Collinear imag_time is implemented for static KS and the initial RT frame.");
    require_hg(
        in.smearing_method == "fixed" && !in.ocp && nb <= n && in.nelec > 0 && in.nelec < capacity * channels * n,
        "HG-IT requires an integer-occupied insulator with an empty AO complement.");
    require_hg(spatial_points > 0, "An empty k mesh cannot define an HG occupied manifold.");
    if (channels == 2)
    {
        require_hg(nk == 2 * spatial_points && spatial_points > 0, "Incomplete collinear k mesh.");
        for (int k = 0; k < spatial_points; ++k)
        {
            require_hg(
                kv.isk[k] == 0 && kv.isk[k + spatial_points] == 1 &&
                    (kv.kvec_d[k] - kv.kvec_d[k + spatial_points]).norm() < 1e-12 &&
                    std::abs(kv.wk[k] - kv.wk[k + spatial_points]) < 1e-12,
                "Collinear HG-IT needs matching up- and down-spin k meshes.");
        }
    }
    require_hg(
        (in.ks_solver == "scalapack_gvx" || in.ks_solver == "genelpa" || in.ks_solver == "elpa")
            && in.kpar == 1 && in.bndpar == 1 && nk == kv.get_nkstot() && !in.gamma_only && in.device != "gpu",
        "HG-IT requires a column-major complex-k CPU BLACS layout in one k pool.");
    require_hg(
        in.imag_time_step > 0 && std::isfinite(in.imag_time_step) && in.imag_time_thr > 0
            && std::isfinite(in.imag_time_thr) && in.scf_nmax > 0,
        "Invalid imag_time iteration parameters.");
    require_hg(!in.deepks_scf && !in.rdmft, "Available HG energy and force terms cover LDA, GGA, Hubbard U and HSE.");
    require_hg(
        in.dft_plus_u != 2, "Use dft_plus_u 1 for HG. The legacy Mulliken operator is only assembled at k points.");
    require_hg(
        !in.dft_plus_u || !in.yukawa_potential,
        "HG ion forces use fixed Hubbard parameters; density-dependent Yukawa U requires a response force.");
    require_hg(
        !in.dft_plus_u || (in.occ_mat_ctrl == 0 && (handoff || !in.mixing_dftu)),
        "imag_time requires occ_mat_ctrl 0 and mixing_dftu 0.");
    require_hg(!in.sc_mag_switch, "HG ion forces do not include a constrained magnetic-moment functional.");
    const Vec applied = in.static_efield_cart();
    const double amplitude = applied.norm();
    const Vec unit = amplitude > 0.0 ? applied / amplitude : Vec{};
    const double field = in.static_efield_ry_bohr().norm();
    require_hg(!in.cal_stress, "imag_time supports fixed-cell energies and forces; cell stress is not implemented.");
    const bool rt_reduced_handoff = handoff && rt_ctx != nullptr && !rt_ctx->identity_full_bz;
    if (rt_reduced_handoff)
    {
        require_hg(rt_ctx->full_grid != nullptr && rt_ctx->unitary_map != nullptr
                       && rt_ctx->sewing != nullptr && bool(rt_ctx->restore_trial_dmr),
                   "Incomplete RT symmetry handoff context.");
        require_hg(field == 0.0 || use_wilson,
                   "Finite-field reduced-k imag_time tddft handoff requires imag_time_method wilson.");
    }
    const Vec sweep_mesh_dir = rt_reduced_handoff ? Vec{} : unit;
    hg_fft::FieldMesh mesh(cell, kv, sweep_mesh_dir);
    std::unique_ptr<hg_fft::FieldMesh> rt_full_mesh;
    int rt_full_spatial = spatial_points;
    std::vector<int> rt_rep_to_full;
    if (rt_reduced_handoff)
    {
        rt_rep_to_full = material_frame::representative_full_indices(*rt_ctx->unitary_map);
        rt_full_spatial = static_cast<int>(rt_ctx->unitary_map->full_points.size());
        require_hg(static_cast<int>(rt_rep_to_full.size()) == spatial_points,
                   "RT symmetry handoff representative count mismatch.");
        if (field > 0.0)
        {
            rt_full_mesh.reset(new hg_fft::FieldMesh(cell, *rt_ctx->full_grid, unit));
        }
    }
    auto &ham = *static_cast<hamilt::Hamilt<Z> *>(p_hamilt);
    auto &st = *pelec;
    auto &dm = *dmat.dm;
    auto &log = GlobalV::ofs_running;
    const int my_rank = GlobalV::MY_RANK;
    const bool root = my_rank == 0;
    bool hybrid = false;
#ifdef __EXX
    hybrid = this->exx_info_.info_global.cal_exx;
    if (hybrid)
    {
        require_hg(
            exx_nao.exc && !this->exx_info_.info_ri.real_number,
            "Use complex RI exchange (exx_real_number 0) with imag_time.");
    }
#endif
    if (root)
    {
        const size_t active_axes = rt_full_mesh ? rt_full_mesh->axes.size() : mesh.axes.size();
        log << std::setprecision(14) << "HG_SCF_START ionic_step " << (istep + 1) << " method " << in.imag_time_method
            << " E_V_A " << applied.x << " " << applied.y << " " << applied.z << " field_axes " << active_axes
            << " selfconsistent_exx " << hybrid << std::endl;
    }

    auto pack_orbitals = [&](int k, Z *out, int columns)
    {
        psi->fix_k(k);
        const Z *data = psi->get_pointer();
        for (int j = 0; j < pv.ncol_bands; ++j)
        {
            const int col = pv.local2global_col(j);
            if (col >= columns)
            {
                continue;
            }
            for (int i = 0; i < pv.nrow; ++i)
            {
                out[pv.local2global_row(i) + static_cast<size_t>(n) * col] = data[i + static_cast<size_t>(pv.nrow) * j];
            }
        }
    };
    std::unique_ptr<hg_link::Links> links;
    // Strip TD_pot_hybrid's intra-cell dipole during cold zero-field seeding and
    // throughout Wilson-link optimization/handoff (links supply the full finite-field
    // term). In FFT mode, TD_pot_hybrid provides the intra-cell dipole while StringFFT
    // supplies i * E * dP/dk.
    bool strip_dipole = field > 0. && (in.static_imag_time() || handoff);
    auto pull = [&](int k, Z *h, Z *s, Z *c)
    {
        ham.updateHk(k);
        hamilt::MatrixBlock<Z> hk;
        hamilt::MatrixBlock<Z> sk;
        ham.matrix(hk, sk);
        for (int j = 0; j < pv.ncol; ++j)
        {
            const int gcol = pv.local2global_col(j);
            for (int i = 0; i < pv.nrow; ++i)
            {
                const size_t dst = pv.local2global_row(i) + static_cast<size_t>(n) * gcol;
                const size_t src = i + static_cast<size_t>(pv.nrow) * j;
                if (h)
                {
                    h[dst] = hk.p[src];
                }
                s[dst] = sk.p[src];
            }
        }
        if (h && strip_dipole)
        {
            require_hg(TD_info::td_vel_op != nullptr && bool(TD_info::td_vel_op->fold_dipole),
                       "Missing static hybrid-gauge dipole operator.");
            std::vector<Z> pot(static_cast<size_t>(pv.nloc));
            TD_info::td_vel_op->fold_dipole(kv.kvec_d[k], pot.data(), pv.nrow);
            for (int j = 0; j < pv.ncol; ++j)
            {
                const int gcol = pv.local2global_col(j);
                for (int i = 0; i < pv.nrow; ++i)
                {
                    h[pv.local2global_row(i) + static_cast<size_t>(n) * gcol] -= pot[i + static_cast<size_t>(j) * pv.nrow];
                }
            }
            if (links)
            {
                const int spin_idx = k / spatial_points;
                const int sp_idx = k % spatial_points;
                const int link_k = rt_reduced_handoff
                    ? (spin_idx * rt_full_spatial + rt_rep_to_full[static_cast<size_t>(sp_idx)])
                    : k;
                links->add(link_k, h, s);
            }
        }
        if (c)
        {
            pack_orbitals(k, c, nb);
        }
    };
    auto push = [&](int k, const Z *c, const double *energies)
    {
        psi->fix_k(k);
        Z *data = psi->get_pointer();
        for (int j = 0; j < pv.ncol_bands; ++j)
        {
            const int gcol = pv.local2global_col(j);
            for (int i = 0; i < pv.nrow; ++i)
            {
                data[i + static_cast<size_t>(pv.nrow) * j] = c[pv.local2global_row(i) + static_cast<size_t>(n) * gcol];
            }
        }
        if (energies)
        {
            for (int b = 0; b < nb; ++b)
            {
                st.ekb(k, b) = energies[b];
            }
        }
    };
    bool transport_previous = in.static_imag_time() && istep > 0 && hg_previous_positions_.size() == static_cast<size_t>(cell.nat);
    if (transport_previous)
    {
        int atom = 0;
        for (int t = 0; t < cell.ntype; ++t)
        {
            for (int i = 0; i < cell.atoms[t].na; ++i, ++atom)
            {
                const Vec delta = cell.atoms[t].taud[i] - hg_previous_positions_[atom];
                for (int a = 0; a < 3; ++a)
                {
                    if (std::abs(delta[a]) > 0.5)
                    {
                        transport_previous = false;
                    }
                }
            }
        }
    }
    const bool orbital_restart = istep == 0 && in.init_wfc == "file";
    material_frame::WaveFiles loaded_wave_files{"", -1, true};
    if (orbital_restart)
    {
        // An RT handoff consumes exactly one flat, unindexed binary endpoint.
        const auto files = handoff ? material_frame::WaveFiles{PARAM.globalv.global_readin_dir, -1, true}
                                   : material_frame::initial_wave_files(PARAM.globalv.global_readin_dir, kv, in.nspin);
        loaded_wave_files = files;
        require_hg(!handoff || files.binary, "Use the unique unindexed binary endpoint for imag_time tddft handoff.");
        if (files.binary && rt_reduced_handoff)
        {
            const material_frame::Frame frame(files.directory, files.step);
            material_frame::load_from_full_endpoint(
                frame, kv, *rt_ctx->full_grid, *rt_ctx->unitary_map, pv, *psi, st, n, nb, in.nspin, false, my_rank);
        }
        else if (files.binary)
        {
            material_frame::load(
                material_frame::Frame(files.directory, files.step), kv, pv, *psi, st, n, nb, in.nspin, !handoff);
        }
        else
        {
            require_hg(
                ModuleIO::read_wfc_nao(
                    files.directory, pv, *psi, st.ekb, st.wg, kv.ik2iktot, kv.get_nkstot(), in.nspin, false, 0,
                    files.step, &kv.kvec_c),
                "Cannot read native NAO orbitals.");
        }
        if (!handoff)
        {
            // Retract restarted orbitals onto the current geometry S-metric before evaluating enthalpy,
            // while preserving loaded ekb/wg for occupation assignment.
            auto push_psi_only = [&](int k, const Z *c, const double *) { push(k, c, nullptr); };
            hg_fft::seed_orbitals(n, nb, nk, pull, push_psi_only, true);
        }
    }
    else
    {
        hg_fft::seed_orbitals(n, nb, nk, pull, push, transport_previous);
    }
    // Retraction and file restart preserve column identity. Their diagonal energies are not a sorted spectrum.
    if (!transport_previous && !orbital_restart && !handoff)
    {
        elecstate::calculate_weights(st.ekb, st.wg, st.klist, st.eferm, st.f_en, st.nelec_spin, nb, st.skip_weights);
    }
    // Use the native occupations, including its common-Fermi or fixed-spin
    // assignment. Never infer equal ranks just from the total electron count.
    std::vector<int> occupied(channels, 0);
    double electrons = 0.;
    for (int spin = 0; spin < channels; ++spin)
    {
        const int first = spin * spatial_points;
        for (int b = 0; b < nb; ++b)
        {
            if (st.wg(first, b) > 0.5 * kv.wk[first])
            {
                ++occupied[spin];
            }
        }
        for (int k = first; k < first + spatial_points; ++k)
        {
            require_hg(kv.wk[k] > 0., "HG-IT needs positive integration weights.");
            for (int b = 0; b < nb; ++b)
            {
                const double weight = st.wg(k, b);
                const double expected = b < occupied[spin] ? kv.wk[k] : 0.;
                require_hg(
                    std::abs(weight - expected) < 1e-8 * kv.wk[k],
                    "HG-IT requires contiguous fully occupied bands of constant rank across each spin mesh.");
                electrons += weight;
            }
        }
    }
    require_hg(
        std::abs(electrons - in.nelec) < 1e-8 * std::max(1., in.nelec), "HG occupied weights do not reproduce nelec.");
    if (channels == 2 && PARAM.globalv.two_fermi)
    {
        require_hg(
            std::abs(occupied[0] - occupied[1] - in.nupdown) < 1e-8, "HG occupied ranks do not reproduce nupdown.");
    }
    if (root && channels == 2)
    {
        log << "HG occupied bands (up, down) " << occupied[0] << " " << occupied[1] << std::endl;
    }
    Parallel_2D rt_coeff_layout;
    std::vector<std::vector<Z>> rt_restored_full_local;
    if (rt_reduced_handoff)
    {
        const material_frame::Frame frame(loaded_wave_files.directory, loaded_wave_files.step);
        std::vector<std::vector<Z>> disk_orbitals;
        std::vector<std::vector<double>> disk_energies;
        std::vector<std::vector<double>> disk_weights;
        material_frame::load_full_for_validation(
            frame, *rt_ctx->full_grid, n, nb, in.nspin, false, my_rank,
            disk_orbitals, disk_energies, disk_weights);
        rt_coeff_layout.set(n, nb, pv.get_block_size(), pv.blacs_ctxt);
        const std::vector<std::vector<Z>> rep_coeffs = ModuleRT::pack_unitary_psi(*psi, nk, pv, rt_coeff_layout);
        rt_ctx->sewing->cal_Ms_for_operations(
            kv, cell, pv, in.nspin, rt_ctx->unitary_map->permitted_operations);
        std::vector<std::vector<Z>> restored_local = rt_ctx->sewing->restore_unitary_wfc_full_order(
            kv, *rt_ctx->unitary_map, rep_coeffs, pv, rt_coeff_layout);
        const int nk_full = channels * rt_full_spatial;
        require_hg(static_cast<int>(restored_local.size()) == nk_full
                       && static_cast<int>(disk_orbitals.size()) == nk_full
                       && static_cast<int>(disk_energies.size()) == nk_full
                       && static_cast<int>(disk_weights.size()) == nk_full
                       && static_cast<int>(rt_ctx->full_grid->wk.size()) >= nk_full,
                   "RT symmetry handoff full-BZ orbital or weight count mismatch.");
        // Validate weights, energies, and coefficients on ALL full-BZ k-points (including non-representatives).
        double full_electrons = 0.0;
        for (int spin = 0; spin < channels; ++spin)
        {
            const int occ = occupied[spin];
            for (int member = 0; member < rt_full_spatial; ++member)
            {
                const int full_ik = spin * rt_full_spatial + member;
                const double full_wk = rt_ctx->full_grid->wk[static_cast<size_t>(full_ik)];
                require_hg(std::isfinite(full_wk) && full_wk > 0.0,
                           "RT symmetry handoff requires positive finite full-BZ k weights.");
                const auto &ek = disk_energies[static_cast<size_t>(full_ik)];
                const auto &wg = disk_weights[static_cast<size_t>(full_ik)];
                require_hg(static_cast<int>(ek.size()) == nb && static_cast<int>(wg.size()) == nb,
                           "RT symmetry handoff full-BZ band metadata size mismatch.");
                for (int b = 0; b < nb; ++b)
                {
                    const double e_val = ek[static_cast<size_t>(b)];
                    const double w_val = wg[static_cast<size_t>(b)];
                    const double expected = b < occ ? full_wk : 0.0;
                    require_hg(std::isfinite(e_val) && std::isfinite(w_val)
                                   && std::abs(w_val - expected) < 1.0e-8 * full_wk,
                               "Incoming full-BZ imag_time seed has invalid or non-contiguous band weights.");
                    full_electrons += w_val;
                }
            }
        }
        require_hg(std::abs(full_electrons - in.nelec) < 1.0e-8 * std::max(1.0, in.nelec),
                   "Incoming full-BZ imag_time seed weights do not reproduce nelec.");
        const int nrow_loc = rt_coeff_layout.get_row_size();
        const int ncol_loc = rt_coeff_layout.get_col_size();
        double max_subspace_diff = 0.0;
        int subspace_valid = 1;
        for (int spin = 0; spin < channels; ++spin)
        {
            const int occ = occupied[spin];
            if (occ <= 0)
            {
                continue;
            }
            const size_t no = static_cast<size_t>(n) * static_cast<size_t>(occ);
            std::vector<Z> restored_occ(no);
            for (int member = 0; member < rt_full_spatial; ++member)
            {
                const int full_ik = spin * rt_full_spatial + member;
                std::fill(restored_occ.begin(), restored_occ.end(), Z(0.0, 0.0));
                const Z *loc = restored_local[static_cast<size_t>(full_ik)].data();
                for (int j = 0; j < ncol_loc; ++j)
                {
                    const int gcol = rt_coeff_layout.local2global_col(j);
                    if (gcol >= occ)
                    {
                        continue;
                    }
                    for (int i = 0; i < nrow_loc; ++i)
                    {
                        const int grow = rt_coeff_layout.local2global_row(i);
                        restored_occ[grow + static_cast<size_t>(n) * static_cast<size_t>(gcol)]
                            = loc[i + static_cast<size_t>(nrow_loc) * static_cast<size_t>(j)];
                    }
                }
                Parallel_Reduce::reduce_all(restored_occ.data(), n * occ);
                double diff = 1.0;
                const bool ok = occupied_subspace_distance(
                    n, occ, disk_orbitals[static_cast<size_t>(full_ik)].data(), restored_occ.data(), diff);
                if (!ok)
                {
                    subspace_valid = 0;
                }
                else if (diff > max_subspace_diff)
                {
                    max_subspace_diff = diff;
                }
            }
        }
        Parallel_Reduce::reduce_min(subspace_valid);
        Parallel_Reduce::reduce_max(max_subspace_diff);
        if (root)
        {
            log << std::scientific << std::setprecision(10)
                << "HG_HANDOFF_SYMMETRY active rep_k " << spatial_points
                << " full_k " << rt_full_spatial
                << " ops " << rt_ctx->unitary_map->permitted_operations.size()
                << " valid " << subspace_valid
                << " max_seed_subspace_diff " << max_subspace_diff
                << std::defaultfloat << std::endl;
        }
        require_hg(subspace_valid != 0 && std::isfinite(max_subspace_diff) && max_subspace_diff <= 1.0e-4,
                   "Incoming full-BZ imag_time seed is corrupted, rank-deficient, or not covariant under the RT spatial unitary subgroup.");
        if (field > 0.0)
        {
            rt_restored_full_local.swap(restored_local);
        }
    }
    bool exx_active = false;
    bool in_exx_preloop = false;
    int exx_eval_count = 0;
#ifdef __EXX
    if (hybrid)
    {
        if (!handoff)
        {
            exx_nao.exc->clear_static_unitary_sector();
        }
        XC_Functional::set_xc_type(cell.atoms[0].ncpp.xc_func);
        require_hg(XC_Functional::get_func_type() == 4, "HG exchange requires a hybrid GGA.");
        const char *preloop_env = std::getenv("ABACUS_HG_EXX_PRELOOP");
        int preloop_disabled = (preloop_env != nullptr
            && (std::strcmp(preloop_env, "0") == 0 || std::strcmp(preloop_env, "off") == 0)) ? 1 : 0;
        Parallel_Reduce::reduce_max(preloop_disabled);
        in_exx_preloop = !handoff && !orbital_restart && !transport_previous
            && in.scf_nmax >= 4 && (field == 0.0 || use_wilson) && !preloop_disabled;
        if (in_exx_preloop)
        {
            XC_Functional::set_xc_first_loop(cell);
            if (XC_Functional::get_func_type() == 4)
            {
                // Unlisted hybrid GGAs have no GGA preloop mapping; start directly in EXX.
                in_exx_preloop = false;
                exx_nao.exc->two_level_step = 1;
                exx_active = true;
            }
            else
            {
                exx_nao.exc->two_level_step = 0;
                exx_active = false;
            }
        }
        else
        {
            exx_nao.exc->two_level_step = 1;
            exx_active = true;
        }
    }
#endif
    require_hg(
        hybrid
            || module_rt::zone_policy::semilocal_operator(
                XC_Functional::get_func_type(), hybrid, XC_Functional::get_ked_flag(),
                XC_Functional::get_need_laplacian(), in.mixing_tau),
        "Unsupported exchange-correlation force terms.");
    gint_precision_controller_.set_mode(in.gint_precision);
    gint_precision_controller_.reset_for_new_scf();
    gint_info_->set_exec_precision(gint_precision_controller_.current_precision());
    hg_sym::StaticHgSymmetry sym;
    auto update_state = [&](bool allow_mix, bool near_stationary)
    {
        chr.save_rho_before_sum_band();
        elecstate::calEBand(st.ekb, st.wg, st.f_en);
        module_dm::dm_from_psi(&pv, st.wg, *psi, dm);
        if (rt_reduced_handoff)
        {
            rt_ctx->restore_trial_dmr();
        }
        else
        {
            dm.cal_dmr(-1); // static material frame, A=0
        }
        if (in.dft_plus_u && in.nspin == 4)
        {
            DFTU_LCAO::refresh_spinor(dftu, dm, cell.nat, {});
        }
        LCAO_domain::dm2rho(dm.get_dmr_vec(), in.nspin, &chr, in.nelec, cell.omega, false);
        if (!handoff && sym.active)
        {
            hg_sym::symmetrize_charge_subgroup(sym, in.nspin, chr);
        }
#ifdef __EXX
        if (exx_active)
        {
            exx_nao.exc->cal_exx_fixed_density(dm, cell, kv, pv, in.nspin);
            ++exx_eval_count;
            st.set_exx(exx_nao.exc->get_Eexx(), true, this->exx_info_.info_global.hybrid_alpha);
            require_hg(std::isfinite(st.f_en.exx), "Nonfinite exact exchange energy.");
        }
        else if (hybrid)
        {
            st.f_en.exx = 0.0;
        }
#endif
        if (in.dft_plus_u)
        {
            dftu.set_occmat_stale();
        }
        const MixingConfig &mix = p_chgmix->get_mixing_config();
        const ModulePW::PW_Basis &basis = mix.scf_thr_type == 2 ? *chr.rhopw : *pw_rho;
        drho = module_charge::cal_drho(&chr, in.nelec, basis, mix, cell.omega, cell.tpiba);
        require_hg(std::isfinite(drho), "Nonfinite charge residual.");
        // One imaginary-time sweep moves the occupied subspace only partway.
        // Use the measured HG linear potential-input mixing between sweeps.
        if (allow_mix && !(near_stationary && drho <= in.scf_thr))
        {
            for (int component = 0; component < in.nspin; ++component)
            {
                for (int i = 0; i < chr.nrxx; ++i)
                {
                    chr.rho[component][i] = 0.5 * (chr.rho[component][i] + chr.rho_save[component][i]);
                }
            }
        }
        st.pot->update_from_charge(&chr, &cell);
        ham.refresh();
    };
    // From an atomic/charge seed the first input also defines the frozen
    // preconditioner. A restored orbital state already supplies its own density.
    const bool use_variational_bb = !handoff && (field == 0.0 || use_wilson);
    niter = 0;
    update_state(!use_variational_bb && !orbital_restart && !transport_previous, false);
    if (!handoff && in.static_imag_time())
    {
        const int total_strings = [&]()
        {
            int count = 0;
            for (const auto &axis : mesh.families)
            {
                count += static_cast<int>(axis.lines.size());
            }
            return count;
        }();
        if (ModuleSymmetry::Symmetry::symm_flag != 1)
        {
            sym = hg_sym::make_fallback_symmetry(
                spatial_points, in.nspin, cell.get_npol(), n, total_strings, "symmetry disabled");
        }
        else if (cell.symm.nrotk <= 0)
        {
            sym = hg_sym::make_fallback_symmetry(
                spatial_points, in.nspin, cell.get_npol(), n, total_strings, "no space-group operations analyzed");
        }
        else if (!use_variational_bb)
        {
            sym = hg_sym::make_fallback_symmetry(
                spatial_points, in.nspin, cell.get_npol(), n, total_strings, "fft method uses full-BZ strings");
        }
        else
        {
            hg_sym::BuildOptions sym_opt;
            sym_opt.nspin = in.nspin;
            sym_opt.symmetry_enabled = true;
            sym_opt.require_forward_unitary_strings = (field > 0.0 && use_wilson);
            sym_opt.fft = {{chr.rhopw->nx, chr.rhopw->ny, chr.rhopw->nz}};
            sym_opt.electric_field = applied;
            sym_opt.tolerance = 1.0e-6;
            const auto fetch_sym_k = [&](int spin, int k_sp, Z *h_out, Z *s_out, Z *c_occ_out)
            {
                const size_t nn = static_cast<size_t>(n) * static_cast<size_t>(n);
                const int kg = spin * spatial_points + k_sp;
                std::fill_n(h_out, nn, Z(0.0, 0.0));
                std::fill_n(s_out, nn, Z(0.0, 0.0));
                pull(kg, h_out, s_out, nullptr);
                Parallel_Reduce::reduce_all(h_out, n * n);
                Parallel_Reduce::reduce_all(s_out, n * n);
                const int occ = occupied[spin];
                if (occ > 0 && c_occ_out != nullptr)
                {
                    const size_t no = static_cast<size_t>(n) * static_cast<size_t>(occ);
                    std::fill_n(c_occ_out, no, Z(0.0, 0.0));
                    pack_orbitals(kg, c_occ_out, occ);
                    Parallel_Reduce::reduce_all(c_occ_out, n * occ);
                }
            };
            sym = hg_sym::build_static_hg_symmetry(
                cell, kv, mesh, occupied, n, sym_opt, fetch_sym_k, hg_sym::ExtraOpValidator{});
        }
        if (root)
        {
            if (sym.active)
            {
                log << "HG_SYMMETRY active rep_k " << sym.rep_k.size()
                    << " full_k " << spatial_points
                    << " ops " << sym.plan.maps.size()
                    << " unitary_ops " << sym.validated_unitary_ops.size()
                    << " rep_strings " << sym.rep_strings.size()
                    << " rejected_ops " << sym.plan.rejected.size() << std::endl;
            }
            else
            {
                log << "HG_SYMMETRY fallback full_bz reason " << sym.fallback_reason << std::endl;
            }
        }
    }
    auto restore_full_psi_from_reps = [&](bool with_energies)
    {
        if (!sym.active)
        {
            return;
        }
        const size_t nnb = static_cast<size_t>(n) * static_cast<size_t>(nb);
        for (int spin = 0; spin < channels; ++spin)
        {
            const int offset = spin * spatial_points;
            const auto read_rep = [&](int rep_idx, Z *c_out, double *ekb_out)
            {
                const int rk = offset + sym.rep_k[static_cast<size_t>(rep_idx)];
                std::fill_n(c_out, nnb, Z(0.0, 0.0));
                pack_orbitals(rk, c_out, nb);
                Parallel_Reduce::reduce_all(c_out, n * nb);
                if (ekb_out != nullptr)
                {
                    std::copy_n(&st.ekb(rk, 0), nb, ekb_out);
                }
            };
            const auto write_full = [&](int k_full, const Z *c_in, const double *ekb_in)
            {
                push(offset + k_full, c_in, ekb_in);
            };
            hg_sym::restore_full_orbitals(sym, n, nb, read_rep, write_full, with_energies);
        }
    };
    if (!handoff && sym.active)
    {
#ifdef __EXX
        if (hybrid)
        {
            exx_nao.exc->set_static_unitary_sector(cell, kv, sym.validated_unitary_ops);
        }
#endif
        restore_full_psi_from_reps(false);
        update_state(false, false);
    }
    hg_fft::Options options;
    options.step = in.imag_time_step;
    // At zero field the k blocks separate for fixed H and a stationary
    // block can wait for the next density. FFT-coupled blocks advance together.
    options.tolerance = field == 0.0 ? in.imag_time_thr : 0.0;
    const auto &primary = mesh.families.front();
    options.fft_centers = primary.ao_centers;
    std::vector<hg_fft::Direction> transverse(mesh.families.begin() + 1, mesh.families.end());
    hg_link::ReducedFold link_fold;
    const bool use_reduced_static = !handoff && sym.active;
    if (field > 0. && use_wilson && (in.static_imag_time() || handoff))
    {
        if (rt_reduced_handoff)
        {
            links.reset(new hg_link::Links(occupied, cell, gd, orb_, *rt_ctx->full_grid, pv, *rt_full_mesh, field));
        }
        else if (use_reduced_static)
        {
            links.reset(new hg_link::Links(
                occupied, cell, gd, orb_, kv, pv, mesh, field, sym.rep_strings, sym.string_multiplicity));
            link_fold.num_rep = static_cast<int>(sym.rep_k.size());
            link_fold.k_to_rep_idx = sym.k_to_rep_idx;
            link_fold.k_multiplicity = sym.k_multiplicity;
            link_fold.rep_k = sym.rep_k;
            link_fold.adjoint_accumulate = [&](int k_dst, int n_dim, int ncols, double scale,
                                               const Z *g_dst, Z *g_rep_accum)
            {
                hg_sym::apply_adjoint_accumulate(
                    sym.k_sewing[static_cast<size_t>(k_dst)], n_dim, ncols, scale, g_dst, g_rep_accum);
            };
            link_fold.project_little_group = [&](int rep_idx, int n_dim, int ncols,
                                                 const Z *c_rep, Z *g_rep)
            {
                hg_sym::project_little_group_gradient(sym, rep_idx, n_dim, ncols, c_rep, g_rep);
            };
        }
        else
        {
            links.reset(new hg_link::Links(occupied, cell, gd, orb_, kv, pv, mesh, field));
        }
        transverse.clear();
        if (root)
        {
            log << "HG_LINK_GRADIENT active nspin " << in.nspin
                << (use_reduced_static ? " symmetry_reduced 1" : " symmetry_reduced 0") << std::endl;
        }
    }
    else if (field > 0.)
    {
        strip_dipole = false;
        if (root)
        {
            log << "HG_FFT_GRADIENT active nspin " << in.nspin << " axes " << mesh.axes.size() << std::endl;
        }
    }
    std::vector<std::vector<int>> rep_lines;
    if (use_reduced_static)
    {
        rep_lines.reserve(sym.rep_k.size());
        for (size_t r = 0; r < sym.rep_k.size(); ++r)
        {
            rep_lines.push_back(std::vector<int>(1, static_cast<int>(r)));
        }
    }
    using Sweeps = std::vector<std::unique_ptr<hg_fft::Sweep>>;
    auto make_sweeps = [&]()
    {
        Sweeps sweeps(channels);
        const auto &sweep_lines = use_reduced_static ? rep_lines : primary.lines;
        for (int spin = 0; spin < channels; ++spin)
        {
            if (occupied[spin])
            {
                sweeps[spin].reset(new hg_fft::Sweep(
                    options, n, occupied[spin], nb, sweep_lines, primary.projected_length, links ? 0. : field,
                    transverse, log));
            }
        }
        return sweeps;
    };
    // Both channels see the same input density until both sweeps have finished.
    auto run_sweeps = [&](Sweeps &sweeps, bool update)
    {
        double residual = 0.;
        for (int spin = 0; spin < channels; ++spin)
        {
            if (!sweeps[spin])
            {
                // The host switches real-space spin buffers in up/down order.
                // Even an empty up block must initialize its buffer before the down block.
                ham.updateHk(spin * spatial_points);
                continue;
            }
            const int offset = spin * spatial_points;
            const auto fetch = [&](int k, Z *h, Z *s, Z *c)
            {
                const int sp_k = use_reduced_static ? sym.rep_k[static_cast<size_t>(k)] : k;
                pull(offset + sp_k, h, s, c);
            };
            const auto store = [&](int k, const Z *c, const double *e)
            {
                const int sp_k = use_reduced_static ? sym.rep_k[static_cast<size_t>(k)] : k;
                push(offset + sp_k, c, e);
            };
            residual = std::max(residual, sweeps[spin]->step(fetch, store, update).residual);
        }
        return residual;
    };
    auto pack_rt_full_occ = [&](int full_ik, Z *out, int columns)
    {
        const int nrow_loc = rt_coeff_layout.get_row_size();
        const int ncol_loc = rt_coeff_layout.get_col_size();
        const Z *data = rt_restored_full_local[static_cast<size_t>(full_ik)].data();
        for (int j = 0; j < ncol_loc; ++j)
        {
            const int col = rt_coeff_layout.local2global_col(j);
            if (col >= columns)
            {
                continue;
            }
            for (int i = 0; i < nrow_loc; ++i)
            {
                out[rt_coeff_layout.local2global_row(i) + static_cast<size_t>(n) * static_cast<size_t>(col)]
                    = data[i + static_cast<size_t>(nrow_loc) * static_cast<size_t>(j)];
            }
        }
    };
    auto eval_links = [&]() -> bool
    {
        if (!links)
        {
            return true;
        }
        if (rt_reduced_handoff)
        {
            links->load(pack_rt_full_occ);
            return links->try_differentiate();
        }
        links->load(pack_orbitals);
        if (use_reduced_static)
        {
            double energy = 0.0;
            std::vector<std::vector<double>> phases;
            return links->try_differentiate_energy_reduced(link_fold, nullptr, 0.0, energy, phases);
        }
        return links->try_differentiate();
    };
    auto step = [&](Sweeps &sweeps, bool update)
    {
        hg_link::ensure(eval_links());
        return run_sweeps(sweeps, update);
    };
    Sweeps sweep = make_sweeps();
    // Residual-feedback adaptive step with snapshot rollback protection (unified for nspin 1/2/4).
    double current_step = in.imag_time_step;
    const double step_min = std::min(in.imag_time_step, 1.0e-3);
    const double step_max = std::min(1.5, 2.0 * in.imag_time_step);
    const double feedback_floor = std::min(0.10, in.imag_time_step / 4.0);
    auto apply_step = [&](double next_step)
    {
        current_step = std::max(step_min, std::min(step_max, next_step));
        options.step = current_step;
        for (auto &s : sweep)
        {
            if (s)
            {
                s->set_step(current_step);
            }
        }
    };
    apply_step(current_step);
    const size_t local_wfc_block = static_cast<size_t>(pv.ncol_bands) * static_cast<size_t>(pv.nrow);
    struct Snapshot
    {
        std::vector<Z> wfc;
        std::vector<double> ekb;
        std::vector<std::vector<double>> rho;
    };
    auto capture_snapshot = [&]()
    {
        Snapshot snap;
        snap.wfc.resize(static_cast<size_t>(nk) * local_wfc_block);
        snap.ekb.resize(static_cast<size_t>(nk) * static_cast<size_t>(nb));
        for (int k = 0; k < nk; ++k)
        {
            psi->fix_k(k);
            std::copy_n(psi->get_pointer(), local_wfc_block, snap.wfc.data() + static_cast<size_t>(k) * local_wfc_block);
            std::copy_n(&st.ekb(k, 0), nb, snap.ekb.data() + static_cast<size_t>(k) * static_cast<size_t>(nb));
        }
        snap.rho.resize(in.nspin);
        for (int component = 0; component < in.nspin; ++component)
        {
            snap.rho[component].assign(chr.rho[component], chr.rho[component] + chr.nrxx);
        }
        return snap;
    };
    auto restore_psi_and_rho = [&](const Snapshot &snap)
    {
        for (int k = 0; k < nk; ++k)
        {
            psi->fix_k(k);
            std::copy_n(snap.wfc.data() + static_cast<size_t>(k) * local_wfc_block, local_wfc_block, psi->get_pointer());
            std::copy_n(snap.ekb.data() + static_cast<size_t>(k) * static_cast<size_t>(nb), nb, &st.ekb(k, 0));
        }
        for (int component = 0; component < in.nspin; ++component)
        {
            std::copy(snap.rho[component].begin(), snap.rho[component].end(), chr.rho[component]);
        }
    };
    auto restore_snapshot = [&](const Snapshot &snap)
    {
        restore_psi_and_rho(snap);
        module_dm::dm_from_psi(&pv, st.wg, *psi, dm);
        dm.cal_dmr(-1);
        if (in.dft_plus_u && in.nspin == 4)
        {
            DFTU_LCAO::refresh_spinor(dftu, dm, cell.nat, {});
        }
#ifdef __EXX
        if (exx_active)
        {
            exx_nao.exc->cal_exx_fixed_density(dm, cell, kv, pv, in.nspin);
            ++exx_eval_count;
            st.set_exx(exx_nao.exc->get_Eexx(), true, this->exx_info_.info_global.hybrid_alpha);
        }
        else if (hybrid)
        {
            st.f_en.exx = 0.0;
        }
#endif
        if (in.dft_plus_u)
        {
            dftu.set_occmat_stale();
        }
        st.pot->update_from_charge(&chr, &cell);
        ham.refresh();
    };
    Snapshot saved;
    bool has_snapshot = false;
    bool retrying = false;
    double prev_residual = -1.0;
    double prev_drho = -1.0;
    int good_streak = 0;
    int backtracks = 0;
    conv_esolver = false;
    if (handoff)
    {
        // The incoming occupied manifold is immutable. Rebuild density, potential, U, EXX and
        // the stationarity residual, but never advance or re-fill the saved orbitals.
        require_hg(orbital_restart && (field == 0.0 || !use_wilson || links) && (!in.dft_plus_u || dftu.u_converged()),
                   "imag_time tddft handoff requires a stationary seed and fixed interactions");
        const double r0 = step(sweep, false);
        if (root)
        {
            log << "HG_HANDOFF_CHECK residual_Ry " << std::setprecision(15) << r0 << " limit_Ry " << in.imag_time_thr
                << std::endl;
        }
        require_hg(std::isfinite(r0) && r0 <= in.imag_time_thr,
                   "The input state is not stationary for this field, geometry or Hamiltonian");
        conv_esolver = true;
        if (root)
        {
            log << std::setprecision(15) << "HG_HANDOFF_ACCEPT orbital_updates 0 residual_Ry " << r0
                << " occupied_up " << occupied[0] << " occupied_down " << (channels == 2 ? occupied[1] : 0)
                << " field_V_A " << applied.x << " " << applied.y << " " << applied.z << std::endl;
        }
    }
    if (!handoff && use_variational_bb)
    {
        const int active_k_count = use_reduced_static ? static_cast<int>(sym.rep_k.size()) : spatial_points;
        std::vector<std::vector<double>> spin_weights(channels, std::vector<double>(active_k_count, 0.0));
        for (int spin = 0; spin < channels; ++spin)
        {
            const int offset = spin * spatial_points;
            if (use_reduced_static)
            {
                for (int k = 0; k < spatial_points; ++k)
                {
                    const int r = sym.k_to_rep_idx[static_cast<size_t>(k)];
                    const int rk = sym.rep_k[static_cast<size_t>(r)];
                    const double wk_k = kv.wk[offset + k];
                    const double wk_r = kv.wk[offset + rk];
                    require_hg(std::abs(wk_k - wk_r) <= 1.0e-12 * std::max(1.0, std::max(wk_k, wk_r)),
                               "Symmetry-reduced static imag_time requires equal k weights within each star.");
                    spin_weights[spin][r] += wk_k;
                }
            }
            else
            {
                for (int k = 0; k < active_k_count; ++k)
                {
                    spin_weights[spin][k] = kv.wk[offset + k];
                }
            }
        }
        struct VariationalState
        {
            double residual = 0.0;
            double slope = 0.0;
            double band_h0 = 0.0;
            double step_norm = 0.0;
            double link_energy = 0.0;
            double enthalpy = 0.0;
            std::vector<std::vector<double>> link_phases;
        };
        int eval_count = 0;
        int total_backtracks = 0;
        int tail_iterations = 0;
        auto eval_variational = [&](VariationalState &out, const VariationalState *ref, bool links_ready = false) -> bool
        {
            if (!links_ready)
            {
                out = VariationalState{};
                if (links)
                {
                    links->load(pack_orbitals);
                    const bool ok = use_reduced_static
                        ? links->try_differentiate_energy_reduced(
                              link_fold, ref ? &ref->link_phases : nullptr, ref ? ref->link_energy : 0.0,
                              out.link_energy, out.link_phases)
                        : links->try_differentiate_energy(
                              ref ? &ref->link_phases : nullptr, ref ? ref->link_energy : 0.0,
                              out.link_energy, out.link_phases);
                    if (!ok)
                    {
                        return false;
                    }
                }
            }
            ++eval_count;
            std::vector<double> ekb_spin;
            for (int spin = 0; spin < channels; ++spin)
            {
                const int offset = spin * spatial_points;
                if (!sweep[spin])
                {
                    ham.updateHk(offset);
                    continue;
                }
                const auto fetch = [&](int k, Z *h, Z *s, Z *c)
                {
                    const int sp_k = use_reduced_static ? sym.rep_k[static_cast<size_t>(k)] : k;
                    pull(offset + sp_k, h, s, c);
                };
                const hg_fft::GradientInfo g = sweep[spin]->evaluate_gradient(fetch, spin_weights[spin], ekb_spin);
                out.residual = std::max(out.residual, g.residual);
                out.step_norm = std::max(out.step_norm, g.step_norm);
                out.slope += g.slope;
                out.band_h0 += g.band_energy;
                if (use_reduced_static)
                {
                    for (int k = 0; k < spatial_points; ++k)
                    {
                        const int r = sym.k_to_rep_idx[static_cast<size_t>(k)];
                        for (int b = 0; b < nb; ++b)
                        {
                            st.ekb(offset + k, b) = ekb_spin[static_cast<size_t>(r) * nb + b];
                        }
                    }
                }
                else
                {
                    for (int k = 0; k < spatial_points; ++k)
                    {
                        for (int b = 0; b < nb; ++b)
                        {
                            st.ekb(offset + k, b) = ekb_spin[static_cast<size_t>(k) * nb + b];
                        }
                    }
                }
            }
            st.f_en.eband = out.band_h0;
            st.f_en.descf = 0.0;
            st.f_en.demet = 0.0;
            if (in.dft_plus_u)
            {
                st.set_dftu_energy(dftu.get_energy());
            }
            st.f_en.deband = st.cal_delta_eband(cell);
            st.cal_energies(2, in.imp_sol, in.sc_mag_switch, in.dft_plus_u, in.assume_isolated);
            out.enthalpy = st.f_en.etot + out.link_energy;
            return std::isfinite(out.enthalpy) && std::isfinite(out.residual) && std::isfinite(out.slope);
        };
        VariationalState accepted;
        require_hg(eval_variational(accepted, nullptr), "Initial HG variational state evaluation failed.");
        for (auto &s : sweep)
        {
            if (s)
            {
                s->commit_initial();
            }
        }
        Snapshot accepted_snap = capture_snapshot();
        constexpr int lbfgs_max_hist = 8;
        std::vector<double> hist_rho;
        double lbfgs_gamma = 1.0;
        double max_ortho = 0.0;
        auto reset_lbfgs = [&]()
        {
            hist_rho.clear();
            lbfgs_gamma = 1.0;
            for (auto &s : sweep)
            {
                if (s)
                {
                    s->lbfgs_clear();
                }
            }
        };
        auto build_search_direction = [&](double &dir_slope, double &dir_step_norm) -> bool
        {
            dir_slope = 0.0;
            dir_step_norm = 0.0;
            if (hist_rho.empty())
            {
                for (int spin = 0; spin < channels; ++spin)
                {
                    if (sweep[spin])
                    {
                        sweep[spin]->lbfgs_use_steepest(spin_weights[spin], dir_slope, dir_step_norm);
                    }
                }
                return false;
            }
            const int m = static_cast<int>(hist_rho.size());
            std::vector<double> alpha_hist(m, 0.0);
            for (auto &s : sweep)
            {
                if (s)
                {
                    s->lbfgs_init_q();
                }
            }
            for (int j = m - 1; j >= 0; --j)
            {
                double sq = 0.0;
                for (int spin = 0; spin < channels; ++spin)
                {
                    if (sweep[spin])
                    {
                        sq += sweep[spin]->lbfgs_dot_s_q(j, spin_weights[spin]);
                    }
                }
                alpha_hist[j] = hist_rho[j] * sq;
                for (auto &s : sweep)
                {
                    if (s)
                    {
                        s->lbfgs_axpy_q_y(j, -alpha_hist[j]);
                    }
                }
            }
            for (auto &s : sweep)
            {
                if (s)
                {
                    s->lbfgs_apply_precond(lbfgs_gamma);
                }
            }
            for (int j = 0; j < m; ++j)
            {
                double yq = 0.0;
                for (int spin = 0; spin < channels; ++spin)
                {
                    if (sweep[spin])
                    {
                        yq += sweep[spin]->lbfgs_dot_y_q(j, spin_weights[spin]);
                    }
                }
                const double beta = hist_rho[j] * yq;
                const double coeff = alpha_hist[j] - beta;
                for (auto &s : sweep)
                {
                    if (s)
                    {
                        s->lbfgs_axpy_q_s(j, coeff);
                    }
                }
            }
            double r_norm2 = 0.0;
            double p_norm2 = 0.0;
            for (int spin = 0; spin < channels; ++spin)
            {
                if (sweep[spin])
                {
                    sweep[spin]->lbfgs_finalize_p(spin_weights[spin], dir_slope, dir_step_norm, r_norm2, p_norm2);
                }
            }
            const double cos_floor = -1.0e-12 * std::sqrt(std::max(0.0, r_norm2 * p_norm2));
            if (!std::isfinite(dir_slope) || !std::isfinite(dir_step_norm) || dir_slope >= cos_floor)
            {
                reset_lbfgs();
                dir_slope = 0.0;
                dir_step_norm = 0.0;
                for (int spin = 0; spin < channels; ++spin)
                {
                    if (sweep[spin])
                    {
                        sweep[spin]->lbfgs_use_steepest(spin_weights[spin], dir_slope, dir_step_norm);
                    }
                }
                return false;
            }
            return true;
        };

        for (niter = 1; niter <= in.scf_nmax; ++niter)
        {
            if (in.dft_plus_u && !dftu.u_converged())
            {
                dftu.uramping_update();
                ham.refresh();
                require_hg(eval_variational(accepted, nullptr), "HG variational re-evaluation after U-ramping failed.");
                for (auto &s : sweep)
                {
                    if (s)
                    {
                        s->commit_initial();
                    }
                }
                accepted_snap = capture_snapshot();
                reset_lbfgs();
                tail_iterations = 0;
            }
            const bool orbital_converged = accepted.residual <= in.imag_time_thr;
            double dir_slope = 0.0;
            double dir_step_norm = 0.0;
            bool using_lbfgs = build_search_direction(dir_slope, dir_step_norm);
            const double energy_roundoff = 2.0e-15 * (1.0 + std::abs(accepted.enthalpy));
            const double tail_energy_budget = 64.0 * energy_roundoff;
            const double rescue_residual = std::min(2.0e-6, 10.0 * in.imag_time_thr);
            const bool continuing_tail = tail_iterations > 0 && accepted.residual <= rescue_residual;

            bool step_accepted = false;
            int energy_rejections = 0;
            int residual_rejections = 0;
            int domain_rejections = 0;
            int iter_backtracks = 0;
            double accepted_alpha = 1.0;
            double last_alpha = 1.0;
            double last_dF = 0.0;
            bool residual_tail = false;
            VariationalState trial;

            for (int attempt_dir = 0; attempt_dir < 2 && !step_accepted; ++attempt_dir)
            {
                if (attempt_dir == 1)
                {
                    if (!using_lbfgs)
                    {
                        break;
                    }
                    reset_lbfgs();
                    using_lbfgs = false;
                    dir_slope = 0.0;
                    dir_step_norm = 0.0;
                    for (int spin = 0; spin < channels; ++spin)
                    {
                        if (sweep[spin])
                        {
                            sweep[spin]->lbfgs_use_steepest(spin_weights[spin], dir_slope, dir_step_norm);
                        }
                    }
                    restore_psi_and_rho(accepted_snap);
                    energy_rejections = 0;
                    residual_rejections = 0;
                    domain_rejections = 0;
                }
                double trial_step = using_lbfgs ? 1.0 : std::max(1.0e-6, std::min(10.0, in.imag_time_step));
                constexpr double max_orbital_step = 0.35;
                if (dir_step_norm > 0.0 && trial_step * dir_step_norm > max_orbital_step)
                {
                    trial_step = std::max(1.0e-10, max_orbital_step / dir_step_norm);
                }
                const bool small_prediction = -trial_step * dir_slope <= tail_energy_budget;
                residual_tail = (dir_slope >= 0.0)
                    || (small_prediction && (orbital_converged
                        || (in.imag_time_thr < 2.0e-7 && accepted.residual <= 2.0e-7) || continuing_tail));

                for (double alpha = trial_step; alpha >= 1.0e-10; )
                {
                    last_alpha = alpha;
                    double reduced_step = 0.5 * alpha;
                    bool proposed_ok = true;
                    for (int spin = 0; spin < channels; ++spin)
                    {
                        if (!sweep[spin])
                        {
                            continue;
                        }
                        const int offset = spin * spatial_points;
                        const auto store = [&](int k, const Z *c, const double *e)
                        {
                            const int sp_k = use_reduced_static ? sym.rep_k[static_cast<size_t>(k)] : k;
                            push(offset + sp_k, c, e);
                        };
                        if (!sweep[spin]->try_propose(alpha, store, max_ortho))
                        {
                            proposed_ok = false;
                            break;
                        }
                    }
                    if (!proposed_ok)
                    {
                        ++domain_rejections;
                        ++iter_backtracks;
                        restore_psi_and_rho(accepted_snap);
                        alpha = reduced_step;
                        continue;
                    }
                    if (use_reduced_static)
                    {
                        restore_full_psi_from_reps(false);
                    }
                    // Validate Wilson links on trial psi BEFORE running expensive dm2rho/EXX.
                    bool prechecked_links = false;
                    if (links)
                    {
                        trial = VariationalState{};
                        links->load(pack_orbitals);
                        const bool links_ok = use_reduced_static
                            ? links->try_differentiate_energy_reduced(
                                  link_fold, &accepted.link_phases, accepted.link_energy,
                                  trial.link_energy, trial.link_phases)
                            : links->try_differentiate_energy(
                                  &accepted.link_phases, accepted.link_energy,
                                  trial.link_energy, trial.link_phases);
                        if (!links_ok)
                        {
                            ++domain_rejections;
                            ++iter_backtracks;
                            restore_psi_and_rho(accepted_snap);
                            alpha = reduced_step;
                            continue;
                        }
                        prechecked_links = true;
                    }
                    update_state(false, true);
                    if (!eval_variational(trial, &accepted, prechecked_links))
                    {
                        ++domain_rejections;
                        ++iter_backtracks;
                        restore_psi_and_rho(accepted_snap);
                        alpha = reduced_step;
                        continue;
                    }
                    last_dF = trial.enthalpy - accepted.enthalpy;
                    const double armijo_rhs = accepted.enthalpy + 1.0e-4 * alpha * dir_slope;
                    const bool within_roundoff = -alpha * dir_slope <= 2.0 * energy_roundoff;
                    const bool residual_reduced = trial.residual < accepted.residual;
                    const bool stable_at_floor = orbital_converged
                        && trial.residual <= std::min(in.imag_time_thr, std::max(1.05 * accepted.residual, 1.0e-12));
                    const bool tail_descent = stable_at_floor
                        || trial.residual <= (1.0 - 1.0e-4 * std::min(1.0, alpha)) * accepted.residual;
                    const bool tail_accepted = tail_descent && last_dF <= tail_energy_budget;
                    const bool armijo_accepted = trial.enthalpy <= armijo_rhs + energy_roundoff
                        && (orbital_converged ? stable_at_floor : (!within_roundoff || residual_reduced));

                    if (residual_tail ? tail_accepted : armijo_accepted)
                    {
                        double s_dot_s = 0.0;
                        double s_dot_y = 0.0;
                        double y_dot_y = 0.0;
                        double y_dot_my = 0.0;
                        for (int spin = 0; spin < channels; ++spin)
                        {
                            if (sweep[spin])
                            {
                                sweep[spin]->commit_accepted_lbfgs(
                                    spin_weights[spin], s_dot_s, s_dot_y, y_dot_y, y_dot_my);
                            }
                        }
                        const double curvature_scale = std::sqrt(std::max(0.0, s_dot_s * y_dot_y));
                        const double inv_sy = (s_dot_y > 0.0) ? (1.0 / s_dot_y) : 0.0;
                        if (s_dot_y > 1.0e-12 * curvature_scale && y_dot_my > 1.0e-30
                            && std::isfinite(s_dot_y) && std::isfinite(y_dot_my) && std::isfinite(inv_sy))
                        {
                            if (static_cast<int>(hist_rho.size()) >= lbfgs_max_hist)
                            {
                                hist_rho.erase(hist_rho.begin());
                            }
                            hist_rho.push_back(inv_sy);
                            lbfgs_gamma = std::max(1.0e-4, std::min(200.0, s_dot_y / y_dot_my));
                            for (auto &s : sweep)
                            {
                                if (s)
                                {
                                    s->push_lbfgs_pair(lbfgs_max_hist);
                                }
                            }
                        }
                        else if (!std::isfinite(s_dot_y) || s_dot_y <= 0.0)
                        {
                            reset_lbfgs();
                        }
                        accepted = std::move(trial);
                        accepted_snap = capture_snapshot();
                        accepted_alpha = alpha;
                        tail_iterations += static_cast<int>(residual_tail);
                        step_accepted = true;
                        break;
                    }
                    if (!residual_tail && !orbital_converged && energy_rejections >= 2 && domain_rejections == 0
                        && accepted.residual <= rescue_residual && small_prediction
                        && std::abs(last_dF) <= tail_energy_budget)
                    {
                        residual_tail = true;
                        restore_psi_and_rho(accepted_snap);
                        alpha = trial_step;
                        continue;
                    }
                    if (!residual_tail && trial.enthalpy > armijo_rhs + energy_roundoff)
                    {
                        ++energy_rejections;
                        const double curvature = last_dF - alpha * dir_slope;
                        if (curvature > 0.0 && std::isfinite(curvature) && -alpha * dir_slope > 100.0 * energy_roundoff)
                        {
                            const double interpolated = -0.5 * dir_slope * alpha * alpha / curvature;
                            reduced_step = std::max(0.1 * alpha, std::min(0.5 * alpha, interpolated));
                        }
                    }
                    else
                    {
                        ++residual_rejections;
                    }
                    ++iter_backtracks;
                    restore_psi_and_rho(accepted_snap);
                    alpha = reduced_step;
                }
            }

            total_backtracks += iter_backtracks;
            auto activate_hybrid_after_preloop = [&](int pre_iters)
            {
                const double pre_drho = drho;
#ifdef __EXX
                in_exx_preloop = false;
                XC_Functional::set_xc_type(cell.atoms[0].ncpp.xc_func);
                exx_nao.exc->two_level_step = 1;
                exx_active = true;
#endif
                update_state(false, false);
                require_hg(eval_variational(accepted, nullptr),
                           "HG hybrid variational re-evaluation after GGA preloop failed.");
                for (auto &s : sweep)
                {
                    if (s)
                    {
                        s->commit_initial();
                    }
                }
                accepted_snap = capture_snapshot();
                reset_lbfgs();
                tail_iterations = 0;
                if (root)
                {
                    log << std::scientific << std::setprecision(14)
                        << "HG_EXX_PRELOOP iters " << pre_iters
                        << " residual_Ry " << accepted.residual
                        << " pre_drho " << pre_drho
                        << " Eexx_Ry " << st.f_en.exx << std::defaultfloat << std::endl;
                }
            };
            if (!step_accepted)
            {
                restore_snapshot(accepted_snap);
                for (auto &s : sweep)
                {
                    if (s)
                    {
                        s->restore_accepted();
                    }
                }
                if (in_exx_preloop)
                {
                    activate_hybrid_after_preloop(niter);
                    continue;
                }
                if (root)
                {
                    log << std::scientific << std::setprecision(10)
                        << "HG_LS_FAILED iter " << niter << " residual_Ry " << accepted.residual
                        << " drho " << drho << " enthalpy_Ry " << accepted.enthalpy
                        << " slope " << dir_slope << " last_step " << last_alpha
                        << " last_dF " << last_dF << " energy_rej " << energy_rejections
                        << " residual_rej " << residual_rejections << " domain_rej " << domain_rejections
                        << std::defaultfloat << std::endl;
                }
                require_hg(false, "HG variational line search failed after rollback to last accepted state.");
            }
            if (in_exx_preloop)
            {
                const double pre_res_thr = std::max(5.0e-3, 100.0 * in.imag_time_thr);
                const double pre_rho_thr = std::max(5.0e-4, 100.0 * in.scf_thr);
                const int pre_max_iter = std::min(25, std::max(1, in.scf_nmax / 2));
                const bool pre_done = (accepted.residual <= pre_res_thr && drho <= pre_rho_thr)
                    || niter >= pre_max_iter;
                if (pre_done)
                {
                    activate_hybrid_after_preloop(niter);
                }
                continue;
            }

            const bool increased_precision = gint_precision_controller_.update_after_iteration(drho, in.scf_thr);
            gint_info_->set_exec_precision(gint_precision_controller_.current_precision());
            if (increased_precision)
            {
                LCAO_domain::dm2rho(dm.get_dmr_vec(), in.nspin, &chr, in.nelec, cell.omega, false);
                if (use_reduced_static)
                {
                    hg_sym::symmetrize_charge_subgroup(sym, in.nspin, chr);
                }
                st.pot->update_from_charge(&chr, &cell);
                ham.refresh();
                require_hg(eval_variational(accepted, nullptr),
                           "HG variational re-evaluation after GINT precision upgrade failed.");
                for (auto &s : sweep)
                {
                    if (s)
                    {
                        s->commit_initial();
                    }
                }
                accepted_snap = capture_snapshot();
                reset_lbfgs();
                tail_iterations = 0;
            }
            const bool pass = !in_exx_preloop && (!in.dft_plus_u || dftu.u_converged()) && !increased_precision
                && accepted.residual <= in.imag_time_thr && drho <= in.scf_thr;
            if (root)
            {
                log << std::scientific << std::setprecision(14) << "HG_SCF_ITER " << niter
                    << " residual_Ry " << accepted.residual << " drho " << drho
                    << " enthalpy_Ry " << accepted.enthalpy << " dF_Ry " << last_dF
                    << " step " << accepted_alpha << " evals " << eval_count
                    << " exx_evals " << exx_eval_count
                    << " backtracks " << iter_backtracks << " lbfgs_m " << hist_rho.size()
                    << " tail " << static_cast<int>(residual_tail)
                    << std::defaultfloat << std::endl;
            }
            if (pass)
            {
                conv_esolver = true;
                if (root)
                {
                    log << std::scientific << std::setprecision(14) << "HG_SCF_ACCEPT residual_Ry "
                        << accepted.residual << " drho " << drho << " evals " << eval_count
                        << " exx_evals " << exx_eval_count
                        << " backtracks " << total_backtracks << std::defaultfloat << std::endl;
                }
                break;
            }
        }
    }
    else if (!handoff)
    {
    for (niter = 1; niter <= in.scf_nmax; ++niter)
    {
        if (in.dft_plus_u && !dftu.u_converged())
        {
            dftu.uramping_update();
            ham.refresh();
            has_snapshot = false;
            retrying = false;
            prev_residual = -1.0;
            prev_drho = -1.0;
            good_streak = 0;
        }
        if (!eval_links())
        {
            if (has_snapshot && current_step > step_min && backtracks < 8)
            {
                restore_snapshot(saved);
                apply_step(0.5 * current_step);
                ++backtracks;
                good_streak = 0;
                retrying = true;
                if (root)
                {
                    log << std::scientific << std::setprecision(6) << "HG_ADAPT_BACKTRACK iter " << niter
                        << " reason singular_link new_step " << current_step << std::defaultfloat << std::endl;
                }
                continue;
            }
            hg_link::ensure(false);
        }
        Snapshot before = capture_snapshot();
        const double residual = run_sweeps(sweep, true);
        const bool spiked = has_snapshot && !retrying && (!std::isfinite(residual) ||
                            residual > std::max(1.5 * prev_residual, 10.0 * in.imag_time_thr));
        if (spiked)
        {
            require_hg(current_step > step_min && backtracks < 8, "HG step rejected after exhausted retries");
            restore_snapshot(saved);
            apply_step(0.5 * current_step);
            ++backtracks;
            good_streak = 0;
            retrying = true;
            if (root)
            {
                log << std::scientific << std::setprecision(6) << "HG_ADAPT_BACKTRACK iter " << niter
                    << " residual_Ry " << residual << " prev_residual_Ry " << prev_residual << " new_step "
                    << current_step << std::defaultfloat << std::endl;
            }
            continue;
        }
        const double step_used = current_step;
        update_state(true, field == 0.0 || residual <= in.imag_time_thr);
        if (!retrying)
        {
            if (prev_residual > 0. && residual <= in.imag_time_thr && residual >= 0.98 * prev_residual &&
                drho > in.scf_thr && drho >= 0.96 * prev_drho && current_step > step_min)
            {
                good_streak = 0;
                apply_step(0.7 * current_step);
            }
            else if (prev_residual > 0. && residual > 1.05 * prev_residual && drho > prev_drho &&
                current_step > feedback_floor)
            {
                good_streak = 0;
                apply_step(std::max(feedback_floor, 0.7 * current_step));
            }
            else if (prev_residual > 0. && residual <= 0.85 * prev_residual &&
                     (prev_drho < 0. || drho <= prev_drho || drho <= 10. * in.scf_thr))
            {
                ++good_streak;
                if (good_streak >= 2)
                {
                    apply_step(1.15 * current_step);
                    good_streak = 0;
                }
            }
            else
            {
                good_streak = 0;
            }
            saved = std::move(before);
            has_snapshot = true;
            prev_residual = residual;
            prev_drho = drho;
            backtracks = 0;
        }
        else
        {
            retrying = false;
        }
        const bool increased_precision = gint_precision_controller_.update_after_iteration(drho, in.scf_thr);
        gint_info_->set_exec_precision(gint_precision_controller_.current_precision());
        if (increased_precision)
        {
            ham.refresh();
            has_snapshot = false;
            retrying = false;
            prev_residual = -1.0;
            prev_drho = -1.0;
            good_streak = 0;
        }
        const bool pass = (!in.dft_plus_u || dftu.u_converged()) && !increased_precision && residual <= in.imag_time_thr &&
                          drho <= in.scf_thr;
        if (root)
        {
            log << std::scientific << std::setprecision(14) << "HG_SCF_ITER " << niter << " residual_Ry " << residual
                << " drho " << drho << " step " << step_used << std::defaultfloat << std::endl;
        }
        if (pass)
        {
            // The exact, unmixed density and exchange have just been rebuilt.
            // Check the actual returned orbitals without retracting or advancing them.
            const double accepted = step(sweep, false);
            if (accepted <= in.imag_time_thr)
            {
                conv_esolver = true;
                if (root)
                {
                    log << std::setprecision(14) << "HG_SCF_ACCEPT residual_Ry " << accepted << " drho " << drho
                        << std::defaultfloat << std::endl;
                }
                break;
            }
        }
    }
    }
    require_hg(conv_esolver, "Both residuals must converge with the refreshed Hamiltonian before force evaluation.");
    if (!handoff)
    {
        // Complete S-orthogonal virtual complement; at E = 0 also canonicalize the occupied
        // subspace so CalEDM::cal_edm reproduces the full gauge-invariant C_occ (C_occ^H H0 C_occ) C_occ^H.
        if (use_reduced_static)
        {
            const int n_rep = static_cast<int>(sym.rep_k.size());
            std::vector<int> rep_occ_per_k(static_cast<size_t>(channels) * static_cast<size_t>(n_rep), 0);
            for (int spin = 0; spin < channels; ++spin)
            {
                for (int r = 0; r < n_rep; ++r)
                {
                    rep_occ_per_k[static_cast<size_t>(spin * n_rep + r)] = occupied[spin];
                }
            }
            const auto pull_rep = [&](int idx, Z *h, Z *s, Z *c)
            {
                const int spin = idx / n_rep;
                const int r = idx % n_rep;
                pull(spin * spatial_points + sym.rep_k[static_cast<size_t>(r)], h, s, c);
            };
            const auto push_rep = [&](int idx, const Z *c, const double *energies)
            {
                const int spin = idx / n_rep;
                const int r = idx % n_rep;
                push(spin * spatial_points + sym.rep_k[static_cast<size_t>(r)], c, energies);
            };
            hg_fft::finalize_orbitals(n, nb, rep_occ_per_k, pull_rep, push_rep, field == 0.0);
            restore_full_psi_from_reps(field == 0.0);
        }
        else
        {
            std::vector<int> occ_per_k(nk, 0);
            for (int k = 0; k < nk; ++k)
            {
                occ_per_k[k] = occupied[channels == 2 && k >= spatial_points ? 1 : 0];
            }
            hg_fft::finalize_orbitals(n, nb, occ_per_k, pull, push, field == 0.0);
        }
        if (field == 0.0)
        {
            elecstate::calEBand(st.ekb, st.wg, st.f_en);
        }
    }
    // Use native H here: the reported internal energy subtracts the dipole trace once.
    // Evaluate every k point so intra-cell dipole shifts under nonsymmorphic operations
    // cancel identically against the full-BZ dipole trace below.
    if (field > 0. || handoff)
    {
        for (int k = 0; k < nk; ++k)
        {
            ham.updateHk(k);
            hamilt::MatrixBlock<Z> h;
            hamilt::MatrixBlock<Z> s;
            ham.matrix(h, s);
            psi->fix_k(k);
            module_rt::compute_ekb(&pv, nb, n, h.p, psi->get_pointer(), &st.ekb(k, 0), log);
        }
        elecstate::calEBand(st.ekb, st.wg, st.f_en);
    }
    if (channels == 2 || in.nspin == 4)
    {
        cell.magnet.compute_mag(
            cell.omega, chr.nrxx, chr.nxyz, chr.rho, in.nspin, PARAM.globalv.two_fermi, in.nelec, st.nelec_spin.data());
    }
    if (in.dft_plus_u)
    {
        st.set_dftu_energy(dftu.get_energy());
        dftu.set_occmat_ready();
    }
    st.cal_converged();
    st.f_en.deband = st.cal_delta_eband(cell);
    st.cal_energies(2, in.imp_sol, in.sc_mag_switch, in.dft_plus_u, in.assume_isolated);
    ham.refresh();
    if (handoff)
    {
        niter = 0;
    }
    if (root && !handoff)
    {
        log << std::setprecision(14) << "HG_SCF_CONVERGED " << niter << " Eexx_Ry " << st.f_en.exx << std::endl;
    }
    if (in.static_imag_time() && mesh.axes.empty())
    {
        hg_previous_positions_.clear();
        for (int t = 0; t < cell.ntype; ++t)
        {
            for (const auto &position : cell.atoms[t].taud)
            {
                hg_previous_positions_.push_back(position);
            }
        }
    }
    if (!handoff && !mesh.axes.empty())
    {
        if (istep == 0)
        {
            for (auto &axis_strings : hg_berry_strings_)
            {
                axis_strings.clear();
            }
        }
        berryphase berry(&pv);
        berry.lcao_init(cell, gd, kv, orb_, 1);
        Vec reduced_electronic{};
        for (int a : mesh.axes)
        {
            int modulus = 0;
            berry.direction = a + 1;
            berry.set_kpoints(kv, a + 1);
            const double phase = berry.unwrapped_hg_phase(
                cell, in.nspin, occupied[0], channels == 2 ? occupied[1] : -1, modulus, pw_wfc->npwk_max, psi,
                pw_rho, pw_wfc, kv, hg_berry_strings_[a]);
            require_hg(modulus == capacity && std::isfinite(phase), "Invalid Berry phase.");
            if (root)
            {
                log << "HG_BERRY lattice_axis " << a + 1 << " electronic_phase " << phase << " modulus " << modulus
                    << std::endl;
            }
            reduced_electronic[a] = phase;
        }
        if (in.static_imag_time())
        {
            TD_info *field_geometry = TD_info::td_vel_op;
            require_hg(field_geometry && bool(field_geometry->fold_dipole), "Missing static dipole operator.");
            // TD10 native DM(k) stores sum_b w_b conj(C_ib) C_jb in the same
            // distributed (i,j) layout as H(k), so Tr(rho V) = sum_{i,j} Re(DM_{ij} V_{ij}).
            std::vector<Z> local_dipole(static_cast<size_t>(pv.nloc));
            double local_trace = 0.;
            for (int k = 0; k < nk; ++k)
            {
                std::fill(local_dipole.begin(), local_dipole.end(), Z{});
                field_geometry->fold_dipole(kv.kvec_d[k], local_dipole.data(), pv.nrow);
                const Z *d = dm.get_dmk_ptr(k);
                for (size_t j = 0; j < local_dipole.size(); ++j)
                {
                    local_trace += std::real(d[j] * local_dipole[j]);
                }
            }
            double dipole_energy = local_trace;
            Parallel_Reduce::reduce_all(dipole_energy);
            const bool continuing = istep > 0 && hg_previous_positions_.size() == static_cast<size_t>(cell.nat);
            if (!continuing)
            {
                hg_previous_positions_.resize(cell.nat);
                hg_ionic_phase_ = {};
            }
            int atom = 0;
            for (int t = 0; t < cell.ntype; ++t)
            {
                for (int i = 0; i < cell.atoms[t].na; ++i, ++atom)
                {
                    const Vec position = cell.atoms[t].taud[i];
                    Vec displacement = position;
                    if (continuing)
                    {
                        for (int a = 0; a < 3; ++a)
                        {
                            displacement[a] = std::remainder(position[a] - hg_previous_positions_[atom][a], 1.0);
                        }
                    }
                    hg_ionic_phase_ += displacement * cell.atoms[t].ncpp.zv;
                    hg_previous_positions_[atom] = position;
                }
            }
            hg_electronic_phase_ = reduced_electronic;
            const Vec dipole = (hg_electronic_phase_ + hg_ionic_phase_) * cell.latvec * cell.lat0;
            const double internal = st.f_en.etot - dipole_energy;
            st.f_en.etot = internal - in.static_efield_ry_bohr() * dipole;
            if (root)
            {
                log << "HG_FIXED_FIELD internal_Ry " << internal << " dipole_operator_Ry " << dipole_energy
                    << " enthalpy_Ry " << st.f_en.etot << std::endl;
            }
        }
    }
}
} // namespace ModuleESolver
#endif
