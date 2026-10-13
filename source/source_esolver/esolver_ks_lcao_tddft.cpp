#include "esolver_ks_lcao_tddft.h"
#include "source_lcao/module_rt/boundary_fix.h"
#include "source_lcao/module_rt/td_folding.h"

//----------------IO-----------------
#include "source_base/global_variable.h"
#include "source_io/module_ctrl/ctrl_output_td.h"
#include "source_io/module_current/td_current_io.h"
#include "source_io/module_hs/write_HS_R.h"
#include "source_io/module_output/output_log.h"
#include "source_io/module_wf/read_wfc_nao.h"
#include "source_io/module_wf/write_wfc_nao.h"
//------LCAO HSolver ElecState-------
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/symmetry_rho.h"
#include "source_estate/module_dm/cal_dm_psi.h"
#include "source_estate/module_dm/cal_edm_tddft.h"
#include "source_estate/module_pot/H_TDDFT_pw.h"
#include "source_hsolver/hsolver_lcao.h"
#include "source_lcao/module_rt/evolve_elec.h"
#include "source_lcao/module_rt/norm_psi.h"
#include "source_lcao/rho_tau_lcao.h"
#include "source_base/constants.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_cell/k_vector_utils.h"
#include "source_cell/module_symmetry/field_symmetry.h"
#ifdef __EXX
#include "source_lcao/module_ri/Exx_LRI_interface.h"
#include "source_lcao/module_ri/RI_Util.h"
#include "source_lcao/module_ri/module_exx_symmetry/symmetry_rotation.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace ModuleESolver
{

namespace
{

template <typename T>
void write_forensic_density_dmr(const hamilt::HContainer<T>* dmr,
                                const int output_step,
                                const ModuleBase::Vector3<double>& A_cart,
                                const std::string& global_out_dir)
{
    if (dmr == nullptr)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::weight_dm_rho",
                                 "density DMR forensic output found a null DMR pointer");
    }
    std::ofstream forensic(global_out_dir + "td_symmetry_forensic_density_dmr_step"
                           + std::to_string(output_step) + ".dat");
    forensic << std::scientific << std::setprecision(17);
    forensic << "# output_step " << output_step << " atom_pairs "
             << dmr->size_atom_pairs() << "\n";
    forensic << "# A_cart_end " << A_cart.x << " " << A_cart.y << " " << A_cart.z << "\n";
    for (std::size_t iap = 0; iap < dmr->size_atom_pairs(); ++iap)
    {
        const auto& atom_pair = dmr->get_atom_pair(iap);
        forensic << "pair " << iap << " " << atom_pair.get_atom_i() << " "
                 << atom_pair.get_atom_j() << " " << atom_pair.get_R_size() << "\n";
        for (int ir = 0; ir < atom_pair.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> R = atom_pair.get_R_index(ir);
            const auto& matrix = atom_pair.get_HR_values(ir);
            forensic << "R " << ir << " " << R.x << " " << R.y << " " << R.z << " "
                     << matrix.get_row_size() << " " << matrix.get_col_size() << "\n";
            for (int mu = 0; mu < matrix.get_row_size(); ++mu)
            {
                for (int nu = 0; nu < matrix.get_col_size(); ++nu)
                {
                    const auto value = matrix.get_value(mu, nu);
                    forensic << "v " << mu << " " << nu << " " << std::real(value) << " "
                             << std::imag(value) << "\n";
                }
            }
        }
    }
}

} // namespace

#ifdef __EXX
namespace
{

bool forensic_env_enabled(const char* name)
{
    const char* value = std::getenv(name);
    return value != nullptr && std::string(value) == "1";
}

ModuleSymmetry::TCdouble forensic_vector_potential_direct(
    const UnitCell& ucell, const ModuleBase::Vector3<double>& A_cart)
{
    const double factor = ucell.lat0 / ModuleBase::TWO_PI;
    ModuleSymmetry::TCdouble A_direct;
    A_direct.x = factor * (A_cart.x * ucell.latvec.e11
                           + A_cart.y * ucell.latvec.e12
                           + A_cart.z * ucell.latvec.e13);
    A_direct.y = factor * (A_cart.x * ucell.latvec.e21
                           + A_cart.y * ucell.latvec.e22
                           + A_cart.z * ucell.latvec.e23);
    A_direct.z = factor * (A_cart.x * ucell.latvec.e31
                           + A_cart.y * ucell.latvec.e32
                           + A_cart.z * ucell.latvec.e33);
    return A_direct;
}

std::vector<std::complex<double>> forensic_ao_gauge_phase(
    const UnitCell& ucell, const ModuleBase::Vector3<double>& A_direct)
{
    const int nlocal = PARAM.globalv.nlocal;
    std::vector<std::complex<double>> phase(static_cast<std::size_t>(nlocal),
                                            std::complex<double>(1.0, 0.0));
    for (int iat = 0; iat < ucell.st.nat; ++iat)
    {
        const int it = ucell.st.iat2it[iat];
        const int ia = ucell.st.iat2ia[iat];
        const auto& tau = ucell.atoms[it].taud[ia];
        const double arg = ModuleBase::TWO_PI
                           * (A_direct.x * tau.x + A_direct.y * tau.y
                              + A_direct.z * tau.z);
        const std::complex<double> atom_phase(std::cos(arg), std::sin(arg));
        const int start = ucell.atoms[it].stapos_wf + ia * ucell.atoms[it].nw;
        for (int iw = 0; iw < ucell.atoms[it].nw; ++iw)
        {
            if (start + iw >= 0 && start + iw < nlocal)
            {
                phase[static_cast<std::size_t>(start + iw)] = atom_phase;
            }
        }
    }
    return phase;
}

std::vector<std::complex<double>> forensic_conjugate_by_inverse_ao_phase(
    const std::vector<std::complex<double>>& matrix,
    const std::vector<std::complex<double>>& phase,
    const Parallel_2D& pv)
{
    const int nlocal = PARAM.globalv.nlocal;
    std::vector<std::complex<double>> transformed(matrix.size(),
                                                  std::complex<double>(0.0, 0.0));
    for (int col = 0; col < nlocal; ++col)
    {
        for (int row = 0; row < nlocal; ++row)
        {
            if (!pv.in_this_processor(row, col))
            {
                continue;
            }
            const int local_row = pv.global2local_row(row);
            const int local_col = pv.global2local_col(col);
            const std::size_t index = static_cast<std::size_t>(
                local_col * pv.get_row_size() + local_row);
            transformed[index] = std::conj(phase[static_cast<std::size_t>(row)])
                                 * matrix[index]
                                 * phase[static_cast<std::size_t>(col)];
        }
    }
    return transformed;
}

std::pair<double, double> forensic_matrix_error(
    const std::vector<std::complex<double>>& lhs,
    const std::vector<std::complex<double>>& rhs)
{
    double max_abs = 0.0;
    double diff_norm2 = 0.0;
    double ref_norm2 = 0.0;
    const std::size_t n = std::min(lhs.size(), rhs.size());
    for (std::size_t i = 0; i < n; ++i)
    {
        const std::complex<double> diff = lhs[i] - rhs[i];
        max_abs = std::max(max_abs, std::abs(diff));
        diff_norm2 += std::norm(diff);
        ref_norm2 += std::norm(rhs[i]);
    }
    return {max_abs, std::sqrt(diff_norm2) / std::max(std::sqrt(ref_norm2), 1.0e-30)};
}

bool forensic_equivalent_k(const ModuleBase::Vector3<double>& lhs,
                           const ModuleBase::Vector3<double>& rhs,
                           const double tolerance)
{
    ModuleBase::Vector3<double> delta = lhs - rhs;
    delta.x -= std::round(delta.x);
    delta.y -= std::round(delta.y);
    delta.z -= std::round(delta.z);
    return delta.norm() <= tolerance;
}

bool forensic_time_independent_sewing(const UnitCell& ucell,
                                      const int isym,
                                      const ModuleBase::Vector3<double>& field_direction)
{
    std::vector<ModuleBase::Vector3<double>> atom_positions_direct(
        static_cast<std::size_t>(ucell.nat));
    std::vector<int> rotated_atom_indices(static_cast<std::size_t>(ucell.nat), -1);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        atom_positions_direct[static_cast<std::size_t>(iat)]
            = ucell.atoms[ucell.st.iat2it[iat]].taud[ucell.st.iat2ia[iat]];
        rotated_atom_indices[static_cast<std::size_t>(iat)]
            = ucell.symm.get_rotated_atom(isym, iat);
    }
    return ModuleSymmetry::FieldSymmetry::has_time_independent_center_sewing(
        atom_positions_direct,
        rotated_atom_indices,
        ucell.latvec,
        field_direction,
        ucell.symm.epsilon);
}

template <typename TR>
std::pair<double, double> forensic_folded_operator_error(
    const hamilt::HContainer<TR>& operator_R,
    const ModuleBase::Vector3<double>& k_full,
    const ModuleBase::Vector3<double>& k_rep,
    const ModuleBase::Vector3<double>& A_cart,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
    const std::vector<std::complex<double>>& sewing,
    const Parallel_2D& pv,
    std::vector<std::complex<double>>* predicted_out = nullptr,
    std::vector<std::complex<double>>* full_out = nullptr)
{
    const std::size_t nloc = static_cast<std::size_t>(pv.get_local_size());
    const int nlocal = PARAM.globalv.nlocal;
    std::vector<std::complex<double>> full(nloc, 0.0);
    std::vector<std::complex<double>> rep(nloc, 0.0);
    std::vector<std::complex<double>> sewing_conj(nloc, 0.0);
    std::vector<std::complex<double>> tmp(nloc, 0.0);
    std::vector<std::complex<double>> predicted(nloc, 0.0);
    module_rt::folding_HR_td(operator_R, full.data(), k_full, A_cart, phase_hybrid, pv.get_row_size(), 1);
    module_rt::folding_HR_td(operator_R, rep.data(), k_rep, A_cart, phase_hybrid, pv.get_row_size(), 1);
    for (std::size_t i = 0; i < nloc; ++i)
    {
        sewing_conj[i] = std::conj(sewing[i]);
    }
    const char transpose = 'T';
    const char notrans = 'N';
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    const int i1 = 1;
    ScalapackConnector::gemm(transpose,
                             notrans,
                             nlocal,
                             nlocal,
                             nlocal,
                             one,
                             sewing.data(),
                             i1,
                             i1,
                             pv.desc,
                             rep.data(),
                             i1,
                             i1,
                             pv.desc,
                             zero,
                             tmp.data(),
                             i1,
                             i1,
                             pv.desc);
    ScalapackConnector::gemm(notrans,
                             notrans,
                             nlocal,
                             nlocal,
                             nlocal,
                             one,
                             tmp.data(),
                             i1,
                             i1,
                             pv.desc,
                             sewing_conj.data(),
                             i1,
                             i1,
                             pv.desc,
                             zero,
                             predicted.data(),
                             i1,
                             i1,
                             pv.desc);
    const auto error = forensic_matrix_error(predicted, full);
    if (predicted_out != nullptr)
    {
        *predicted_out = std::move(predicted);
    }
    if (full_out != nullptr)
    {
        *full_out = std::move(full);
    }
    return error;
}

std::pair<std::complex<double>, double> forensic_affine_metric_residual(
    const std::vector<std::complex<double>>& predicted,
    const std::vector<std::complex<double>>& reference,
    const std::vector<std::complex<double>>& metric)
{
    std::complex<double> numerator(0.0, 0.0);
    double denominator = 0.0;
    double reference_norm2 = 0.0;
    const std::size_t n = std::min(predicted.size(), std::min(reference.size(), metric.size()));
    for (std::size_t i = 0; i < n; ++i)
    {
        numerator += std::conj(metric[i]) * (predicted[i] - reference[i]);
        denominator += std::norm(metric[i]);
        reference_norm2 += std::norm(reference[i]);
    }
    const std::complex<double> shift = numerator / std::max(denominator, 1.0e-30);
    double residual_norm2 = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
        residual_norm2 += std::norm(predicted[i] - reference[i] - shift * metric[i]);
    }
    return {shift, std::sqrt(residual_norm2) / std::max(std::sqrt(reference_norm2), 1.0e-30)};
}

template <typename TR>
void write_full_dmk_self_sewing(const UnitCell& ucell,
                                const K_Vectors& kv_full,
                                const Parallel_2D& pv,
                                const std::vector<std::vector<std::complex<double>>>& dmk,
                                const hamilt::HContainer<TR>& hR,
                                const hamilt::HContainer<TR>& sR,
                                const ModuleBase::Vector3<double>& A_mid_cart,
                                const ModuleBase::Vector3<double>& A_end_cart,
                                const ModuleBase::Vector3<double>& E_cart,
                                const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_mid,
                                const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_end,
                                const std::string& global_out_dir,
                                const std::string& sample_label,
                                const hamilt::HContainer<TR>* previous_hR,
                                const int istep)
{
    if (GlobalV::NPROC != 1 || PARAM.inp.nspin != 1 || kv_full.get_nkstot_full() <= 0
        || kv_full.kvec_d_full.size() != static_cast<std::size_t>(kv_full.get_nkstot_full()))
    {
        return;
    }

    ModuleBase::Vector3<double> field_direction(0.0, 0.0, 0.0);
    if (PARAM.inp.td_vext_dire.size() != 1)
    {
        return;
    }
    field_direction[PARAM.inp.td_vext_dire.front() - 1] = 1.0;
    auto field_operations = ModuleSymmetry::FieldSymmetry::preserving_operation_indices(
        ucell.symm.gmatrix,
        ucell.symm.nrotk,
        ucell.latvec,
        field_direction,
        ucell.symm.epsilon);
    const std::size_t rotation_only_operation_count = field_operations.size();
    const bool static_sewing_only
        = forensic_env_enabled("ABACUS_TD_SYMMETRY_FORENSIC_STATIC_SEWING");
    if (static_sewing_only)
    {
        field_operations.erase(
            std::remove_if(field_operations.begin(),
                           field_operations.end(),
                           [&](const int isym)
                           {
                               return !forensic_time_independent_sewing(
                                   ucell, isym, field_direction);
                           }),
            field_operations.end());
    }
    if (field_operations.empty())
    {
        return;
    }

    // Re-run the same subgroup k-point planner on a copy of the full-BZ
    // metadata.  This gives an independent representative/star map while
    // leaving the production full trajectory untouched.
    K_Vectors reduced;
    reduced = kv_full;
    reduced.field_symmetry_active = true;
    reduced.field_symmetry_operations = field_operations;
    std::string ignored_kpt_report;
    bool match = true;
    KVectorUtils::kvec_ibz_kpoint(reduced,
                                  ucell.symm,
                                  true,
                                  ignored_kpt_report,
                                  ucell,
                                  match,
                                  &field_operations);
    if (!match || reduced.get_nkstot() <= 0
        || reduced.ibz_index.size() != static_cast<std::size_t>(kv_full.get_nkstot_full())
        || reduced.kstar_operation.size() != static_cast<std::size_t>(kv_full.get_nkstot_full()))
    {
        return;
    }

    const int nk_full = kv_full.get_nkstot_full();
    const int nk_ibz = reduced.get_nkstot();
    // kvec_ibz_kpoint() may replace a representative with the max-|k|
    // member after initially recording the operation map.  Rebuild the map
    // against the final representatives, exactly as the production planner
    // does, before using it as a reference.
    reduced.kstar_operation.assign(static_cast<std::size_t>(nk_full), -1);
    reduced.kstars.clear();
    reduced.kstars.resize(static_cast<std::size_t>(nk_ibz));
    for (int ik = 0; ik < nk_full; ++ik)
    {
        const int rep = reduced.ibz_index[ik];
        int matched_operation = -1;
        for (const int isym : field_operations)
        {
            const auto rotated_k = kv_full.kvec_d_full[ik] * ucell.symm.kgmatrix[isym];
            if (forensic_equivalent_k(rotated_k, reduced.kvec_d[rep], ucell.symm.epsilon))
            {
                matched_operation = isym;
                break;
            }
        }
        if (matched_operation < 0)
        {
            return;
        }
        reduced.kstar_operation[static_cast<std::size_t>(ik)] = matched_operation;
        reduced.kstars[static_cast<std::size_t>(rep)].insert(
            std::make_pair(matched_operation, kv_full.kvec_d_full[ik]));
    }

    std::vector<int> rep_raw(static_cast<std::size_t>(nk_ibz), -1);
    for (int ik = 0; ik < nk_full; ++ik)
    {
        const int rep = reduced.ibz_index[ik];
        if (rep < 0 || rep >= nk_ibz)
        {
            return;
        }
        if (rep_raw[static_cast<std::size_t>(rep)] < 0
            && forensic_equivalent_k(kv_full.kvec_d_full[ik], reduced.kvec_d[rep], ucell.symm.epsilon))
        {
            rep_raw[static_cast<std::size_t>(rep)] = ik;
        }
    }
    for (const int raw : rep_raw)
    {
        if (raw < 0)
        {
            return;
        }
    }

    const auto period = RI_Util::get_Born_vonKarmen_period(reduced);
    ModuleSymmetry::Symmetry_rotation symrot;
    symrot.find_irreducible_sector(ucell.symm,
                                   ucell.atoms,
                                   ucell.st,
                                   RI_Util::get_Born_von_Karmen_cells(period),
                                   period,
                                   ucell.lat);
    symrot.set_abfs_Lmax(0);
    symrot.cal_Ms(reduced, ucell, pv);

    const ModuleBase::Vector3<double> A_left_cart(2.0 * A_mid_cart.x - A_end_cart.x,
                                                  2.0 * A_mid_cart.y - A_end_cart.y,
                                                  2.0 * A_mid_cart.z - A_end_cart.z);
    const std::vector<std::string> frame_names = {"zero", "left", "mid", "end"};
    const std::vector<ModuleBase::Vector3<double>> frame_A_cart = {
        ModuleBase::Vector3<double>(0.0, 0.0, 0.0), A_left_cart, A_mid_cart, A_end_cart};
    std::vector<std::vector<std::complex<double>>> frame_ao_phases;
    frame_ao_phases.reserve(frame_A_cart.size());
    for (const auto& frame_A : frame_A_cart)
    {
        frame_ao_phases.push_back(
            forensic_ao_gauge_phase(ucell, forensic_vector_potential_direct(ucell, frame_A)));
    }
    const std::size_t nloc = static_cast<std::size_t>(pv.get_local_size());
    const int nlocal = PARAM.globalv.nlocal;
    const char dagger = 'C';
    const char notrans = 'N';
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    const int i1 = 1;
    if (dmk.size() != static_cast<std::size_t>(nk_full))
    {
        return;
    }

    std::ofstream out(global_out_dir + "td_symmetry_forensic_dmk_self_step"
                      + std::to_string(istep + 1) + sample_label + ".dat");
    std::ofstream matrices;
    if (previous_hR != nullptr)
    {
        matrices.open(global_out_dir + "td_symmetry_forensic_predictor_matrices.dat");
        matrices << std::scientific << std::setprecision(17);
        matrices << "# nlocal " << nlocal << " nk_full " << nk_full << "\n";
        matrices << "# predictor: H used in first solve; DMK is still input/left state; column-major\n";
    }
    out << std::scientific << std::setprecision(17);
    out << "# output_step " << istep + 1 << "\n";
    out << "# sample_label " << sample_label << "\n";
    out << "# full-BZ trajectory; independent field-subgroup map; frame sewing M_A=D_A^dagger M_0 D_A\n";
    out << "# rotation_only_operation_count " << rotation_only_operation_count << "\n";
    out << "# retained_operation_count " << field_operations.size() << "\n";
    out << "# static_sewing_only " << static_sewing_only << "\n";
    out << "# A_left_cart " << A_left_cart.x << " " << A_left_cart.y << " " << A_left_cart.z << "\n";
    out << "# A_mid_cart " << A_mid_cart.x << " " << A_mid_cart.y << " " << A_mid_cart.z << "\n";
    out << "# A_end_cart " << A_end_cart.x << " " << A_end_cart.y << " " << A_end_cart.z << "\n";
    out << "# E_cart " << E_cart.x << " " << E_cart.y << " " << E_cart.z << "\n";
    out << "# ik_full rep isym q_error";
    for (const auto& name : frame_names)
    {
        out << " " << name << "_max_abs " << name << "_relative_fro";
    }
    out << " mid_H_max_abs mid_H_relative_fro mid_S_max_abs mid_S_relative_fro"
           " end_H_max_abs end_H_relative_fro end_S_max_abs end_S_relative_fro"
           " end_H_shift_real end_H_shift_imag end_H_affine_relative_fro"
           " end_K_connection_max_abs end_K_connection_relative_fro"
           " end_K_opposite_connection_max_abs end_K_opposite_connection_relative_fro\n";
    std::vector<double> max_abs(frame_names.size(), 0.0);
    std::vector<double> max_rel(frame_names.size(), 0.0);
    double max_h_abs = 0.0;
    double max_h_rel = 0.0;
    double max_s_abs = 0.0;
    double max_s_rel = 0.0;
    double max_mid_h_abs = 0.0;
    double max_mid_h_rel = 0.0;
    double max_mid_s_abs = 0.0;
    double max_mid_s_rel = 0.0;
    double max_h_affine_rel = 0.0;
    double max_connection_abs = 0.0;
    double max_connection_rel = 0.0;
    double max_opposite_connection_rel = 0.0;
    double max_q_error = 0.0;
    for (int ik = 0; ik < nk_full; ++ik)
    {
        const int rep = reduced.ibz_index[ik];
        const int isym = reduced.kstar_operation[ik];
        if (isym < 0 || isym >= ucell.symm.nrotk)
        {
            return;
        }
        const auto rotated_k = kv_full.kvec_d_full[ik] * ucell.symm.kgmatrix[isym];
        ModuleBase::Vector3<double> delta = rotated_k - reduced.kvec_d[rep];
        delta.x -= std::round(delta.x);
        delta.y -= std::round(delta.y);
        delta.z -= std::round(delta.z);
        const double q_error = delta.norm();
        max_q_error = std::max(max_q_error, q_error);

        const auto ordinary_m = symrot.contruct_2d_rot_mat_ao(ucell.symm,
                                                              ucell.atoms,
                                                              ucell.st,
                                                              reduced.kvec_d[rep],
                                                              isym,
                                                              pv);
        out << ik << " " << rep << " " << isym << " " << q_error;
        for (std::size_t iframe = 0; iframe < frame_names.size(); ++iframe)
        {
            const auto sewing
                = forensic_conjugate_by_inverse_ao_phase(ordinary_m, frame_ao_phases[iframe], pv);
            std::vector<std::complex<double>> tmp(nloc, 0.0);
            std::vector<std::complex<double>> predicted(nloc, 0.0);
            ScalapackConnector::gemm(dagger,
                                     notrans,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one,
                                     sewing.data(),
                                     i1,
                                     i1,
                                     pv.desc,
                                     dmk[static_cast<std::size_t>(rep_raw[rep])].data(),
                                     i1,
                                     i1,
                                     pv.desc,
                                     zero,
                                     tmp.data(),
                                     i1,
                                     i1,
                                     pv.desc);
            ScalapackConnector::gemm(notrans,
                                     notrans,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one,
                                     tmp.data(),
                                     i1,
                                     i1,
                                     pv.desc,
                                     sewing.data(),
                                     i1,
                                     i1,
                                     pv.desc,
                                     zero,
                                     predicted.data(),
                                     i1,
                                     i1,
                                     pv.desc);
            const auto error = forensic_matrix_error(predicted, dmk[static_cast<std::size_t>(ik)]);
            max_abs[iframe] = std::max(max_abs[iframe], error.first);
            max_rel[iframe] = std::max(max_rel[iframe], error.second);
            out << " " << error.first << " " << error.second;
        }
        const auto midpoint_sewing
            = forensic_conjugate_by_inverse_ao_phase(ordinary_m, frame_ao_phases[2], pv);
        std::vector<std::complex<double>> h_mid_full;
        std::vector<std::complex<double>> s_mid_full;
        const auto mid_h_error = forensic_folded_operator_error(
            hR, kv_full.kvec_d_full[ik], reduced.kvec_d[rep], A_mid_cart, phase_mid, midpoint_sewing, pv,
            nullptr, &h_mid_full);
        const auto mid_s_error = forensic_folded_operator_error(
            sR, kv_full.kvec_d_full[ik], reduced.kvec_d[rep], A_mid_cart, phase_mid, midpoint_sewing, pv,
            nullptr, &s_mid_full);
        max_mid_h_abs = std::max(max_mid_h_abs, mid_h_error.first);
        max_mid_h_rel = std::max(max_mid_h_rel, mid_h_error.second);
        max_mid_s_abs = std::max(max_mid_s_abs, mid_s_error.first);
        max_mid_s_rel = std::max(max_mid_s_rel, mid_s_error.second);
        const auto endpoint_sewing
            = forensic_conjugate_by_inverse_ao_phase(ordinary_m, frame_ao_phases.back(), pv);
        if (previous_hR != nullptr)
        {
            std::vector<std::complex<double>> h_previous(nloc, {0.0, 0.0});
            module_rt::folding_HR_td(*previous_hR, h_previous.data(), kv_full.kvec_d_full[ik],
                                    A_mid_cart, phase_mid, pv.get_row_size(), 1);
            matrices << "k " << ik << " rep_raw " << rep_raw[static_cast<std::size_t>(rep)]
                     << " isym " << isym << "\n";
            const auto dump_matrix = [&matrices](const char* name,
                                                const std::vector<std::complex<double>>& values)
            {
                matrices << name << " " << values.size() << "\n";
                for (const auto& value : values)
                {
                    matrices << value.real() << " " << value.imag() << "\n";
                }
            };
            dump_matrix("M_left", ordinary_m);
            dump_matrix("M_mid", midpoint_sewing);
            dump_matrix("M_end", endpoint_sewing);
            dump_matrix("K_right_mid", h_mid_full);
            dump_matrix("K_left_mid", h_previous);
            dump_matrix("S_mid", s_mid_full);
            dump_matrix("DMK_left", dmk[static_cast<std::size_t>(ik)]);
        }
        std::vector<std::complex<double>> h_predicted;
        std::vector<std::complex<double>> h_full;
        std::vector<std::complex<double>> s_full;
        const auto h_error = forensic_folded_operator_error(
            hR,
            kv_full.kvec_d_full[ik],
            reduced.kvec_d[rep],
            A_end_cart,
            phase_end,
            endpoint_sewing,
            pv,
            &h_predicted,
            &h_full);
        const auto s_error = forensic_folded_operator_error(
            sR,
            kv_full.kvec_d_full[ik],
            reduced.kvec_d[rep],
            A_end_cart,
            phase_end,
            endpoint_sewing,
            pv,
            nullptr,
            &s_full);
        const auto h_affine = forensic_affine_metric_residual(h_predicted, h_full, s_full);
        // W=M^T maps representative coefficients to full-k coefficients.
        // A moving frame obeys K_full=W K_rep W^dagger+i S_full dot(W) W^dagger.
        // With W=D_A W_0 D_A^dagger and E=-dot(A), the extra term is S_full C,
        // C_ii=E.(tau_i-tau_g(i)). E is in Ry/bohr and tau below is in bohr.
        // This is a parameter-free gate, not a fitted scalar energy shift.
        std::vector<std::complex<double>> k_connected(h_predicted);
        std::vector<std::complex<double>> k_opposite(h_predicted);
        for (int iat = 0; iat < ucell.nat; ++iat)
        {
            const int mapped = ucell.symm.get_rotated_atom(isym, iat);
            const auto shift = (ucell.get_tau(iat) - ucell.get_tau(mapped)) * ucell.lat0;
            const double connection = E_cart.x * shift.x + E_cart.y * shift.y + E_cart.z * shift.z;
            const int it = ucell.st.iat2it[iat];
            const int ia = ucell.st.iat2ia[iat];
            const int start = ucell.atoms[it].stapos_wf + ia * ucell.atoms[it].nw;
            for (int iw = 0; iw < ucell.atoms[it].nw; ++iw)
            {
                const int col = start + iw;
                for (int row = 0; row < nlocal; ++row)
                {
                    if (!pv.in_this_processor(row, col))
                    {
                        continue;
                    }
                    const std::size_t index = static_cast<std::size_t>(
                        pv.global2local_col(col) * pv.get_row_size() + pv.global2local_row(row));
                    k_connected[index] += s_full[index] * connection;
                    k_opposite[index] -= s_full[index] * connection;
                }
            }
        }
        const auto connection_error = forensic_matrix_error(k_connected, h_full);
        const auto opposite_error = forensic_matrix_error(k_opposite, h_full);
        max_connection_abs = std::max(max_connection_abs, connection_error.first);
        max_connection_rel = std::max(max_connection_rel, connection_error.second);
        max_opposite_connection_rel = std::max(max_opposite_connection_rel, opposite_error.second);
        max_h_abs = std::max(max_h_abs, h_error.first);
        max_h_rel = std::max(max_h_rel, h_error.second);
        max_s_abs = std::max(max_s_abs, s_error.first);
        max_s_rel = std::max(max_s_rel, s_error.second);
        max_h_affine_rel = std::max(max_h_affine_rel, h_affine.second);
        out << " " << mid_h_error.first << " " << mid_h_error.second
            << " " << mid_s_error.first << " " << mid_s_error.second
            << " " << h_error.first << " " << h_error.second
            << " " << s_error.first << " " << s_error.second
            << " " << h_affine.first.real() << " " << h_affine.first.imag()
            << " " << h_affine.second
            << " " << connection_error.first << " " << connection_error.second
            << " " << opposite_error.first << " " << opposite_error.second << "\n";
    }
    out << "# max_q_error " << max_q_error << "\n";
    for (std::size_t iframe = 0; iframe < frame_names.size(); ++iframe)
    {
        out << "# " << frame_names[iframe] << "_max_abs " << max_abs[iframe] << "\n";
        out << "# " << frame_names[iframe] << "_max_relative_fro " << max_rel[iframe] << "\n";
    }
    out << "# mid_H_max_abs " << max_mid_h_abs << "\n";
    out << "# mid_H_max_relative_fro " << max_mid_h_rel << "\n";
    out << "# mid_S_max_abs " << max_mid_s_abs << "\n";
    out << "# mid_S_max_relative_fro " << max_mid_s_rel << "\n";
    out << "# end_H_max_abs " << max_h_abs << "\n";
    out << "# end_H_max_relative_fro " << max_h_rel << "\n";
    out << "# end_S_max_abs " << max_s_abs << "\n";
    out << "# end_S_max_relative_fro " << max_s_rel << "\n";
    out << "# end_H_max_affine_relative_fro " << max_h_affine_rel << "\n";
    out << "# end_K_connection_max_abs " << max_connection_abs << "\n";
    out << "# end_K_connection_max_relative_fro " << max_connection_rel << "\n";
    out << "# end_K_opposite_connection_max_relative_fro " << max_opposite_connection_rel << "\n";
}

} // namespace
#endif

template <typename TR, typename Device>
ESolver_KS_LCAO_TDDFT<TR, Device>::ESolver_KS_LCAO_TDDFT()
{
    this->classname = "ESolver_rtTDDFT";
    this->basisname = "LCAO";

    // If the device is GPU, we must open use_tensor and use_lapack
    ct::DeviceType ct_device_type = ct::DeviceTypeToEnum<Device>::value;
    if (ct_device_type == ct::DeviceType::GpuDevice)
    {
        use_tensor = true;
        if (PARAM.inp.ks_solver != "cusolvermp")
        {
            use_lapack = true;
        }
    }
}

template <typename TR, typename Device>
ESolver_KS_LCAO_TDDFT<TR, Device>::~ESolver_KS_LCAO_TDDFT()
{
    //*************************************************
    // Do not add any code in this destructor function
    //*************************************************
    if (psi_laststep != nullptr)
    {
        delete psi_laststep;
        psi_laststep = nullptr;
    }

    if (td_p != nullptr)
    {
        delete td_p;
    }
    TD_info::td_vel_op = nullptr;

    if (td_mg_ != nullptr)
    {
        delete td_mg_;
        td_mg_ = nullptr;
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::before_all_runners(UnitCell& ucell, const Input_para& inp)
{
    // Run before_all_runners in ESolver_KS_LCAO
    ESolver_KS_LCAO<std::complex<double>, TR>::before_all_runners(ucell, inp);

    td_p = new TD_info(&ucell, this->pv, this->orb_);
    TD_info::td_vel_op = td_p;
    totstep += TD_info::estep_shift;

    if (PARAM.inp.td_field_symmetry)
    {
        td_kpoint_symmetry_.reset(new module_rt::TD_KPointSymmetry());
        td_kpoint_symmetry_->initialize(ucell, this->kv, this->pv);
        GlobalV::ofs_running << "Trajectory-compatible field-symmetry restoration is enabled for DMK, DMR, and current; EDMK/force remains guarded"
                             << std::endl;
    }

    if (PARAM.inp.init_wfc == "file")
    {
        if (!ModuleIO::read_wfc_nao(PARAM.globalv.global_readin_dir,
                                    this->pv,
                                    *(this->psi),
                                    this->pelec->ekb,
                                    this->pelec->wg,
                                    this->kv.ik2iktot,
                                    this->kv.get_nkstot(),
                                    PARAM.inp.nspin,
                                    0,
                                    TD_info::estep_shift))
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT", "Read electronic wavefunction from file failed!");
        }
    }

    if (berryphase::berry_phase_flag)
    {
        bp.reset(new berryphase(&(this->pv)));
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::runner(UnitCell& ucell, const int istep)
{
    ModuleBase::TITLE("ESolver_KS_LCAO_TDDFT", "runner");
    ModuleBase::timer::start(this->classname, "runner");

    //----------------------------------------------------------------
    // 1) before_scf (electronic iteration loops)
    //----------------------------------------------------------------
    this->before_scf(ucell, istep); // From ESolver_KS_LCAO
    auto* hamilt_lcao
        = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
    td_p->initialize_phase_hybrid(ucell, hamilt_lcao->getHR());
    td_p->calculate_grad_overlap(this->pv, ucell, this->gd, this->orb_.cutoffs(), this->two_center_bundle_.overlap_orb.get());
    // Initialize the moving spatial gauge
    if (use_td_moving_gauge && this->td_mg_ == nullptr)
    {
        this->td_mg_ = new module_rt::TD_MovingGauge();
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const hamilt::HContainer<TR>* sR_template = hamilt_lcao->getSR();
        this->td_mg_->init_DR(sR_template, &ucell, &this->pv, this->two_center_bundle_.overlap_orb.get());
    }

    if (td_kpoint_symmetry_ && td_kpoint_symmetry_->enabled())
    {
        td_kpoint_symmetry_->restore_dmr(*this->dmat.dm, ucell, this->kv);

#ifdef __EXX
        static bool forensic_invariants_written = false;
        const char* forensic_mode = std::getenv("ABACUS_TD_SYMMETRY_FORENSIC");
        if (!forensic_invariants_written && forensic_mode != nullptr
            && std::string(forensic_mode) == "DMK"
            && TD_info::cart_At_end.norm() > 1.0e-14)
        {
            const double direct_factor = ucell.lat0 / ModuleBase::TWO_PI;
            ModuleSymmetry::TCdouble A_direct;
            A_direct.x = direct_factor
                         * (TD_info::cart_At_end.x * ucell.latvec.e11
                            + TD_info::cart_At_end.y * ucell.latvec.e12
                            + TD_info::cart_At_end.z * ucell.latvec.e13);
            A_direct.y = direct_factor
                         * (TD_info::cart_At_end.x * ucell.latvec.e21
                            + TD_info::cart_At_end.y * ucell.latvec.e22
                            + TD_info::cart_At_end.z * ucell.latvec.e23);
            A_direct.z = direct_factor
                         * (TD_info::cart_At_end.x * ucell.latvec.e31
                            + TD_info::cart_At_end.y * ucell.latvec.e32
                            + TD_info::cart_At_end.z * ucell.latvec.e33);

            const auto& endpoint_phase = td_p->get_phase_hybrid_end();
            double max_phase_error = 0.0;
            for (const auto& phase_entry : endpoint_phase)
            {
                const auto& R = phase_entry.first;
                const double arg = ModuleBase::TWO_PI
                                   * (A_direct.x * R.x + A_direct.y * R.y
                                      + A_direct.z * R.z);
                const std::complex<double> expected(std::cos(arg), std::sin(arg));
                max_phase_error = std::max(max_phase_error,
                                           std::abs(expected - phase_entry.second));
            }

            const int nk_full = this->kv.get_nkstot_full();
            const int nlocal = PARAM.globalv.nlocal;
            const std::size_t matrix_size = static_cast<std::size_t>(this->pv.get_local_size());
            const char transpose = 'T';
            const char notrans = 'N';
            const std::complex<double> one(1.0, 0.0);
            const std::complex<double> zero(0.0, 0.0);
            const int i1 = 1;
            double max_q_error = 0.0;
            double max_sewing_abs = 0.0;
            double max_sewing_rel = 0.0;

            std::ofstream forensic(PARAM.globalv.global_out_dir
                                   + "td_symmetry_forensic_invariants.dat");
            forensic << std::scientific << std::setprecision(17);
            forensic << "# output_step " << istep + 1 << "\n";
            forensic << "# A_cart_end " << TD_info::cart_At_end.x << " "
                     << TD_info::cart_At_end.y << " " << TD_info::cart_At_end.z << "\n";
            forensic << "# A_direct_end " << A_direct.x << " " << A_direct.y
                     << " " << A_direct.z << "\n";
            forensic << "# max_phase_error " << max_phase_error << "\n";
            forensic << "# overlap operator sewing uses M^T S_rep M^*\n";
            forensic << "# ik_full rep isym q_error sewing_max_abs sewing_rel_fro\n";

            for (int ik = 0; ik < nk_full; ++ik)
            {
                const int rep = this->kv.ibz_index[ik];
                const int isym = this->kv.kstar_operation[ik];
                ModuleSymmetry::TCdouble q_full;
                q_full.x = this->kv.kvec_d_full[ik].x + A_direct.x;
                q_full.y = this->kv.kvec_d_full[ik].y + A_direct.y;
                q_full.z = this->kv.kvec_d_full[ik].z + A_direct.z;
                ModuleSymmetry::TCdouble q_rep;
                q_rep.x = this->kv.kvec_d[rep].x + A_direct.x;
                q_rep.y = this->kv.kvec_d[rep].y + A_direct.y;
                q_rep.z = this->kv.kvec_d[rep].z + A_direct.z;
                ModuleSymmetry::TCdouble rotated_q
                    = q_full * ucell.symm.kgmatrix[isym];
                rotated_q.x -= q_rep.x;
                rotated_q.y -= q_rep.y;
                rotated_q.z -= q_rep.z;
                rotated_q.x -= std::round(rotated_q.x);
                rotated_q.y -= std::round(rotated_q.y);
                rotated_q.z -= std::round(rotated_q.z);
                const double q_error = rotated_q.norm();
                max_q_error = std::max(max_q_error, q_error);

                std::vector<std::complex<double>> s_full(matrix_size, 0.0);
                std::vector<std::complex<double>> s_rep(matrix_size, 0.0);
                std::vector<std::complex<double>> tmp(matrix_size, 0.0);
                std::vector<std::complex<double>> s_pred(matrix_size, 0.0);
                std::vector<std::complex<double>> sewing_conj(matrix_size, 0.0);
                module_rt::folding_HR_td(*hamilt_lcao->getSR(),
                                         s_full.data(),
                                         this->kv.kvec_d_full[ik],
                                         TD_info::cart_At_end,
                                         endpoint_phase,
                                         this->pv.get_row_size(),
                                         1);
                module_rt::folding_HR_td(*hamilt_lcao->getSR(),
                                         s_rep.data(),
                                         this->kv.kvec_d[rep],
                                         TD_info::cart_At_end,
                                         endpoint_phase,
                                         this->pv.get_row_size(),
                                         1);
                const auto sewing
                    = td_kpoint_symmetry_->symmetry_rotation().contruct_2d_rot_mat_ao(
                        ucell.symm, ucell.atoms, ucell.st, q_rep, isym, this->pv);
                for (std::size_t i = 0; i < matrix_size; ++i)
                {
                    sewing_conj[i] = std::conj(sewing[i]);
                }
                ScalapackConnector::gemm(transpose,
                                         notrans,
                                         nlocal,
                                         nlocal,
                                         nlocal,
                                         one,
                                          sewing.data(),
                                         i1,
                                         i1,
                                         this->pv.desc,
                                         s_rep.data(),
                                         i1,
                                         i1,
                                         this->pv.desc,
                                         zero,
                                         tmp.data(),
                                         i1,
                                         i1,
                                         this->pv.desc);
                ScalapackConnector::gemm(notrans,
                                         notrans,
                                         nlocal,
                                         nlocal,
                                         nlocal,
                                         one,
                                         tmp.data(),
                                         i1,
                                         i1,
                                         this->pv.desc,
                                          sewing_conj.data(),
                                         i1,
                                         i1,
                                         this->pv.desc,
                                         zero,
                                         s_pred.data(),
                                         i1,
                                         i1,
                                         this->pv.desc);

                double sewing_abs = 0.0;
                double diff_norm2 = 0.0;
                double ref_norm2 = 0.0;
                for (std::size_t i = 0; i < matrix_size; ++i)
                {
                    const double diff = std::abs(s_pred[i] - s_full[i]);
                    sewing_abs = std::max(sewing_abs, diff);
                    diff_norm2 += std::norm(s_pred[i] - s_full[i]);
                    ref_norm2 += std::norm(s_full[i]);
                }
                const double sewing_rel = std::sqrt(diff_norm2)
                                          / std::max(std::sqrt(ref_norm2), 1.0e-30);
                max_sewing_abs = std::max(max_sewing_abs, sewing_abs);
                max_sewing_rel = std::max(max_sewing_rel, sewing_rel);
                forensic << ik << " " << rep << " " << isym << " " << q_error
                         << " " << sewing_abs << " " << sewing_rel << "\n";
            }
            forensic << "# max_q_error " << max_q_error << "\n";
            forensic << "# max_sewing_abs " << max_sewing_abs << "\n";
            forensic << "# max_sewing_rel_fro " << max_sewing_rel << "\n";
            forensic_invariants_written = true;
        }
#endif
    }
    else if (PARAM.inp.td_stype == 2)
    {
        this->dmat.dm->cal_DMR_td(td_p->get_phase_hybrid_end(),
                                  TD_info::cart_At_end);
    }
    else
    {
        this->dmat.dm->cal_DMR();
    }
    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "INIT SCF");

    if (bp && totstep == TD_info::estep_shift - 1)
    {
        bp->lcao_init(ucell, this->gd, this->kv, this->orb_);
    }

    // Initialize velocity operator for current calculation
    if (PARAM.inp.td_stype != 1 && TD_info::out_current == 1)
    {
        // initialize the velocity operator
        velocity_mat = new Velocity_op<TR>(&ucell,
                                           &(this->gd),
                                           &this->pv,
                                           this->orb_,
                                           this->two_center_bundle_.overlap_orb.get());
        // calculate velocity operator
        velocity_mat->calculate_grad_term();
        velocity_mat->calculate_vcomm_r();
    }
    int estep_max = (istep == 0 && !PARAM.inp.mdp.md_restart) ? 1 : PARAM.inp.estep_per_md;
    // mohan change md_nstep from 0 to 1, 2026-01-04
    if (PARAM.inp.mdp.md_nstep == 1)
    {
        estep_max = PARAM.inp.estep_per_md + 1;
    }

    // Reset laststep matrix and wfc, if any atom cross the boundary
    // Apply a phase correction to H, S, and psi to keep consistency when atoms cross periodic boundaries
    const size_t len_hs_ik = use_tensor && use_lapack ? PARAM.globalv.nlocal * PARAM.globalv.nlocal : this->pv.nloc;
    module_rt::reset_matrix_boundary(ucell,
                                     this->kv,
                                     &(this->pv),
                                     this->Hk_laststep,
                                     this->Sk_laststep,
                                     this->psi_laststep,
                                     len_hs_ik);

    for (int estep = 0; estep < estep_max; estep++)
    {
        // calculate total time step
        this->totstep++;
        this->print_step();
        // update At
        if (PARAM.inp.td_stype > 0)
        {
            elecstate::H_TDDFT_pw::update_At(this->totstep);
            td_p->cal_cart_At(elecstate::H_TDDFT_pw::At, elecstate::H_TDDFT_pw::At_end);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ax(t)", TD_info::cart_At[0]);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Ay(t)", TD_info::cart_At[1]);
            ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "Cartesian vector potential Az(t)", TD_info::cart_At[2]);
        }

        this->prepare_previous_endpoint_at_midpoint(hamilt_lcao);

        if (estep != 0)
        {
            this->CE.update_all_dis(ucell);
            this->CE.extrapolate_charge(&this->Pgrid,
                                        ucell,
                                        &this->chr,
                                        &this->sf,
                                        GlobalV::ofs_running,
                                        GlobalV::ofs_warning);
            this->exx_nao.before_scf(ucell, this->kv, this->orb_, this->p_chgmix, totstep, PARAM.inp);
            elecstate::init_scf(ucell, this->Pgrid, this->sf.strucFac, this->locpp.numeric, istep, 
			    PARAM.globalv.global_out_dir, PARAM.inp, this->pelec);

            if (totstep <= PARAM.inp.td_tend + 1)
            {
                TD_info::evolve_once = true;
            }
        }
        //----------------------------------------------------------------
        // 2) SCF iterations
        //----------------------------------------------------------------
        // Keep the initial ground-state threshold separate from the threshold
        // used by later RT electronic endpoints.  A file-restarted trajectory
        // has no initial SCF here, so it uses the propagation threshold from
        // its first endpoint.
        const bool initial_ground_state = (istep == 0 && estep == 0
                                           && PARAM.inp.init_wfc != "file");
        this->scf_thr = initial_ground_state || PARAM.inp.td_scf_thr <= 0.0
                            ? PARAM.inp.scf_thr
                            : PARAM.inp.td_scf_thr;
        GlobalV::ofs_running << "RT SCF threshold = " << std::scientific
                             << std::setprecision(16) << this->scf_thr
                             << (initial_ground_state ? " (initial)" : " (propagation)")
                             << std::endl;
        bool conv_esolver = false;
        this->niter = this->maxniter;
        this->diag_ethr = PARAM.inp.pw_diag_thr;
        for (int iter = 1; iter <= this->maxniter; ++iter)
        {
            ModuleIO::write_head_td(GlobalV::ofs_running, istep, totstep, iter, this->basisname);

            // 3) Initialization of SCF iterations
            this->iter_init(ucell, totstep, iter); // From ESolver_KS_LCAO

            // 4) Use Hamiltonian to obtain charge density
            this->hamilt2rho(ucell, totstep, iter, this->diag_ethr); // From ESolver_KS

            // 5) Finish SCF iterations
            this->iter_finish(ucell, totstep, estep, estep_max, iter, conv_esolver);

            // 6) Check convergence
            if (conv_esolver || this->oscillate_esolver)
            {
                this->niter = iter;
                if (this->oscillate_esolver)
                {
                    std::cout << " !! Density oscillation is found, STOP HERE !!" << std::endl;
                }
                break;
            }
        } // end SCF iterations

        //----------------------------------------------------------------
        // 7) after_scf
        //----------------------------------------------------------------
        this->after_scf(ucell, totstep, conv_esolver);
        if (!restart_done && PARAM.inp.mdp.md_restart)
        {
            restart_done = true;
            estep += TD_info::estep_shift % PARAM.inp.estep_per_md;
            if (estep == 0)
            {
                break;
            }
            // mohan add 2026-01-04, change md_nstep!=0 to md_nstep!=1
            if (PARAM.inp.mdp.md_nstep != 1)
            {
                estep -= 1;
            }
        }
    }

    if (PARAM.inp.td_stype != 1 && TD_info::out_current == 1)
    {
        delete velocity_mat;
    }

    ModuleBase::timer::end(this->classname, "runner");
    return;
}

// Output electronic step information
template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::print_step()
{
    std::cout << " -------------------------------------------" << std::endl;
    std::cout << " STEP OF ELECTRON EVOLVE : " << unsigned(totstep)+1 << std::endl;
    std::cout << " -------------------------------------------" << std::endl;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::hamilt2rho_single(UnitCell& ucell,
                                                          const int istep,
                                                          const int iter,
                                                          const double ethr)
{
    const auto& input = PARAM.inp;
    // Update the moving spatial gauge
    if (use_td_moving_gauge)
    {
        auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
        const hamilt::HContainer<TR>* sR_template = hamilt_lcao->getSR();
        this->td_mg_->update_DR(sR_template, &ucell, &this->pv, this->two_center_bundle_.overlap_orb.get());
    }

    if (PARAM.inp.init_wfc == "file")
    {
        if (istep >= TD_info::estep_shift + 1)
        {
            module_rt::Evolve_elec<Device>::solve_psi(
                istep,
                PARAM.inp.nbands,
                PARAM.globalv.nlocal,
                this->kv.get_nks(),
                static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
                this->pv,
                this->psi,
                this->psi_laststep,
                (this->previous_midphase_ready ? this->hk_previous_midphase
                                               : this->Hk_laststep),
                (this->previous_midphase_ready ? this->sk_previous_midphase
                                               : this->Sk_laststep),
                this->pelec->ekb,
                this->pelec->wg,
                input.td_occupation_threshold,
                GlobalV::ofs_running,
                PARAM.inp.propagator,
                use_tensor,
                use_lapack,
                this->td_mg_,
                &ucell,
                this->kv.kvec_d,
                use_td_moving_gauge);
        }
        this->weight_dm_rho(ucell);
    }
    else if (istep >= 1)
    {
        module_rt::Evolve_elec<Device>::solve_psi(
            istep,
            PARAM.inp.nbands,
            PARAM.globalv.nlocal,
            this->kv.get_nks(),
            static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
            this->pv,
            this->psi,
            this->psi_laststep,
            (this->previous_midphase_ready ? this->hk_previous_midphase
                                           : this->Hk_laststep),
            (this->previous_midphase_ready ? this->sk_previous_midphase
                                           : this->Sk_laststep),
            this->pelec->ekb,
            this->pelec->wg,
            input.td_occupation_threshold,
            GlobalV::ofs_running,
            PARAM.inp.propagator,
            use_tensor,
            use_lapack,
            this->td_mg_,
            &ucell,
            this->kv.kvec_d,
            use_td_moving_gauge);
#ifdef __EXX
        // First predictor only: the solve has assembled the right generator,
        // but weight_dm_rho has not replaced the input density yet.
        if (istep == 1 && iter == 1 && !td_kpoint_symmetry_
            && forensic_env_enabled("ABACUS_TD_SYMMETRY_FORENSIC_FULL"))
        {
            auto* forensic_hamilt
                = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);
            write_full_dmk_self_sewing(ucell, this->kv, this->pv,
                                       this->dmat.dm->get_DMK_vector(),
                                       *forensic_hamilt->getHR(), *forensic_hamilt->getSR(),
                                       TD_info::cart_At, TD_info::cart_At_end,
                                       elecstate::H_TDDFT_pw::Et,
                                       this->td_p->get_phase_hybrid(),
                                       this->td_p->get_phase_hybrid_end(),
                                       PARAM.globalv.global_out_dir, "_predictor_input",
                                       this->hr_previous.get(), istep);
        }
#endif
        this->weight_dm_rho(ucell);
    }
    else
    {
        // For the first step, do normal SCF calculation to get initial state
        this->pelec->f_en.eband = 0.0;
        this->pelec->f_en.demet = 0.0;
        if (this->psi != nullptr)
        {
            bool skip_charge = PARAM.inp.calculation == "nscf" ? true : false;
            hsolver::HSolverLCAO<std::complex<double>> hsolver_lcao_obj(&this->pv, PARAM.inp.ks_solver);
            hsolver_lcao_obj.solve(static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt),
                                   this->psi[0],
                                   this->pelec,
                                   *this->dmat.dm,
                                   this->chr,
                                   PARAM.inp.nspin,
                                   skip_charge);

            // The ground-state eigensolver should already produce an
            // S-orthonormal subspace. Apply the same occupied-subspace
            // projector here so the initial density and RT propagation obey
            // the same active-space M=I invariant. Empty columns remain as
            // initialized by the eigensolver and are not evolved later.
            if (!use_tensor)
            {
#ifdef __MPI
                for (int ik = 0; ik < this->kv.get_nks(); ++ik)
                {
                    this->psi->fix_k(ik);
                    this->p_hamilt->updateHk(ik);
                    hamilt::MatrixBlock<std::complex<double>> h_mat;
                    hamilt::MatrixBlock<std::complex<double>> s_mat;
                    static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt)
                        ->matrix(h_mat, s_mat);
                    const int active_bands
                        = module_rt::active_band_count(this->pelec->wg,
                                                       ik,
                                                       PARAM.inp.nbands,
                                                       input.td_occupation_threshold);
                    const std::vector<bool> active_mask
                        = module_rt::active_band_mask(this->pelec->wg,
                                                      ik,
                                                      PARAM.inp.nbands,
                                                      input.td_occupation_threshold);
                    if (active_bands <= 0)
                    {
                        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::hamilt2rho_single",
                                                 "no occupied band is available after initial SCF");
                    }
                    module_rt::norm_psi(&this->pv,
                                        active_bands,
                                        PARAM.globalv.nlocal,
                                        s_mat.p,
                                        this->psi->get_pointer(),
                                        GlobalV::ofs_running,
                                        0,
                                        &active_mask);
                }
                this->weight_dm_rho(ucell);
#endif
            }
        }
    }

    // Symmetrize the charge density only for ground state
    if (istep <= 1)
    {
        Symmetry_rho::symmetrize_rho(PARAM.inp.nspin, this->chr, this->pw_rho, ucell.symm);
    }
#ifdef __EXX
    if (GlobalC::exx_info.info_ri.real_number)
        this->exx_nao.exd->exx_hamilt2rho(*this->pelec, this->pv, iter);
    else
        this->exx_nao.exc->exx_hamilt2rho(*this->pelec, this->pv, iter);
#endif

    // Calculate delta energy
    this->pelec->f_en.deband = this->pelec->cal_delta_eband(ucell);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::iter_finish(UnitCell& ucell,
                                                    const int istep,
                                                    const int estep,
                                                    const int estep_max,
                                                    int& iter,
                                                    bool& conv_esolver)
{
    // Print occupation of each band
    if (iter == 1 && istep <= 2)
    {
        GlobalV::ofs_running << " k-point  State   Occupations" << std::endl;
        GlobalV::ofs_running << std::setiosflags(std::ios::showpoint);
        GlobalV::ofs_running << std::left;
        std::setprecision(6);
        for (int ik = 0; ik < this->kv.get_nks(); ik++)
        {
            for (int ib = 0; ib < PARAM.inp.nbands; ib++)
            {
                GlobalV::ofs_running << " " << std::setw(9) << ik + 1 << std::setw(8) << ib + 1 << std::setw(12)
                                     << this->pelec->wg(ik, ib) << std::endl;
            }
        }
        GlobalV::ofs_running << std::endl;
    }

    ESolver_KS_LCAO<std::complex<double>, TR>::iter_finish(ucell, istep, iter, conv_esolver);

    // Store wave function, Hamiltonian and Overlap matrix, to be used in next time step
    // Store when converged or reach max iteration
    bool force_save = conv_esolver || (iter == this->maxniter);
    this->store_h_s_psi(ucell, istep, iter, force_save);

    // Calculate energy-density matrix for RT-TDDFT
    // The ordinary RT path historically skipped EDM construction at the
    // initial ground-state step.  A field-symmetry run may request force or
    // current at that step, so construct the representative EDMK there too;
    // it will be restored to the full star before those consumers run.
    const int edm_start_step = (PARAM.inp.init_wfc == "file" || PARAM.inp.td_field_symmetry) ? 0 : 1;
    if (conv_esolver && estep == estep_max - 1 && istep >= edm_start_step
        && PARAM.inp.td_edm == 0 && PARAM.inp.td_stype != 2)
    {
        if (use_tensor && use_lapack)
        {
            elecstate::cal_edm_tddft_tensor_lapack<Device>(
                this->pv,
                this->dmat,
                this->kv,
                static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
        }
        else
        {
            elecstate::cal_edm_tddft(this->pv,
                                     this->dmat,
                                     this->kv,
                                     static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt));
        }
        if (td_kpoint_symmetry_ && td_kpoint_symmetry_->enabled())
        {
            td_kpoint_symmetry_->restore_edmk(*this->dmat.dm, this->kv);
        }
    }
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::store_h_s_psi(UnitCell& ucell,
                                                      const int istep,
                                                      const int iter,
                                                      const bool conv_esolver)
{
    const int nbands = PARAM.inp.nbands;
    const int nlocal = PARAM.globalv.nlocal;

    // Store wave function, Hamiltonian and Overlap matrix
    if (conv_esolver)
    {
        if (PARAM.inp.td_stype == 2)
        {
            auto* hamilt_lcao
                = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(
                    this->p_hamilt);
            this->cache_bare_endpoint_matrices(hamilt_lcao);
        }

        if (this->psi_laststep == nullptr)
        {
            this->psi_laststep = new psi::Psi<std::complex<double>>(this->kv.get_nks(),
#ifdef __MPI
                                                                    this->pv.ncol_bands,
                                                                    this->pv.nrow,
#else
                                                                    nbands,
                                                                    nlocal,
#endif
                                                                    this->kv.ngk,
                                                                    true);
        }

        // Length of Hk_laststep and Sk_laststep, nlocal * nlocal for global, nloc for local
        const int len_HS_ik = use_tensor && use_lapack ? nlocal * nlocal : this->pv.nloc;
        const int len_HS_all = this->kv.get_nks() * len_HS_ik;

        // Allocate memory for Hk_laststep, if (use_tensor && use_lapack), should be global
        if (this->Hk_laststep.NumElements() != len_HS_all)
        {
            this->Hk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                           ct_device_type_hs,
                                           ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
            this->Hk_laststep.zero();
        }

        // Allocate memory for Sk_laststep, if (use_tensor && use_lapack), should be global
        if (this->Sk_laststep.NumElements() != len_HS_all)
        {
            this->Sk_laststep = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                                           ct_device_type_hs,
                                           ct::TensorShape({this->kv.get_nks(), len_HS_ik}));
            this->Sk_laststep.zero();
        }

        // Put information into psi_laststep, Hk_laststep and Sk_laststep
        for (int ik = 0; ik < this->kv.get_nks(); ++ik)
        {
            this->psi->fix_k(ik);
            this->psi_laststep->fix_k(ik);

            // Copy data from psi to psi_laststep at k-point ik
            const int len_psi_ik = this->psi->get_nbands() * this->psi->get_nbasis();
            for (int index = 0; index < len_psi_ik; ++index)
            {
                psi_laststep[0].get_pointer()[index] = this->psi[0].get_pointer()[index];
            }

            // Get H and S matrices at k-point ik
            this->p_hamilt->updateHk(ik);
            hamilt::MatrixBlock<std::complex<double>> h_mat;
            hamilt::MatrixBlock<std::complex<double>> s_mat;
            static_cast<hamilt::Hamilt<std::complex<double>>*>(this->p_hamilt)->matrix(h_mat, s_mat);

            // Store H and S matrices to Hk_laststep and Sk_laststep
            if (use_tensor && use_lapack)
            {
#ifdef __MPI
                int myid = 0;
                int num_procs = 1;
                MPI_Comm_rank(MPI_COMM_WORLD, &myid);
                MPI_Comm_size(MPI_COMM_WORLD, &num_procs);

                std::complex<double>* h_ptr = nullptr;
                std::complex<double>* s_ptr = nullptr;

                // Define containers for gathered data (only needed for multi-process)
                module_rt::Matrix_g<std::complex<double>> h_mat_g;
                module_rt::Matrix_g<std::complex<double>> s_mat_g;

                if (num_procs == 1)
                {
                    // Single process: directly point to local data without gather
                    h_ptr = h_mat.p;
                    s_ptr = s_mat.p;
                }
                else
                {
                    // Multiple processes: gather data to the root process (myid == 0) and point to the gathered data
                    module_rt::gatherMatrix(myid, 0, h_mat, h_mat_g);
                    module_rt::gatherMatrix(myid, 0, s_mat, s_mat_g);
                    if (myid == 0)
                    {
                        h_ptr = h_mat_g.p.get();
                        s_ptr = s_mat_g.p.get();
                    }
                }

                // Only the root process (myid == 0) performs the copy
                if (myid == 0 && h_ptr != nullptr && s_ptr != nullptr)
                {
                    BlasConnector::copy(len_HS_ik,
                                        h_ptr,
                                        1,
                                        this->Hk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                        1);
                    BlasConnector::copy(len_HS_ik,
                                        s_ptr,
                                        1,
                                        this->Sk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                        1);
                }
#endif
            }
            else
            {
                BlasConnector::copy(len_HS_ik,
                                    h_mat.p,
                                    1,
                                    this->Hk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                    1);
                BlasConnector::copy(len_HS_ik,
                                    s_mat.p,
                                    1,
                                    this->Sk_laststep.template data<std::complex<double>>() + ik * len_HS_ik,
                                    1);
            } // end use_tensor
        } // end ik
    } // conv_esolver
}

template <typename TR, typename Device>
bool ESolver_KS_LCAO_TDDFT<TR, Device>::same_hcontainer_structure(
    const hamilt::HContainer<TR>* lhs,
    const hamilt::HContainer<TR>* rhs) const
{
    if (lhs == nullptr || rhs == nullptr
        || lhs->size_atom_pairs() != rhs->size_atom_pairs())
    {
        return false;
    }

    for (std::size_t iap = 0; iap < lhs->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<TR>& lhs_pair = lhs->get_atom_pair(iap);
        const hamilt::AtomPair<TR>& rhs_pair = rhs->get_atom_pair(iap);
        if (lhs_pair.get_atom_i() != rhs_pair.get_atom_i()
            || lhs_pair.get_atom_j() != rhs_pair.get_atom_j()
            || lhs_pair.get_R_size() != rhs_pair.get_R_size()
            || lhs_pair.get_size() != rhs_pair.get_size())
        {
            return false;
        }
        for (std::size_t ir = 0; ir < lhs_pair.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> lhs_r = lhs_pair.get_R_index(ir);
            const ModuleBase::Vector3<int> rhs_r = rhs_pair.get_R_index(ir);
            if (lhs_r.x != rhs_r.x || lhs_r.y != rhs_r.y
                || lhs_r.z != rhs_r.z)
            {
                return false;
            }
        }
    }
    return true;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::cache_bare_endpoint_matrices(
    hamilt::HamiltLCAO<std::complex<double>, TR>* hamilt_lcao)
{
    if (hamilt_lcao == nullptr)
    {
        return;
    }

    hamilt::HContainer<TR>* current_hr = hamilt_lcao->getHR();
    const hamilt::HContainer<TR>* current_sr = hamilt_lcao->getSR();
    if (current_hr == nullptr || current_sr == nullptr)
    {
        return;
    }

    const bool reuse = this->same_hcontainer_structure(this->hr_previous.get(),
                                                       current_hr)
                       && this->same_hcontainer_structure(
                           this->sr_previous.get(),
                           current_sr);
    if (!reuse)
    {
        this->hr_previous.reset(new hamilt::HContainer<TR>(*current_hr));
        this->sr_previous.reset(new hamilt::HContainer<TR>(*current_sr));
    }

    // HContainer's copy operation is used only to reproduce its distributed
    // structure. Clearing before add() makes the value-copy semantics
    // irrelevant and lets the same allocation be reused on every later step.
    this->hr_previous->set_zero();
    this->sr_previous->set_zero();
    this->hr_previous->add(*current_hr);
    this->sr_previous->add(*current_sr);
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::prepare_previous_endpoint_at_midpoint(
    hamilt::HamiltLCAO<std::complex<double>, TR>* hamilt_lcao)
{
    this->previous_midphase_ready = false;
    if (PARAM.inp.td_stype != 2 || hamilt_lcao == nullptr
        || this->hr_previous == nullptr || this->sr_previous == nullptr)
    {
        return;
    }

    const int nks = this->kv.get_nks();
    const int nlocal = PARAM.globalv.nlocal;
    const int local_matrix_size = this->pv.nloc;
    const int stored_matrix_size
        = use_tensor && use_lapack ? nlocal * nlocal : local_matrix_size;
    const int stored_total_size = nks * stored_matrix_size;

    if (this->hk_previous_midphase.NumElements() != stored_total_size)
    {
        this->hk_previous_midphase
            = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                         ct_device_type_hs,
                         ct::TensorShape({nks, stored_matrix_size}));
        this->hk_previous_midphase.zero();
    }
    if (this->sk_previous_midphase.NumElements() != stored_total_size)
    {
        this->sk_previous_midphase
            = ct::Tensor(ct::DataType::DT_COMPLEX_DOUBLE,
                         ct_device_type_hs,
                         ct::TensorShape({nks, stored_matrix_size}));
        this->sk_previous_midphase.zero();
    }

    const bool column_major
        = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(PARAM.inp.ks_solver);
    const int local_leading_dimension
        = column_major ? this->pv.get_row_size() : this->pv.get_col_size();
    const int matrix_layout = column_major ? 1 : 0;
    const auto& midpoint_phase = this->td_p->get_phase_hybrid();
    std::vector<std::complex<double>> local_h(local_matrix_size,
                                               {0.0, 0.0});
    std::vector<std::complex<double>> local_s(local_matrix_size,
                                               {0.0, 0.0});

#ifdef __MPI
    std::vector<std::complex<double>> global_h;
    std::vector<std::complex<double>> global_s;
    int global_descriptor[9] = {};
    int rank = 0;
    if (use_tensor && use_lapack)
    {
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        global_h.resize(stored_matrix_size);
        global_s.resize(stored_matrix_size);
        global_descriptor[0] = 1;
        global_descriptor[1] = this->pv.desc[1];
        global_descriptor[2] = nlocal;
        global_descriptor[3] = nlocal;
        global_descriptor[4] = nlocal;
        global_descriptor[5] = nlocal;
        global_descriptor[6] = 0;
        global_descriptor[7] = 0;
        global_descriptor[8] = nlocal;
    }
#endif

    for (int ik = 0; ik < nks; ++ik)
    {
        std::fill(local_h.begin(), local_h.end(),
                  std::complex<double>(0.0, 0.0));
        std::fill(local_s.begin(), local_s.end(),
                  std::complex<double>(0.0, 0.0));
        module_rt::folding_HR_td(*this->hr_previous,
                                 local_h.data(),
                                 this->kv.kvec_d[ik],
                                 TD_info::cart_At,
                                 midpoint_phase,
                                 local_leading_dimension,
                                 matrix_layout);
        module_rt::folding_HR_td(*this->sr_previous,
                                 local_s.data(),
                                 this->kv.kvec_d[ik],
                                 TD_info::cart_At,
                                 midpoint_phase,
                                 local_leading_dimension,
                                 matrix_layout);

        std::complex<double>* stored_h
            = this->hk_previous_midphase.template data<std::complex<double>>()
              + ik * stored_matrix_size;
        std::complex<double>* stored_s
            = this->sk_previous_midphase.template data<std::complex<double>>()
              + ik * stored_matrix_size;

        if (use_tensor && use_lapack)
        {
#ifdef __MPI
            Cpxgemr2d(nlocal,
                      nlocal,
                      local_h.data(),
                      1,
                      1,
                      this->pv.desc,
                      global_h.data(),
                      1,
                      1,
                      global_descriptor,
                      this->pv.desc[1]);
            Cpxgemr2d(nlocal,
                      nlocal,
                      local_s.data(),
                      1,
                      1,
                      this->pv.desc,
                      global_s.data(),
                      1,
                      1,
                      global_descriptor,
                      this->pv.desc[1]);
            if (rank == 0)
            {
                BlasConnector::copy(stored_matrix_size,
                                    global_h.data(),
                                    1,
                                    stored_h,
                                    1);
                BlasConnector::copy(stored_matrix_size,
                                    global_s.data(),
                                    1,
                                    stored_s,
                                    1);
            }
#else
            BlasConnector::copy(stored_matrix_size,
                                local_h.data(),
                                1,
                                stored_h,
                                1);
            BlasConnector::copy(stored_matrix_size,
                                local_s.data(),
                                1,
                                stored_s,
                                1);
#endif
        }
        else
        {
            BlasConnector::copy(stored_matrix_size,
                                local_h.data(),
                                1,
                                stored_h,
                                1);
            BlasConnector::copy(stored_matrix_size,
                                local_s.data(),
                                1,
                                stored_s,
                                1);
        }
    }

    this->previous_midphase_ready = true;
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::after_scf(UnitCell& ucell, const int istep, const bool conv_esolver)
{
    ModuleBase::TITLE("ESolver_LCAO_TDDFT", "after_scf");
    ModuleBase::timer::start(this->classname, "after_scf");

    ESolver_KS_LCAO<std::complex<double>, TR>::after_scf(ucell, istep, conv_esolver);

    // Output energy for sub-loop (electronic step)
    std::cout << " Potential (Ry): " << std::setprecision(15) << this->pelec->f_en.etot << std::endl;

    // Output dipole, current, etc.
    auto* hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, TR>*>(this->p_hamilt);

    if (PARAM.inp.out_td_projection_data)
    {
        if (PARAM.inp.nspin != 1)
        {
            ModuleBase::WARNING_QUIT("ESolver_LCAO_TDDFT::after_scf",
                                     "out_td_projection_data currently supports nspin=1 only");
        }

        if (istep == 0)
        {
            const double reference_tolerance = 1.0e-12;
            if (TD_info::cart_At_end.norm() > reference_tolerance
                || elecstate::H_TDDFT_pw::Et.norm() > reference_tolerance)
            {
                ModuleBase::WARNING_QUIT(
                    "ESolver_LCAO_TDDFT::after_scf",
                    "TD projection reference at electronic step 0 is not a zero-A, zero-E ground state");
            }

            hamilt::HContainer<std::complex<double>> full_hR(&this->pv);
            ModuleIO::sum_HR(ucell,
                             this->pv,
                             this->kv,
                             hamilt_lcao->getHR(),
                             &full_hR,
                             this->exx_nao);
            std::vector<hamilt::HContainer<std::complex<double>>*> full_hR_vec
                = {&full_hR};
            ModuleIO::write_matrix_r("td_projection_ref_h",
                                     "Complete zero-field reference H(R)",
                                     full_hR_vec,
                                     &ucell,
                                     17,
                                     this->pv,
                                     false,
                                     ucell.get_iat2iwt(),
                                     ucell.nat,
                                     0);

            std::vector<hamilt::HContainer<TR>*> sR_vec
                = {const_cast<hamilt::HContainer<TR>*>(hamilt_lcao->getSR())};
            ModuleIO::write_matrix_r("td_projection_ref_s",
                                     "Zero-field reference S(R)",
                                     sR_vec,
                                     &ucell,
                                     17,
                                     this->pv,
                                     false,
                                     ucell.get_iat2iwt(),
                                     ucell.nat,
                                     0);
        }

        const bool in_snapshot_window
            = istep >= PARAM.inp.out_td_projection_start
              && (PARAM.inp.out_td_projection_end < 0
                  || istep <= PARAM.inp.out_td_projection_end);
        const bool at_snapshot_frequency
            = (istep - PARAM.inp.out_td_projection_start)
                  % PARAM.inp.out_td_projection_freq
              == 0;
        if (in_snapshot_window && at_snapshot_frequency)
        {
            ModuleIO::write_wfc_nao(2,
                                    false,
                                    this->psi[0],
                                    this->pelec->ekb,
                                    this->pelec->wg,
                                    this->kv.kvec_c,
                                    this->kv.ik2iktot,
                                    this->kv.get_nkstot(),
                                    this->pv,
                                    PARAM.inp.nspin,
                                    istep);

            if (GlobalV::MY_RANK == 0)
            {
                const std::string metadata_file
                    = PARAM.globalv.global_out_dir + "td_projection_snapshots.dat";
                std::ofstream metadata;
                metadata.open(metadata_file,
                              istep == PARAM.inp.out_td_projection_start
                                  ? std::ios::out
                                  : std::ios::app);
                if (istep == PARAM.inp.out_td_projection_start)
                {
                    metadata << "# step time_fs Aend_x_au Aend_y_au Aend_z_au "
                                "Eend_x_Ry_per_bohr Eend_y_Ry_per_bohr Eend_z_Ry_per_bohr "
                                "occupation_threshold\n";
                }
                metadata << std::scientific << std::setprecision(17)
                         << istep << " " << istep * PARAM.inp.td_dt << " "
                         << TD_info::cart_At_end[0] << " "
                         << TD_info::cart_At_end[1] << " "
                         << TD_info::cart_At_end[2] << " "
                         << elecstate::H_TDDFT_pw::Et[0] << " "
                         << elecstate::H_TDDFT_pw::Et[1] << " "
                         << elecstate::H_TDDFT_pw::Et[2] << " "
                         << PARAM.inp.td_occupation_threshold << "\n";
            }
        }
    }

    // Refresh the full-BZ DMK immediately before current output.  The current
    // consumer builds its own complex DMR from DMK_full, so rebuilding the
    // density DMR here would be redundant.  weight_dm_rho() remains the owner
    // of the density DMR used to construct rho during the SCF cycle.
    if (TD_info::out_current == 1 && td_kpoint_symmetry_ && td_kpoint_symmetry_->enabled())
    {
        td_kpoint_symmetry_->restore_dmk(*this->dmat.dm,
                                        ucell,
                                        this->kv,
                                        TD_info::cart_At_end);

#ifdef __EXX
        static bool forensic_after_scf_written = false;
        const char* forensic_mode = std::getenv("ABACUS_TD_SYMMETRY_FORENSIC");
        if (!forensic_after_scf_written && forensic_mode != nullptr
            && std::string(forensic_mode) == "DMK"
            && TD_info::cart_At_end.norm() > 1.0e-14)
        {
            const double f = ucell.lat0 / ModuleBase::TWO_PI;
            ModuleSymmetry::TCdouble Ad;
            Ad.x = f * (TD_info::cart_At_end.x * ucell.latvec.e11
                        + TD_info::cart_At_end.y * ucell.latvec.e12
                        + TD_info::cart_At_end.z * ucell.latvec.e13);
            Ad.y = f * (TD_info::cart_At_end.x * ucell.latvec.e21
                        + TD_info::cart_At_end.y * ucell.latvec.e22
                        + TD_info::cart_At_end.z * ucell.latvec.e23);
            Ad.z = f * (TD_info::cart_At_end.x * ucell.latvec.e31
                        + TD_info::cart_At_end.y * ucell.latvec.e32
                        + TD_info::cart_At_end.z * ucell.latvec.e33);
            const auto& phases = td_p->get_phase_hybrid_end();
            double phase_max = 0.0;
            for (const auto& entry : phases)
            {
                const auto& R = entry.first;
                const double arg = ModuleBase::TWO_PI
                                   * (Ad.x * R.x + Ad.y * R.y + Ad.z * R.z);
                phase_max = std::max(phase_max,
                                     std::abs(std::complex<double>(std::cos(arg), std::sin(arg))
                                              - entry.second));
            }

            const int nlocal = PARAM.globalv.nlocal;
            const std::size_t nloc = static_cast<std::size_t>(this->pv.get_local_size());
            const char transpose = 'T';
            const char n = 'N';
            const std::complex<double> one(1.0, 0.0);
            const std::complex<double> zero(0.0, 0.0);
            const int i1 = 1;
            double q_max = 0.0;
            double sewing_abs_max = 0.0;
            double sewing_rel_max = 0.0;
            double sewing_k_abs_max = 0.0;
            double sewing_k_rel_max = 0.0;
            double sewing_half_abs_max = 0.0;
            double sewing_half_rel_max = 0.0;
            double sewing_minus_abs_max = 0.0;
            double sewing_minus_rel_max = 0.0;
            double sewing_fullk_abs_max = 0.0;
            double sewing_fullk_rel_max = 0.0;
            double sHG_dual_abs_max = 0.0;
            double sHG_dual_rel_max = 0.0;
            std::ofstream out(PARAM.globalv.global_out_dir
                              + "td_symmetry_forensic_invariants.dat");
            out << std::scientific << std::setprecision(17);
            out << "# output_step " << istep + 1 << "\n";
            out << "# A_cart_end " << TD_info::cart_At_end.x << " "
                << TD_info::cart_At_end.y << " " << TD_info::cart_At_end.z << "\n";
            out << "# A_direct_end " << Ad.x << " " << Ad.y << " " << Ad.z << "\n";
            out << "# max_phase_error " << phase_max << "\n";
            out << "# overlap operator sewing uses M^T S_rep M^*\n";
            out << "# M is S_0^* in the transposed DMK convention\n";
            out << "# sHG dual gate: exp(-i A.t_g) M(k_rep+A) == D_A^dagger M(k_rep) D_A\n";
            out << "# ik_full rep isym q_error sewing_q_abs sewing_q_rel sewing_half_abs sewing_half_rel sewing_krep_abs sewing_krep_rel sewing_minus_abs sewing_minus_rel sewing_kfull_abs sewing_kfull_rel sHG_dual_abs sHG_dual_rel\n";

            for (int ik = 0; ik < this->kv.get_nkstot_full(); ++ik)
            {
                const int rep = this->kv.ibz_index[ik];
                const int isym = this->kv.kstar_operation[ik];
                ModuleSymmetry::TCdouble q(this->kv.kvec_d_full[ik].x + Ad.x,
                                           this->kv.kvec_d_full[ik].y + Ad.y,
                                           this->kv.kvec_d_full[ik].z + Ad.z);
                ModuleSymmetry::TCdouble qr(this->kv.kvec_d[rep].x + Ad.x,
                                            this->kv.kvec_d[rep].y + Ad.y,
                                            this->kv.kvec_d[rep].z + Ad.z);
                ModuleSymmetry::TCdouble dq = q * ucell.symm.kgmatrix[isym] - qr;
                dq.x -= std::round(dq.x);
                dq.y -= std::round(dq.y);
                dq.z -= std::round(dq.z);
                const double qerr = dq.norm();
                q_max = std::max(q_max, qerr);

                std::vector<std::complex<double>> sk(nloc, 0.0);
                std::vector<std::complex<double>> srk(nloc, 0.0);
                std::vector<std::complex<double>> tmp(nloc, 0.0);
                std::vector<std::complex<double>> pred(nloc, 0.0);
                std::vector<std::complex<double>> sewing_conj(nloc, 0.0);
                module_rt::folding_HR_td(*hamilt_lcao->getSR(), sk.data(),
                                         this->kv.kvec_d_full[ik], TD_info::cart_At_end,
                                         phases, this->pv.get_row_size(), 1);
                module_rt::folding_HR_td(*hamilt_lcao->getSR(), srk.data(),
                                         this->kv.kvec_d[rep], TD_info::cart_At_end,
                                         phases, this->pv.get_row_size(), 1);
                const auto sewing_error = [&](const ModuleSymmetry::TCdouble& arg)
                    -> std::pair<double, double>
                {
                    const auto M = td_kpoint_symmetry_->symmetry_rotation().contruct_2d_rot_mat_ao(
                        ucell.symm, ucell.atoms, ucell.st, arg, isym, this->pv);
                    for (std::size_t i = 0; i < nloc; ++i)
                    {
                        sewing_conj[i] = std::conj(M[i]);
                    }
                    std::fill(tmp.begin(), tmp.end(), std::complex<double>(0.0, 0.0));
                    std::fill(pred.begin(), pred.end(), std::complex<double>(0.0, 0.0));
                    ScalapackConnector::gemm(transpose, n, nlocal, nlocal, nlocal, one,
                                             M.data(), i1, i1, this->pv.desc,
                                             srk.data(), i1, i1, this->pv.desc,
                                             zero, tmp.data(), i1, i1, this->pv.desc);
                    ScalapackConnector::gemm(n, n, nlocal, nlocal, nlocal, one,
                                             tmp.data(), i1, i1, this->pv.desc,
                                             sewing_conj.data(), i1, i1, this->pv.desc,
                                             zero, pred.data(), i1, i1, this->pv.desc);
                    double absmax = 0.0;
                    double d2 = 0.0;
                    double r2 = 0.0;
                    for (std::size_t i = 0; i < nloc; ++i)
                    {
                        absmax = std::max(absmax, std::abs(pred[i] - sk[i]));
                        d2 += std::norm(pred[i] - sk[i]);
                        r2 += std::norm(sk[i]);
                    }
                    return {absmax, std::sqrt(d2) / std::max(std::sqrt(r2), 1.0e-30)};
                };
                const auto error_q = sewing_error(qr);
                const auto ordinary_sewing
                    = td_kpoint_symmetry_->symmetry_rotation().contruct_2d_rot_mat_ao(
                        ucell.symm, ucell.atoms, ucell.st, this->kv.kvec_d[rep], isym, this->pv);
                const auto shifted_sewing
                    = td_kpoint_symmetry_->symmetry_rotation().contruct_2d_rot_mat_ao(
                        ucell.symm, ucell.atoms, ucell.st, qr, isym, this->pv);
                const auto ao_phase = forensic_ao_gauge_phase(ucell, Ad);
                const auto sandwich_sewing
                    = forensic_conjugate_by_inverse_ao_phase(ordinary_sewing, ao_phase, this->pv);
                const auto& translation = ucell.symm.gtrans[isym];
                const double translation_arg = ModuleBase::TWO_PI
                                               * (Ad.x * translation.x
                                                  + Ad.y * translation.y
                                                  + Ad.z * translation.z);
                const std::complex<double> translation_phase(std::cos(translation_arg),
                                                             -std::sin(translation_arg));
                std::vector<std::complex<double>> shifted_with_translation = shifted_sewing;
                for (auto& value : shifted_with_translation)
                {
                    value *= translation_phase;
                }
                const auto dual_error
                    = forensic_matrix_error(shifted_with_translation, sandwich_sewing);
                sHG_dual_abs_max = std::max(sHG_dual_abs_max, dual_error.first);
                sHG_dual_rel_max = std::max(sHG_dual_rel_max, dual_error.second);
                ModuleSymmetry::TCdouble half_rep(this->kv.kvec_d[rep].x + 0.5 * Ad.x,
                                                  this->kv.kvec_d[rep].y + 0.5 * Ad.y,
                                                  this->kv.kvec_d[rep].z + 0.5 * Ad.z);
                const ModuleSymmetry::TCdouble k_rep = this->kv.kvec_d[rep];
                const ModuleSymmetry::TCdouble k_full = this->kv.kvec_d_full[ik];
                const auto error_half = sewing_error(half_rep);
                const auto error_krep = sewing_error(k_rep);
                const ModuleSymmetry::TCdouble minus_rep(this->kv.kvec_d[rep].x - Ad.x,
                                                         this->kv.kvec_d[rep].y - Ad.y,
                                                         this->kv.kvec_d[rep].z - Ad.z);
                const auto error_minus = sewing_error(minus_rep);
                const auto error_kfull = sewing_error(k_full);
                sewing_abs_max = std::max(sewing_abs_max, error_q.first);
                sewing_rel_max = std::max(sewing_rel_max, error_q.second);
                sewing_k_abs_max = std::max(sewing_k_abs_max, error_krep.first);
                sewing_k_rel_max = std::max(sewing_k_rel_max, error_krep.second);
                sewing_half_abs_max = std::max(sewing_half_abs_max, error_half.first);
                sewing_half_rel_max = std::max(sewing_half_rel_max, error_half.second);
                sewing_minus_abs_max = std::max(sewing_minus_abs_max, error_minus.first);
                sewing_minus_rel_max = std::max(sewing_minus_rel_max, error_minus.second);
                sewing_fullk_abs_max = std::max(sewing_fullk_abs_max, error_kfull.first);
                sewing_fullk_rel_max = std::max(sewing_fullk_rel_max, error_kfull.second);
                out << ik << " " << rep << " " << isym << " " << qerr << " "
                    << error_q.first << " " << error_q.second << " "
                    << error_half.first << " " << error_half.second << " "
                    << error_krep.first << " " << error_krep.second << " "
                    << error_minus.first << " " << error_minus.second << " "
                    << error_kfull.first << " " << error_kfull.second << " "
                    << dual_error.first << " " << dual_error.second << "\n";
            }
            out << "# max_q_error " << q_max << "\n";
            out << "# max_sewing_q_abs " << sewing_abs_max << "\n";
            out << "# max_sewing_q_rel_fro " << sewing_rel_max << "\n";
            out << "# max_sewing_krep_abs " << sewing_k_abs_max << "\n";
            out << "# max_sewing_krep_rel_fro " << sewing_k_rel_max << "\n";
            out << "# max_sewing_half_abs " << sewing_half_abs_max << "\n";
            out << "# max_sewing_half_rel_fro " << sewing_half_rel_max << "\n";
            out << "# max_sewing_minus_abs " << sewing_minus_abs_max << "\n";
            out << "# max_sewing_minus_rel_fro " << sewing_minus_rel_max << "\n";
            out << "# max_sewing_kfull_abs " << sewing_fullk_abs_max << "\n";
            out << "# max_sewing_kfull_rel_fro " << sewing_fullk_rel_max << "\n";
            out << "# max_sHG_dual_abs " << sHG_dual_abs_max << "\n";
            out << "# max_sHG_dual_rel_fro " << sHG_dual_rel_max << "\n";
            forensic_after_scf_written = true;
        }
#endif
    }

#ifdef __EXX
    static int forensic_full_dmk_last_step = -1;
    if (forensic_full_dmk_last_step != istep && istep < 2 && !td_kpoint_symmetry_
        && forensic_env_enabled("ABACUS_TD_SYMMETRY_FORENSIC_FULL")
        )
    {
        write_full_dmk_self_sewing(ucell,
                                   this->kv,
                                   this->pv,
                                   this->dmat.dm->get_DMK_vector(),
                                   *hamilt_lcao->getHR(),
                                   *hamilt_lcao->getSR(),
                                   TD_info::cart_At,
                                   TD_info::cart_At_end,
                                   elecstate::H_TDDFT_pw::Et,
                                   td_p->get_phase_hybrid(),
                                   td_p->get_phase_hybrid_end(),
                                   PARAM.globalv.global_out_dir,
                                   "",
                                   static_cast<const hamilt::HContainer<TR>*>(nullptr),
                                   istep);
        forensic_full_dmk_last_step = istep;
    }
#endif

    ModuleIO::ctrl_output_td<TR>(ucell,
                                 this->chr.rho_save,
                                 this->chr.rhopw,
                                 istep,
                                 this->psi,
                                 this->pelec,
                                 this->kv,
                                 this->two_center_bundle_.overlap_orb.get(),
                                 &this->pv,
                                 this->orb_,
                                 this->velocity_mat,
                                 this->gd,
                                 hamilt_lcao,
                                 this->RA,
                                  this->td_p,
                                  this->exx_nao,
                                  this->dmat.dm);

    if (bp)
    {
        //std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Berry phase calculation");
        // additional step before calling macroscopic_polarization
        bp->Macroscopic_polarization(ucell, this->pw_wfc->npwk_max, this->psi, this->pw_rho, this->pw_wfc, this->kv);
        //std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Berry phase calculation");
    }

    ModuleBase::timer::end(this->classname, "after_scf");
}

template <typename TR, typename Device>
void ESolver_KS_LCAO_TDDFT<TR, Device>::weight_dm_rho(const UnitCell& ucell)
{
    if (PARAM.inp.ocp == 1)
    {
        elecstate::fixed_weights(PARAM.inp.ocp_kb,
                                 PARAM.inp.nbands,
                                 PARAM.inp.nelec,
                                 this->pelec->klist,
                                 this->pelec->wg,
                                 this->pelec->skip_weights);
    }

    // Calculate Eband energy
    elecstate::calEBand(this->pelec->ekb, this->pelec->wg, this->pelec->f_en);

    elecstate::cal_dm_psi(this->dmat.dm->get_paraV_pointer(), this->pelec->wg, this->psi[0], *this->dmat.dm);
    if (td_kpoint_symmetry_ && td_kpoint_symmetry_->enabled())
    {
        td_kpoint_symmetry_->restore_dmr(*this->dmat.dm, ucell, this->kv);
    }
    else if (PARAM.inp.td_stype == 2)
    {
        this->dmat.dm->cal_DMR_td(td_p->get_phase_hybrid_end(),
                                  TD_info::cart_At_end);
    }
    else
    {
        this->dmat.dm->cal_DMR();
    }

    static bool forensic_density_dmr_written = false;
    const char* forensic_mode = std::getenv("ABACUS_TD_SYMMETRY_FORENSIC");
    if (!forensic_density_dmr_written && forensic_mode != nullptr
        && std::string(forensic_mode) == "DMR"
        && TD_info::cart_At_end.norm() > 1.0e-14)
    {
        if (GlobalV::NPROC != 1)
        {
            ModuleBase::WARNING_QUIT("ESolver_KS_LCAO_TDDFT::weight_dm_rho",
                                     "density DMR forensic output currently requires one MPI process");
        }
        const int output_step = td_p != nullptr ? td_p->get_istep() + 1 : 0;
        write_forensic_density_dmr(this->dmat.dm->get_DMR_pointer(1),
                                   output_step,
                                   TD_info::cart_At_end,
                                   PARAM.globalv.global_out_dir);
        forensic_density_dmr_written = true;
    }

    // get the real-space charge density, mohan add 2025-10-24
    LCAO_domain::dm2rho(this->dmat.dm->get_DMR_vector(), PARAM.inp.nspin, &this->chr);
}

template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_CPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class ESolver_KS_LCAO_TDDFT<double, base_device::DEVICE_GPU>;
template class ESolver_KS_LCAO_TDDFT<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace ModuleESolver
