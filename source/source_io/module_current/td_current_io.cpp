#include "td_current_io.h"
#include "accepted_current_density.h"

#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/libm/libm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_threading.h"
#include "source_base/vector3.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_estate/module_pot/h_tddft_pw.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/lcao_domain.h"
#include <cmath>
#include <stdexcept>

#ifdef __LCAO
namespace
{
void write_standard_current_values(const int step, const double volume,
                                  const ModuleBase::Vector3<double>& current)
{
    if (GlobalV::MY_RANK == 0)
    {
        const std::string filename = PARAM.globalv.global_out_dir + "current_tot.txt";
        std::ofstream output(filename, std::ios::app);
        output << std::setprecision(16) << std::scientific;
        output << step + 1 << " " << current.x / volume << " " << current.y / volume << " " << current.z / volume
               << std::endl;
    }
}
}

template <typename TR>
void ModuleIO::write_current_accepted(const UnitCell& cell, const int electronic_step,
    const ModuleRT::UnitaryFullState& state, const ModuleRT::UnitaryStateIdentity& expected,
    const ModuleBase::matrix& weights, const K_Vectors& grid, const int channels,
    const Parallel_Orbitals& layout, const Velocity_op<TR>& current, Record_adj& adjacency,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase,
    AcceptedCurrentDensity& cache)
{
    std::vector<const hamilt::HContainer<std::complex<double>>*> operators;
    for (int direction = 0; direction < 3; ++direction)
    {
        operators.push_back(current.get_current_term_pointer(direction));
    }
    int invalid = operators[0] == nullptr || electronic_step != expected.electronic_step
        || !std::isfinite(cell.omega) || cell.omega <= 0.0;
#ifdef __MPI
    int collective_invalid = 0;
    Parallel_Reduce::reduce_comm(&invalid, &collective_invalid, 1, MPI_MAX, layout.comm());
    invalid = collective_invalid;
#endif
    if (invalid) { throw std::invalid_argument("Invalid accepted standard-current operator/step/volume"); }
    // Preserve the legacy consumer's exact sparse support. Velocity operators
    // can contain a larger neighbor set than Record_adj; those extra blocks
    // were not contracted by write_current_with_weights.
    hamilt::HContainer<std::complex<double>> shape(&layout);
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        for (int neighbor = 0; neighbor < adjacency.na_each[atom]; ++neighbor)
        {
            const auto info = adjacency.get_info(atom, neighbor);
            const int other = cell.itia2iat(info[3], info[4]);
            if (layout.is_invalid_atom_pair(atom, other)) { continue; }
            const ModuleBase::Vector3<int> r(info[0], info[1], info[2]);
            hamilt::AtomPair<std::complex<double>> pair(atom, other, r, &layout);
            shape.insert_pair(pair);
        }
    }
    shape.allocate(nullptr, true);
    const auto density = cache.prepare(state, expected, weights, grid, channels, layout, shape, cell, phase);
    const auto local = contract_standard_current_density(density, operators, channels, layout);
    double total[3] = {local.x, local.y, local.z};
    Parallel_Reduce::reduce_all(total, 3);
    const ModuleBase::Vector3<double> result(total[0], total[1], total[2]);
    write_standard_current_values(electronic_step, cell.omega, result);
}

template <typename TR>
void ModuleIO::write_current(const UnitCell& ucell,
                             const int istep,
                             const psi::Psi<std::complex<double>>* psi,
                             const elecstate::ElecState* pelec,
                             const K_Vectors& kv,
                             const TwoCenterIntegrator* intor,
                             const Parallel_Orbitals* pv,
                             const LCAO_Orbitals& orb,
                             const Velocity_op<TR>* cal_current,
                             TD_info* td_p,
                             Record_adj& ra)
{
    const bool legacy_spin_behavior = false;
    write_current_with_weights<TR>(ucell, istep, psi, pelec->wg, kv, intor, pv, orb,
                                   cal_current, td_p, ra, legacy_spin_behavior);
}

template <typename TR>
void ModuleIO::write_current_with_weights(const UnitCell& ucell, const int istep,
    const psi::Psi<std::complex<double>>* psi, const ModuleBase::matrix& weights,
    const K_Vectors& kv, const TwoCenterIntegrator* intor, const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb, const Velocity_op<TR>* cal_current, TD_info* td_p,
    Record_adj& ra, const bool sum_spin_channels)
{

    ModuleBase::TITLE("ModuleIO", "write_current_with_weights");
    ModuleBase::timer::start("ModuleIO", "write_current_with_weights");
    std::vector<hamilt::HContainer<std::complex<double>>*> current_term = {nullptr, nullptr, nullptr};
    if (PARAM.inp.td_stype != 1)
    {
        for (int dir = 0; dir < 3; dir++)
        {
            current_term[dir] = cal_current->get_current_term_pointer(dir);
        }
    }
    else
    {
        if (TD_info::td_vel_op == nullptr)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_current", "velocity gauge infos is null!");
        }
        for (int dir = 0; dir < 3; dir++)
        {
            current_term[dir] = TD_info::td_vel_op->get_current_term_pointer(dir);
        }
    }
    double omega = ucell.omega;
    // construct a DensityMatrix object
    // Since the function dm_from_psi do not suport DMR in complex type, I replace it with two DMR in double type. Should
    // be refactored in the future.
    const int nspin0 = PARAM.inp.nspin;
    const int nspin_dm = std::map<int, int>({{1, 1}, {2, 2}, {4, 1}})[nspin0];
    module_dm::DensityMatrix<std::complex<double>, std::complex<double>> tmp_dm(pv, nspin_dm, kv.kvec_d, kv.get_nks() / nspin_dm);
    // calculate DMK
    module_dm::dm_from_psi(pv, weights, psi[0], tmp_dm);

    // init DMR
    tmp_dm.init_dmr(ra, &ucell);

    if (PARAM.inp.td_stype != 2)
    {
        tmp_dm.cal_dmr(-1);
    }
    else
    {
        tmp_dm.cal_dmr_td(td_p->get_phase_hybrid(), TD_info::A_prop_ha, -1);
    }
    // DM_real.sum_DMR_spin();
    // DM_imag.sum_DMR_spin();
    const bool onsite_current = cal_current != nullptr
        && cal_current->get_hubbard_term_pointer(0, 0) != nullptr;
    if (sum_spin_channels && nspin_dm == 2 && !onsite_current) { tmp_dm.switch_dmr(1); }

    double current_total[3] = {0.0, 0.0, 0.0};
    const int channels = onsite_current ? nspin_dm : 1;
    for (int channel = 1; channel <= channels; ++channel)
    {
#ifdef _OPENMP
#pragma omp parallel
    {
        double local_current[3] = {0.0, 0.0, 0.0};
#else
    // ModuleBase::matrix& local_soverlap = soverlap;
    double* local_current = current_total;
#endif
        ModuleBase::Vector3<double> tau1, dtau, tau2;

#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
        for (int iat = 0; iat < ucell.nat; iat++)
        {
            const int T1 = ucell.iat2it[iat];
            Atom* atom1 = &ucell.atoms[T1];
            const int I1 = ucell.iat2ia[iat];
            // get iat1
            int iat1 = ucell.itia2iat(T1, I1);
            const int start1 = ucell.itiaiw2iwt(T1, I1, 0);
            for (int cb = 0; cb < ra.na_each[iat]; ++cb)
            {
                const int T2 = ra.get_info(iat, cb)[3];
                const int I2 = ra.get_info(iat, cb)[4];

                const int start2 = ucell.itiaiw2iwt(T2, I2, 0);

                Atom* atom2 = &ucell.atoms[T2];

                // get iat2
                int iat2 = ucell.itia2iat(T2, I2);
                double Rx = ra.get_info(iat, cb)[0];
                double Ry = ra.get_info(iat, cb)[1];
                double Rz = ra.get_info(iat, cb)[2];
                // std::cout<< "iat1: " << iat1 << " iat2: " << iat2 << " Rx: " << Rx << " Ry: " << Ry << " Rz:" << Rz << std::endl;
                //   get BaseMatrix
                hamilt::BaseMatrix<std::complex<double>>* tmp_matrix = tmp_dm.get_dmr_ptr(channel)->find_matrix(iat1, iat2, Rx, Ry, Rz);
                const hamilt::BaseMatrix<std::complex<double>>* onsite_blocks[3] = {nullptr, nullptr, nullptr};
                if (onsite_current)
                {
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        const auto* term = cal_current->get_hubbard_term_pointer(direction, channel - 1);
                        onsite_blocks[direction] = term->find_matrix(iat1, iat2, Rx, Ry, Rz);
                    }
                }
                // refactor
                hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvx = current_term[0]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvy = current_term[1]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvz = current_term[2]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                if (tmp_matrix == nullptr)
                {
                    continue;
                }
                int row_ap = pv->atom_begin_row[iat1];
                int col_ap = pv->atom_begin_col[iat2];
                // get DMR
                for (int mu = 0; mu < pv->get_nrow_atom(iat1); ++mu)
                {
                    for (int nu = 0; nu < pv->get_ncol_atom(iat2); ++nu)
                    {
                        std::complex<double> dm2d1 = tmp_matrix->get_value(mu, nu);

                        std::complex<double> rvx = {0, 0};
                        std::complex<double> rvy = {0, 0};
                        std::complex<double> rvz = {0, 0};

                        if (tmp_m_rvx != nullptr)
                        {
                            rvx = tmp_m_rvx->get_value(mu, nu);
                            rvy = tmp_m_rvy->get_value(mu, nu);
                            rvz = tmp_m_rvz->get_value(mu, nu);
                        }
                        if (onsite_blocks[0] != nullptr)
                        {
                            rvx += onsite_blocks[0]->get_value(mu, nu);
                            rvy += onsite_blocks[1]->get_value(mu, nu);
                            rvz += onsite_blocks[2]->get_value(mu, nu);
                        }
                        // std::cout<<"mu: "<< mu <<" nu: "<< nu << std::endl;
                        //  std::cout<<"dm2d1_real: "<< dm2d1_real << " dm2d1_imag: "<< dm2d1_imag << std::endl;
                        // std::cout<<"rvz: "<< rvz.real() << " " << rvz.imag() << std::endl;
                        local_current[0] -= dm2d1.real() * rvx.real() - dm2d1.imag() * rvx.imag();
                        local_current[1] -= dm2d1.real() * rvy.real() - dm2d1.imag() * rvy.imag();
                        local_current[2] -= dm2d1.real() * rvz.real() - dm2d1.imag() * rvz.imag();
                    } // end kk
                } // end jj
            } // end cb
        } // end iat
#ifdef _OPENMP
#pragma omp critical(cal_current_k_reduce)
        {
            for (int i = 0; i < 3; ++i)
            {
                current_total[i] += local_current[i];
            }
        }
    }
#endif
    }
    Parallel_Reduce::reduce_all(current_total, 3);
    // write end
    const ModuleBase::Vector3<double> result(current_total[0], current_total[1], current_total[2]);
    write_standard_current_values(istep, omega, result);

    ModuleBase::timer::end("ModuleIO", "write_current_with_weights");
    return;
}
template <typename TR>
void ModuleIO::write_current_eachk(const UnitCell& ucell,
                                   const int istep,
                                   const psi::Psi<std::complex<double>>* psi,
                                   const elecstate::ElecState* pelec,
                                   const K_Vectors& kv,
                                   const TwoCenterIntegrator* intor,
                                   const Parallel_Orbitals* pv,
                                   const LCAO_Orbitals& orb,
                                   const Velocity_op<TR>* cal_current,
                                   TD_info* td_p,
                                   Record_adj& ra)
{
    write_current_eachk_with_weights<TR>(ucell, istep, psi, pelec->wg, kv, intor, pv,
                                         orb, cal_current, td_p, ra, nullptr);
}

template <typename TR>
void ModuleIO::write_current_eachk_with_weights(const UnitCell& ucell, const int istep,
    const psi::Psi<std::complex<double>>* psi, const ModuleBase::matrix& weights,
    const K_Vectors& kv, const TwoCenterIntegrator* intor, const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb, const Velocity_op<TR>* cal_current, TD_info* td_p,
    Record_adj& ra, const std::vector<std::vector<std::complex<double>>>* accepted_dmk)
{

    ModuleBase::TITLE("ModuleIO", "write_current_eachk_with_weights");
    ModuleBase::timer::start("ModuleIO", "write_current_eachk_with_weights");
    std::vector<hamilt::HContainer<std::complex<double>>*> current_term = {nullptr, nullptr, nullptr};
    if (PARAM.inp.td_stype != 1)
    {
        for (int dir = 0; dir < 3; dir++)
        {
            current_term[dir] = cal_current->get_current_term_pointer(dir);
        }
    }
    else
    {
        if (TD_info::td_vel_op == nullptr)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_current", "velocity gauge infos is null!");
        }
        for (int dir = 0; dir < 3; dir++)
        {
            current_term[dir] = TD_info::td_vel_op->get_current_term_pointer(dir);
        }
    }
    double omega = ucell.omega;
    // construct a DensityMatrix object
    // Since the function dm_from_psi do not suport DMR in complex type,
    // I replace it with two DMR in double type.
    // Should be refactored in the future.

    const int nspin0 = PARAM.inp.nspin;
    const int nspin_dm = std::map<int, int>({{1, 1}, {2, 2}, {4, 1}})[nspin0];
    using CurrentDensity = module_dm::DensityMatrix<std::complex<double>, std::complex<double>>;
    const auto allocation = accepted_dmk ? module_dm::DmkAllocation::None : module_dm::DmkAllocation::Full;
    CurrentDensity tmp_dm(pv, nspin_dm, kv.kvec_d, kv.get_nks() / nspin_dm, nspin_dm, allocation);
    // module_dm::DensityMatrix<std::complex<double>, double> DM_real(pv, nspin_dm, kv.kvec_d, kv.get_nks() / nspin_dm);
    // module_dm::DensityMatrix<std::complex<double>, double> DM_imag(pv, nspin_dm, kv.kvec_d, kv.get_nks() / nspin_dm);
    //  calculate DMK
    if (accepted_dmk)
    {
        int invalid = accepted_dmk->size() != static_cast<std::size_t>(kv.get_nks());
        for (const auto& block : *accepted_dmk)
        {
            invalid |= block.size() != static_cast<std::size_t>(pv->get_local_size());
        }
        Parallel_Reduce::reduce_all(invalid);
        if (invalid) { throw std::invalid_argument("Per-k current requires matching accepted DMK layout"); }
    }
    else
    {
        module_dm::dm_from_psi(pv, weights, psi[0], tmp_dm);
    }

    // init DMR
    tmp_dm.init_dmr(ra, &ucell);

    const int nks = kv.get_nks() / nspin_dm;
    const bool hybrid_gauge = PARAM.inp.td_stype == 2;
    const std::map<ModuleBase::Vector3<int>, std::complex<double>> no_phase;
    double current_total[3] = {0.0, 0.0, 0.0};
    for (int is = 1; is <= nspin_dm; ++is)
    {
        for (int ik = 0; ik < nks; ++ik)
        {
            if (accepted_dmk)
            {
                const auto& phase = hybrid_gauge ? td_p->get_phase_hybrid() : no_phase;
                tmp_dm.cal_dmr_from_blocks(*accepted_dmk, phase, ik);
            }
            else if (!hybrid_gauge)
            {
                tmp_dm.cal_dmr(ik);
            }
            else
            {
                tmp_dm.cal_dmr_td(td_p->get_phase_hybrid(), TD_info::A_prop_ha, ik);
            }

            // check later
            double current_ik[3] = {0.0, 0.0, 0.0};
#ifdef _OPENMP
#pragma omp parallel
            {
                int num_threads = omp_get_num_threads();
                double local_current_ik[3] = {0.0, 0.0, 0.0};
#else
            // ModuleBase::matrix& local_soverlap = soverlap;
            double* local_current_ik = current_ik;
#endif

                ModuleBase::Vector3<double> tau1, dtau, tau2;

#ifdef _OPENMP
#pragma omp for schedule(dynamic)
#endif
                for (int iat = 0; iat < ucell.nat; iat++)
                {
                    const int T1 = ucell.iat2it[iat];
                    Atom* atom1 = &ucell.atoms[T1];
                    const int I1 = ucell.iat2ia[iat];
                    // get iat1
                    int iat1 = ucell.itia2iat(T1, I1);
                    const int start1 = ucell.itiaiw2iwt(T1, I1, 0);
                    for (int cb = 0; cb < ra.na_each[iat]; ++cb)
                    {
                        const int T2 = ra.get_info(iat, cb)[3];
                        const int I2 = ra.get_info(iat, cb)[4];

                        const int start2 = ucell.itiaiw2iwt(T2, I2, 0);

                        Atom* atom2 = &ucell.atoms[T2];

                        // get iat2
                        int iat2 = ucell.itia2iat(T2, I2);
                        double Rx = ra.get_info(iat, cb)[0];
                        double Ry = ra.get_info(iat, cb)[1];
                        double Rz = ra.get_info(iat, cb)[2];
                        // std::cout<< "iat1: " << iat1 << " iat2: " << iat2 << " Rx: " << Rx << " Ry: " << Ry << " Rz:" << Rz << std::endl;
                        //   get BaseMatrix
                        hamilt::BaseMatrix<std::complex<double>>* tmp_matrix = tmp_dm.get_dmr_ptr(is)->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        const hamilt::BaseMatrix<std::complex<double>>* onsite_blocks[3] = {nullptr, nullptr, nullptr};
                        if (cal_current != nullptr)
                        {
                            for (int direction = 0; direction < 3; ++direction)
                            {
                                const auto* term = cal_current->get_hubbard_term_pointer(direction, is - 1);
                                if (term != nullptr)
                                {
                                    onsite_blocks[direction] = term->find_matrix(iat1, iat2, Rx, Ry, Rz);
                                }
                            }
                        }
                        // refactor
                        hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvx = current_term[0]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvy = current_term[1]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvz = current_term[2]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        if (tmp_matrix == nullptr)
                        {
                            continue;
                        }
                        int row_ap = pv->atom_begin_row[iat1];
                        int col_ap = pv->atom_begin_col[iat2];
                        // get DMR
                        for (int mu = 0; mu < pv->get_nrow_atom(iat1); ++mu)
                        {
                            for (int nu = 0; nu < pv->get_ncol_atom(iat2); ++nu)
                            {
                                std::complex<double> dm2d1 = tmp_matrix->get_value(mu, nu);

                                std::complex<double> rvx = {0, 0};
                                std::complex<double> rvy = {0, 0};
                                std::complex<double> rvz = {0, 0};

                                if (tmp_m_rvx != nullptr)
                                {
                                    rvx = tmp_m_rvx->get_value(mu, nu);
                                    rvy = tmp_m_rvy->get_value(mu, nu);
                                    rvz = tmp_m_rvz->get_value(mu, nu);
                                }
                                if (onsite_blocks[0] != nullptr)
                                {
                                    rvx += onsite_blocks[0]->get_value(mu, nu);
                                    rvy += onsite_blocks[1]->get_value(mu, nu);
                                    rvz += onsite_blocks[2]->get_value(mu, nu);
                                }
                                // std::cout<<"mu: "<< mu <<" nu: "<< nu << std::endl;
                                // std::cout<<"dm2d1_real: "<< dm2d1_real << " dm2d1_imag: "<< dm2d1_imag << std::endl;
                                // std::cout<<"rvz: "<< rvz.real() << " " << rvz.imag() << std::endl;
                                local_current_ik[0] -= dm2d1.real() * rvx.real() - dm2d1.imag() * rvx.imag();
                                local_current_ik[1] -= dm2d1.real() * rvy.real() - dm2d1.imag() * rvy.imag();
                                local_current_ik[2] -= dm2d1.real() * rvz.real() - dm2d1.imag() * rvz.imag();
                            } // end kk
                        } // end jj
                    } // end cb
                } // end iat
#ifdef _OPENMP
#pragma omp critical(cal_current_k_reduce)
                {
                    for (int i = 0; i < 3; ++i)
                    {
                        current_ik[i] += local_current_ik[i];
                    }
                }
            }
#endif
            Parallel_Reduce::reduce_all(current_ik, 3);
            for (int i = 0; i < 3; ++i)
            {
                current_total[i] += current_ik[i];
            }
            // MPI_Reduce(local_current_ik, current_ik, 3, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
            if (GlobalV::MY_RANK == 0 && TD_info::out_current_k)
            {
                std::string filename
                    = PARAM.globalv.global_out_dir + "current_s" + std::to_string(is) + "k" + std::to_string(ik + 1) + ".txt";
                std::ofstream fout;
                fout.open(filename, std::ios::app);
                fout << std::setprecision(16);
                fout << std::scientific;
                fout << istep + 1 << " " << current_ik[0] / omega << " " << current_ik[1] / omega << " " << current_ik[2] / omega
                     << std::endl;
                fout.close();
            }
            // write end
        } // end nks
    } // end is
    if (GlobalV::MY_RANK == 0)
    {
        std::string filename = PARAM.globalv.global_out_dir + "current_tot.txt";
        std::ofstream fout;
        fout.open(filename, std::ios::app);
        fout << std::setprecision(16);
        fout << std::scientific;
        fout << istep + 1 << " " << current_total[0] / omega << " " << current_total[1] / omega << " " << current_total[2] / omega
             << std::endl;
        fout.close();
    }

    ModuleBase::timer::end("ModuleIO", "write_current_eachk_with_weights");
    return;
}
template void ModuleIO::write_current_eachk<double>(const UnitCell& ucell,
                                                    const int istep,
                                                    const psi::Psi<std::complex<double>>* psi,
                                                    const elecstate::ElecState* pelec,
                                                    const K_Vectors& kv,
                                                    const TwoCenterIntegrator* intor,
                                                    const Parallel_Orbitals* pv,
                                                    const LCAO_Orbitals& orb,
                                                    const Velocity_op<double>* cal_current,
                                                    TD_info* td_p,
                                                    Record_adj& ra);
template void ModuleIO::write_current_eachk<std::complex<double>>(const UnitCell& ucell,
                                                                  const int istep,
                                                                  const psi::Psi<std::complex<double>>* psi,
                                                                  const elecstate::ElecState* pelec,
                                                                  const K_Vectors& kv,
                                                                  const TwoCenterIntegrator* intor,
                                                                  const Parallel_Orbitals* pv,
                                                                  const LCAO_Orbitals& orb,
                                                                  const Velocity_op<std::complex<double>>* cal_current,
                                                                  TD_info* td_p,
                                                                  Record_adj& ra);
template void ModuleIO::write_current<double>(const UnitCell& ucell,
                                              const int istep,
                                              const psi::Psi<std::complex<double>>* psi,
                                              const elecstate::ElecState* pelec,
                                              const K_Vectors& kv,
                                              const TwoCenterIntegrator* intor,
                                              const Parallel_Orbitals* pv,
                                              const LCAO_Orbitals& orb,
                                              const Velocity_op<double>* cal_current,
                                              TD_info* td_p,
                                              Record_adj& ra);
template void ModuleIO::write_current<std::complex<double>>(const UnitCell& ucell,
                                                            const int istep,
                                                            const psi::Psi<std::complex<double>>* psi,
                                                            const elecstate::ElecState* pelec,
                                                            const K_Vectors& kv,
                                                            const TwoCenterIntegrator* intor,
                                                            const Parallel_Orbitals* pv,
                                                            const LCAO_Orbitals& orb,
                                                            const Velocity_op<std::complex<double>>* cal_current,
                                                            TD_info* td_p,
                                                            Record_adj& ra);
template void ModuleIO::write_current_accepted<double>(const UnitCell&, const int,
    const ModuleRT::UnitaryFullState&, const ModuleRT::UnitaryStateIdentity&, const ModuleBase::matrix&,
    const K_Vectors&, const int, const Parallel_Orbitals&, const Velocity_op<double>&, Record_adj&,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>&, AcceptedCurrentDensity&);
template void ModuleIO::write_current_accepted<std::complex<double>>(const UnitCell&, const int,
    const ModuleRT::UnitaryFullState&, const ModuleRT::UnitaryStateIdentity&, const ModuleBase::matrix&,
    const K_Vectors&, const int, const Parallel_Orbitals&, const Velocity_op<std::complex<double>>&, Record_adj&,
    const std::map<ModuleBase::Vector3<int>, std::complex<double>>&, AcceptedCurrentDensity&);

template void ModuleIO::write_current_with_weights<double>(const UnitCell&, const int,
    const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&, const K_Vectors&,
    const TwoCenterIntegrator*, const Parallel_Orbitals*, const LCAO_Orbitals&,
    const Velocity_op<double>*, TD_info*, Record_adj&, const bool);
template void ModuleIO::write_current_with_weights<std::complex<double>>(const UnitCell&, const int,
    const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&, const K_Vectors&,
    const TwoCenterIntegrator*, const Parallel_Orbitals*, const LCAO_Orbitals&,
    const Velocity_op<std::complex<double>>*, TD_info*, Record_adj&, const bool);
template void ModuleIO::write_current_eachk_with_weights<double>(const UnitCell&, const int,
    const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&, const K_Vectors&,
    const TwoCenterIntegrator*, const Parallel_Orbitals*, const LCAO_Orbitals&,
    const Velocity_op<double>*, TD_info*, Record_adj&,
    const std::vector<std::vector<std::complex<double>>>*);
template void ModuleIO::write_current_eachk_with_weights<std::complex<double>>(const UnitCell&, const int,
    const psi::Psi<std::complex<double>>*, const ModuleBase::matrix&, const K_Vectors&,
    const TwoCenterIntegrator*, const Parallel_Orbitals*, const LCAO_Orbitals&,
    const Velocity_op<std::complex<double>>*, TD_info*, Record_adj&,
    const std::vector<std::vector<std::complex<double>>>*);
#endif //__LCAO
