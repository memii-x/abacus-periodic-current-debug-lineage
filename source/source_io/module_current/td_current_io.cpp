#include "td_current_io.h"

#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/libm/libm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_threading.h"
#include "source_base/vector3.h"
#include "source_estate/module_dm/cal_dm_psi.h"
#include "source_estate/module_pot/H_TDDFT_pw.h"
#include "source_lcao/LCAO_domain.h"
#include "source_io/module_parameter/parameter.h"

#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <string>

#ifdef __LCAO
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
                             Record_adj& ra,
                             const elecstate::DensityMatrix<std::complex<double>, double>* td_dm)
{

    ModuleBase::TITLE("ModuleIO", "write_current");
    ModuleBase::timer::start("ModuleIO", "write_current");
    std::vector<hamilt::HContainer<std::complex<double>>*> current_term = {nullptr, nullptr, nullptr};
    if (PARAM.inp.td_stype!=1)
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
    double omega=ucell.omega;
    // construct a DensityMatrix object
    // Since the function cal_dm_psi do not suport DMR in complex type, I replace it with two DMR in double type. Should
    // be refactored in the future.
    const int nspin0 = PARAM.inp.nspin;
    const int nspin_dm = std::map<int, int>({ {1,1},{2,2},{4,1} })[nspin0];
    if (kv.field_symmetry_active && (td_dm == nullptr || td_dm->DMK_full.empty()))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_current",
                                 "Field-symmetry current evaluation requires a restored full DMK");
    }
    const bool use_full_dmk = td_dm != nullptr && !td_dm->DMK_full.empty();
    const auto& current_kvec = use_full_dmk ? kv.kvec_d_full : kv.kvec_d;
    const int current_nk = use_full_dmk ? kv.get_nkstot_full() : kv.get_nks() / nspin_dm;
    if (use_full_dmk && td_dm->DMK_full.size() != static_cast<std::size_t>(nspin_dm * current_nk))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_current", "Full DMK layout does not match the full k-point mesh");
    }
    elecstate::DensityMatrix<std::complex<double>, std::complex<double>> tmp_dm(pv, nspin_dm, current_kvec, current_nk);
    // The field-symmetry path has already restored the full-BZ DMK.  Keep the
    // legacy wavefunction reconstruction for all ordinary runs.
    if (use_full_dmk)
    {
        tmp_dm.get_DMK_vector() = td_dm->DMK_full;
    }
    else
    {
        elecstate::cal_dm_psi(pv, pelec->wg, psi[0], tmp_dm);
    }

    static bool forensic_dmk_written = false;
    const char* forensic_mode = std::getenv("ABACUS_TD_SYMMETRY_FORENSIC");
    if (!forensic_dmk_written && forensic_mode != nullptr
        && std::string(forensic_mode) == "DMK"
        && TD_info::cart_At_end.norm() > 1.0e-14)
    {
        if (GlobalV::NPROC != 1)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_current",
                                     "DMK forensic output currently requires one MPI process");
        }
        const auto& forensic_dmk = tmp_dm.get_DMK_vector();
        std::ofstream forensic(PARAM.globalv.global_out_dir
                               + "td_symmetry_forensic_dmk_step"
                               + std::to_string(istep + 1) + ".dat");
        forensic << std::scientific << std::setprecision(17);
        forensic << "# output_step " << istep + 1 << " nk "
                 << forensic_dmk.size() << " nloc " << pv->get_local_size() << "\n";
        forensic << "# A_cart_end " << TD_info::cart_At_end.x << " "
                 << TD_info::cart_At_end.y << " " << TD_info::cart_At_end.z << "\n";
        for (std::size_t ik = 0; ik < forensic_dmk.size(); ++ik)
        {
            forensic << "k " << ik << "\n";
            for (const auto& value : forensic_dmk[ik])
            {
                forensic << value.real() << " " << value.imag() << "\n";
            }
        }
        forensic_dmk_written = true;
    }

    // init DMR
    tmp_dm.init_DMR(ra, &ucell);

    if(PARAM.inp.td_stype!=2)
    {
        tmp_dm.cal_DMR();
    }
    else
    {
        tmp_dm.cal_DMR_td(td_p->get_phase_hybrid_end(), TD_info::cart_At_end);
    }

    // Optional one-shot DMR dump for the static-sewing validation.  This is
    // deliberately after the production Fourier folding and before the
    // current contraction, so the full and reduced runs expose the exact
    // DMR object consumed by this routine.  It is disabled unless the caller
    // explicitly selects the diagnostic mode and is never part of a normal
    // timing run.
    static bool forensic_dmr_written = false;
    if (!forensic_dmr_written && forensic_mode != nullptr
        && std::string(forensic_mode) == "DMR"
        && TD_info::cart_At_end.norm() > 1.0e-14)
    {
        if (GlobalV::NPROC != 1)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_current",
                                     "DMR forensic output currently requires one MPI process");
        }
        const auto* forensic_dmr = tmp_dm.get_DMR_pointer(1);
        if (forensic_dmr == nullptr)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_current",
                                     "DMR forensic output found a null DMR pointer");
        }
        std::ofstream forensic(PARAM.globalv.global_out_dir
                               + "td_symmetry_forensic_dmr_step"
                               + std::to_string(istep + 1) + ".dat");
        forensic << std::scientific << std::setprecision(17);
        forensic << "# output_step " << istep + 1 << " atom_pairs "
                 << forensic_dmr->size_atom_pairs() << "\n";
        forensic << "# A_cart_end " << TD_info::cart_At_end.x << " "
                 << TD_info::cart_At_end.y << " " << TD_info::cart_At_end.z << "\n";
        for (std::size_t iap = 0; iap < forensic_dmr->size_atom_pairs(); ++iap)
        {
            const auto& atom_pair = forensic_dmr->get_atom_pair(iap);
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
                        const std::complex<double> value = matrix.get_value(mu, nu);
                        forensic << "v " << mu << " " << nu << " " << value.real() << " "
                                 << value.imag() << "\n";
                    }
                }
            }
        }
        forensic_dmr_written = true;
    }
    //DM_real.sum_DMR_spin();
    //DM_imag.sum_DMR_spin();

    double current_total[3] = {0.0, 0.0, 0.0};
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
                const int T2 = ra.info[iat][cb][3];
                const int I2 = ra.info[iat][cb][4];

                const int start2 = ucell.itiaiw2iwt(T2, I2, 0);

                Atom* atom2 = &ucell.atoms[T2];

                // get iat2
                int iat2 = ucell.itia2iat(T2, I2);
                double Rx = ra.info[iat][cb][0];
                double Ry = ra.info[iat][cb][1];
                double Rz = ra.info[iat][cb][2];
                //std::cout<< "iat1: " << iat1 << " iat2: " << iat2 << " Rx: " << Rx << " Ry: " << Ry << " Rz:" << Rz << std::endl;
                //  get BaseMatrix
                hamilt::BaseMatrix<std::complex<double>>* tmp_matrix
                    = tmp_dm.get_DMR_pointer(1)->find_matrix(iat1, iat2, Rx, Ry, Rz);
                // refactor
                hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvx
                    = current_term[0]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvy
                    = current_term[1]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvz
                    = current_term[2]->find_matrix(iat1, iat2, Rx, Ry, Rz);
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
                        //std::cout<<"mu: "<< mu <<" nu: "<< nu << std::endl;
                        // std::cout<<"dm2d1_real: "<< dm2d1_real << " dm2d1_imag: "<< dm2d1_imag << std::endl;
                        //std::cout<<"rvz: "<< rvz.real() << " " << rvz.imag() << std::endl;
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
    Parallel_Reduce::reduce_all(current_total, 3);
    // write end
    if (GlobalV::MY_RANK == 0)
    {
        std::string filename = PARAM.globalv.global_out_dir + "current_tot.txt";
        std::ofstream fout;
        fout.open(filename, std::ios::app);
        fout << std::setprecision(16);
        fout << std::scientific;
        fout << istep+1 << " " << current_total[0]/omega 
             << " " << current_total[1]/omega 
             << " " << current_total[2]/omega << std::endl;
        fout.close();
    }

    ModuleBase::timer::end("ModuleIO", "write_current");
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
                             Record_adj& ra,
                             const elecstate::DensityMatrix<std::complex<double>, double>* td_dm)
{

    ModuleBase::TITLE("ModuleIO", "write_current");
    ModuleBase::timer::start("ModuleIO", "write_current");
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
    double omega=ucell.omega;
    // construct a DensityMatrix object
    // Since the function cal_dm_psi do not suport DMR in complex type, 
    // I replace it with two DMR in double type.
    // Should be refactored in the future.

    const int nspin0 = PARAM.inp.nspin;
    const int nspin_dm = std::map<int, int>({ {1,1},{2,2},{4,1} })[nspin0];
    if (kv.field_symmetry_active && (td_dm == nullptr || td_dm->DMK_full.empty()))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_current_eachk",
                                 "Field-symmetry current evaluation requires a restored full DMK");
    }
    const bool use_full_dmk = td_dm != nullptr && !td_dm->DMK_full.empty();
    const auto& current_kvec = use_full_dmk ? kv.kvec_d_full : kv.kvec_d;
    const int current_nk = use_full_dmk ? kv.get_nkstot_full() : kv.get_nks() / nspin_dm;
    if (use_full_dmk && td_dm->DMK_full.size() != static_cast<std::size_t>(nspin_dm * current_nk))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_current_eachk", "Full DMK layout does not match the full k-point mesh");
    }
    elecstate::DensityMatrix<std::complex<double>, std::complex<double>> tmp_dm(pv, nspin_dm, current_kvec, current_nk);
    //elecstate::DensityMatrix<std::complex<double>, double> DM_real(pv, nspin_dm, kv.kvec_d, kv.get_nks() / nspin_dm);
    //elecstate::DensityMatrix<std::complex<double>, double> DM_imag(pv, nspin_dm, kv.kvec_d, kv.get_nks() / nspin_dm);
    // calculate DMK, unless the field-symmetry service already restored it.
    if (use_full_dmk)
    {
        tmp_dm.get_DMK_vector() = td_dm->DMK_full;
    }
    else
    {
        elecstate::cal_dm_psi(pv, pelec->wg, psi[0], tmp_dm);
    }

    // init DMR
    tmp_dm.init_DMR(ra, &ucell);

    int nks = tmp_dm.get_DMK_nks() / nspin_dm;
    double current_total[3] = {0.0, 0.0, 0.0};
    for (int is = 1; is <= nspin_dm; ++is)
    {
        for (int ik = 0; ik < nks; ++ik)
        {
            if(PARAM.inp.td_stype!=2)
            {
                tmp_dm.cal_DMR(ik);
            }
            else
            {
                tmp_dm.cal_DMR_td(td_p->get_phase_hybrid_end(),
                                  TD_info::cart_At_end,
                                  ik);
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
                        const int T2 = ra.info[iat][cb][3];
                        const int I2 = ra.info[iat][cb][4];

                        const int start2 = ucell.itiaiw2iwt(T2, I2, 0);

                        Atom* atom2 = &ucell.atoms[T2];

                        // get iat2
                        int iat2 = ucell.itia2iat(T2, I2);
                        double Rx = ra.info[iat][cb][0];
                        double Ry = ra.info[iat][cb][1];
                        double Rz = ra.info[iat][cb][2];
                        //std::cout<< "iat1: " << iat1 << " iat2: " << iat2 << " Rx: " << Rx << " Ry: " << Ry << " Rz:" << Rz << std::endl;
                        //  get BaseMatrix
                        hamilt::BaseMatrix<std::complex<double>>* tmp_matrix
                            = tmp_dm.get_DMR_pointer(is)->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        // refactor
                        hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvx
                            = current_term[0]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvy
                            = current_term[1]->find_matrix(iat1, iat2, Rx, Ry, Rz);
                        hamilt::BaseMatrix<std::complex<double>>* tmp_m_rvz
                            = current_term[2]->find_matrix(iat1, iat2, Rx, Ry, Rz);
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
                std::string filename = PARAM.globalv.global_out_dir + "current_s" + std::to_string(is) + "k"
                                       + std::to_string(ik+1) + ".txt";
                std::ofstream fout;
                fout.open(filename, std::ios::app);
                fout << std::setprecision(16);
                fout << std::scientific;
                fout << istep+1 << " " << current_ik[0]/omega 
                     << " " << current_ik[1]/omega 
                     << " " << current_ik[2]/omega << std::endl;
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
        fout << istep+1 << " " << current_total[0]/omega 
                        << " " << current_total[1]/omega 
                        << " " << current_total[2]/omega << std::endl;
        fout.close();
    }

    ModuleBase::timer::end("ModuleIO", "write_current");
    return;
}
template 
void ModuleIO::write_current_eachk<double>(
                        const UnitCell& ucell,
                        const int istep,
                        const psi::Psi<std::complex<double>>* psi,
                        const elecstate::ElecState* pelec,
                        const K_Vectors& kv,
                        const TwoCenterIntegrator* intor,
                        const Parallel_Orbitals* pv,
                        const LCAO_Orbitals& orb,
                        const Velocity_op<double>* cal_current,
                        TD_info* td_p,
                        Record_adj& ra,
                        const elecstate::DensityMatrix<std::complex<double>, double>* td_dm);
template 
void ModuleIO::write_current_eachk<std::complex<double>>(const UnitCell& ucell,
                        const int istep,
                        const psi::Psi<std::complex<double>>* psi,
                        const elecstate::ElecState* pelec,
                        const K_Vectors& kv,
                        const TwoCenterIntegrator* intor,
                        const Parallel_Orbitals* pv,
                        const LCAO_Orbitals& orb,
                        const Velocity_op<std::complex<double>>* cal_current,
                        TD_info* td_p,
                        Record_adj& ra,
                        const elecstate::DensityMatrix<std::complex<double>, double>* td_dm);
template 
void ModuleIO::write_current<double>(const UnitCell& ucell,
                const int istep,
                const psi::Psi<std::complex<double>>* psi,
                const elecstate::ElecState* pelec,
                const K_Vectors& kv,
                const TwoCenterIntegrator* intor,
                const Parallel_Orbitals* pv,
                const LCAO_Orbitals& orb,
                const Velocity_op<double>* cal_current,
                TD_info* td_p,
                Record_adj& ra,
                const elecstate::DensityMatrix<std::complex<double>, double>* td_dm);
template 
void ModuleIO::write_current<std::complex<double>>(const UnitCell& ucell,
                const int istep,
                const psi::Psi<std::complex<double>>* psi,
                const elecstate::ElecState* pelec,
                const K_Vectors& kv,
                const TwoCenterIntegrator* intor,
                const Parallel_Orbitals* pv,
                const LCAO_Orbitals& orb,
                const Velocity_op<std::complex<double>>* cal_current,
                TD_info* td_p,
                Record_adj& ra,
                const elecstate::DensityMatrix<std::complex<double>, double>* td_dm);
#endif //__LCAO
