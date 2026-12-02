#include "velocity_op.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_lcao/module_rt/snap_psb_half_tddft.h"
#ifdef _OPENMP
#include <unordered_set>
#include <omp.h>
#endif
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_hs/pos_op_basis.h"
#include "source_io/module_hs/pos_op_calc.h"
#include "source_lcao/module_dftu/dftu_nao_adj.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/module_dftu/dftu_nao_op.h"
#include <stdexcept>
template <typename TR>
Position_op Velocity_op<TR>::r_calculator;
template <typename TR>
bool Velocity_op<TR>::init_done = false;
template <typename TR>
Velocity_op<TR>::Velocity_op(const UnitCell* ucell_in,
                      const Grid_Driver* GridD_in,
                      const Parallel_Orbitals* paraV,
                      const LCAO_Orbitals& orb,
                      const TwoCenterIntegrator* intor)
    : ucell(ucell_in), paraV(paraV) , orb_(orb), intor_(intor)
{   
    // for length gauge, the A(t) = 0 for all the time.
    this->cart_At = ModuleBase::Vector3<double>(0,0,0);
    this->initialize_grad_term(GridD_in, paraV);
    this->initialize_vcomm_r(GridD_in, paraV);
}
template <typename TR>
Velocity_op<TR>::~Velocity_op()
{
    for (auto* term : this->current_term)
    {
        delete term;
    }
}
//allocate space for current_term
template <typename TR>
void Velocity_op<TR>::initialize_vcomm_r(const Grid_Driver* GridD, const Parallel_Orbitals* paraV)
{
    ModuleBase::TITLE("Velocity_op", "initialize_vcomm_r");
    ModuleBase::timer::start("Velocity_op", "initialize_vcomm_r");
    if(!init_done)
    {
        const bool cal_force = PARAM.inp.cal_force;
        const int nlocal = PARAM.globalv.nlocal;
        r_calculator.init_nonlocal(*ucell, *paraV, orb_, cal_force, nlocal);
        init_done = true;
    }

    for (int dir=0;dir<3;dir++)
    {
        if (this->current_term[dir] == nullptr)
        this->current_term[dir] = new hamilt::HContainer<std::complex<double>>(paraV);
    }
    this->adjs_vcommr.clear();
    this->adjs_vcommr.reserve(this->ucell->nat);
    for (int iat0 = 0; iat0 < ucell->nat; iat0++)
    {
        auto tau0 = ucell->get_tau(iat0);
        int T0 = 0, I0 = 0;
        ucell->iat2iait(iat0, &I0, &T0);
        AdjacentAtomInfo adjs;
        GridD->Find_atom(*ucell, tau0, T0, I0, &adjs);
        std::vector<bool> is_adj(adjs.adj_num + 1, false);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T1 = adjs.ntype[ad1];
            const int I1 = adjs.natom[ad1];
            const int iat1 = ucell->itia2iat(T1, I1);
            const ModuleBase::Vector3<double>& tau1 = adjs.adjacent_tau[ad1];
            const ModuleBase::Vector3<int>& R_index1 = adjs.box[ad1];
            // choose the real adjacent atoms
            // Note: the distance of atoms should less than the cutoff radius, 
            // When equal, the theoretical value of matrix element is zero, 
            // but the calculated value is not zero due to the numerical error, which would lead to result changes.
            if (this->ucell->cal_dtau(iat0, iat1, R_index1).norm() * this->ucell->lat0
                < orb_.Phi[T1].getRcut() + this->ucell->infoNL->get_rcut_max(T0))
            {
                is_adj[ad1] = true;
            }
        }
        filter_adjs(is_adj, adjs);
        this->adjs_vcommr.push_back(adjs);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T1 = adjs.ntype[ad1];
            const int I1 = adjs.natom[ad1];
            const int iat1 = ucell->itia2iat(T1, I1);
            const ModuleBase::Vector3<int>& R_index1 = adjs.box[ad1];
            for (int ad2 = 0; ad2 < adjs.adj_num + 1; ++ad2)
            {
                const int T2 = adjs.ntype[ad2];
                const int I2 = adjs.natom[ad2];
                const int iat2 = ucell->itia2iat(T2, I2);
                ModuleBase::Vector3<int>& R_index2 = adjs.box[ad2];
                if (paraV->is_invalid_atom_pair(iat1, iat2))
                {
                    continue;
                }
                hamilt::AtomPair<std::complex<double>> tmp(iat1,
                                         iat2,
                                         R_index2.x - R_index1.x,
                                         R_index2.y - R_index1.y,
                                         R_index2.z - R_index1.z,
                                         paraV);
                for (int dir=0;dir<3;dir++)
                {
                    this->current_term[dir]->insert_pair(tmp);
                }
            }
        }
    }
    // allocate the memory of BaseMatrix in cal_vcomm_r_IJR, and set the new values to zero
    for (int dir=0;dir<3;dir++)
    {
        this->current_term[dir]->allocate(nullptr, true);
    }
    ModuleBase::timer::end("Velocity_op", "initialize_vcomm_r");
}
template <typename TR>
void Velocity_op<TR>::initialize_grad_term(const Grid_Driver* GridD, const Parallel_Orbitals* paraV)
{
    ModuleBase::TITLE("Velocity_op", "initialize_grad_term");
    ModuleBase::timer::start("Velocity_op", "initialize_grad_term");
    for (int dir=0;dir<3;dir++)
    {
        if (this->current_term[dir] == nullptr)
        this->current_term[dir] = new hamilt::HContainer<std::complex<double>>(paraV);
    }
    this->adjs_grad.clear();
    this->adjs_grad.reserve(this->ucell->nat);
    for (int iat1 = 0; iat1 < ucell->nat; iat1++)
    {
        auto tau1 = ucell->get_tau(iat1);
        int T1 = 0, I1 = 0;
        ucell->iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo adjs;
        GridD->Find_atom(*ucell, tau1, T1, I1, &adjs);
        std::vector<bool> is_adj(adjs.adj_num + 1, false);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T2 = adjs.ntype[ad1];
            const int I2 = adjs.natom[ad1];
            const int iat2 = ucell->itia2iat(T2, I2);
            if (paraV->is_invalid_atom_pair(iat1, iat2))
            {
                continue;
            }
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad1];
            // choose the real adjacent atoms
            // Note: the distance of atoms should less than the cutoff radius, 
            // When equal, the theoretical value of matrix element is zero, 
            // but the calculated value is not zero due to the numerical error, which would lead to result changes.
            if (this->ucell->cal_dtau(iat1, iat2, R_index2).norm() * this->ucell->lat0
                < orb_.Phi[T1].getRcut() + orb_.Phi[T2].getRcut())
            {
                is_adj[ad1] = true;
            }
        }
        filter_adjs(is_adj, adjs);
        this->adjs_grad.push_back(adjs);
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            int iat2 = ucell->itia2iat(T2, I2);
            ModuleBase::Vector3<int>& R_index = adjs.box[ad];
            hamilt::AtomPair<std::complex<double>> tmp(iat1, iat2, R_index.x, R_index.y, R_index.z, paraV);
            for (int dir=0;dir<3;dir++)
            {
                this->current_term[dir]->insert_pair(tmp);
            }
        }
    }
    // allocate the memory of BaseMatrix in HR, and set the new values to zero
    for (int dir=0;dir<3;dir++)
    {
        this->current_term[dir]->allocate(nullptr, true);
    }

    ModuleBase::timer::end("Velocity_op", "initialize_grad_term");
}
template <typename TR>
void Velocity_op<TR>::calculate_vcomm_r()
{
    ModuleBase::TITLE("Velocity_op", "calculate_vcomm_r");
    ModuleBase::timer::start("Velocity_op", "calculate_vcomm_r");

    const Parallel_Orbitals* paraV = this->current_term[0]->get_atom_pair(0).get_paraV();
    const int npol = this->ucell->get_npol();

    // 1. calculate <psi|beta> for each pair of atoms
    for (int iat0 = 0; iat0 < this->ucell->nat; iat0++)
    {
        auto tau0 = ucell->get_tau(iat0);
        int T0 = 0, I0 = 0;
        ucell->iat2iait(iat0, &I0, &T0);
        AdjacentAtomInfo& adjs = this->adjs_vcommr[iat0];
        std::vector<std::vector<std::unordered_map<int, std::vector<double>>>> nlm_tot;
        nlm_tot.resize(adjs.adj_num + 1);
        for (int i = 0; i < adjs.adj_num + 1; i++)
        {
            nlm_tot[i].resize(4);
        }

        #pragma omp parallel
        {
            #pragma omp for schedule(dynamic)
            for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
            {
                const int T1 = adjs.ntype[ad];
                const int I1 = adjs.natom[ad];
                const int iat1 = ucell->itia2iat(T1, I1);
                const ModuleBase::Vector3<double>& tau1 = adjs.adjacent_tau[ad];
                const Atom* atom1 = &ucell->atoms[T1];
                auto all_indexes = paraV->get_indexes_row(iat1);
                auto col_indexes = paraV->get_indexes_col(iat1);
                // insert col_indexes into all_indexes to get universal set with no repeat elements
                all_indexes.insert(all_indexes.end(), col_indexes.begin(), col_indexes.end());
                std::sort(all_indexes.begin(), all_indexes.end());
                all_indexes.erase(std::unique(all_indexes.begin(), all_indexes.end()), all_indexes.end());
                for (int iw1l = 0; iw1l < all_indexes.size(); iw1l += npol)
                {
                    const int iw1 = all_indexes[iw1l] / npol;
                    //std::vector<std::vector<std::complex<double>>> nlm;
                    std::vector<std::vector<double>> nlm;
                    // nlm is a vector of vectors, but size of outer vector is only 1 when out_current is false
                    // and size of outer vector is 4 when out_current is true (3 for <psi|r_i * exp(-iAr)|beta>, 1 for
                    // <psi|exp(-iAr)|beta>) inner loop : all projectors (L0,M0)

                    // snap_psibeta_half_tddft() are used to calculate <psi|exp(-iAr)|beta>
                    // and <psi|rexp(-iAr)|beta> as well if current are needed
                    ModuleBase::Vector3<double> dtau = tau0 - tau1;

                    r_calculator.get_psi_r_beta(*ucell,
                                                nlm,
                                                tau1 * this->ucell->lat0,
                                                T1,
                                                atom1->iw2l[iw1],
                                                atom1->iw2m[iw1],
                                                atom1->iw2n[iw1],
                                                tau0 * this->ucell->lat0,
                                                T0);
                    for (int dir = 0; dir < 4; dir++)
                    {
                        nlm_tot[ad][dir].insert({all_indexes[iw1l], nlm[dir]});
                    }
                }
            }

    #ifdef _OPENMP
            // record the iat number of the adjacent atoms
            std::set<int> ad_atom_set;
            for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
            {
                const int T1 = adjs.ntype[ad];
                const int I1 = adjs.natom[ad];
                const int iat1 = ucell->itia2iat(T1, I1);
                ad_atom_set.insert(iat1);
            }

            // split the ad_atom_set into num_threads parts
            const int num_threads = omp_get_num_threads();
            const int thread_id = omp_get_thread_num();
            std::set<int> ad_atom_set_thread;
            int i = 0;
            for(const auto iat1 : ad_atom_set)
            {
                if (i % num_threads == thread_id)
                {
                    ad_atom_set_thread.insert(iat1);
                }
                i++;
            }
    #endif
    // 2. calculate <psi_I|beta>D<beta|psi_{J,R}> for each pair of <IJR> atoms
            for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
            {
                const int T1 = adjs.ntype[ad1];
                const int I1 = adjs.natom[ad1];
                const int iat1 = ucell->itia2iat(T1, I1);
    #ifdef _OPENMP
                if (ad_atom_set_thread.find(iat1) == ad_atom_set_thread.end())
                    {
                        continue;
                    }
    #endif
                ModuleBase::Vector3<int>& R_index1 = adjs.box[ad1];
                for (int ad2 = 0; ad2 < adjs.adj_num + 1; ++ad2)
                {
                    const int T2 = adjs.ntype[ad2];
                    const int I2 = adjs.natom[ad2];
                    const int iat2 = ucell->itia2iat(T2, I2);
                    ModuleBase::Vector3<int>& R_index2 = adjs.box[ad2];
                    ModuleBase::Vector3<int> R_vector(R_index2[0] - R_index1[0],
                                                    R_index2[1] - R_index1[1],
                                                    R_index2[2] - R_index1[2]);
                    std::complex<double>* tmp_c[3] = {nullptr, nullptr, nullptr};
                    for (int i = 0; i < 3; i++)
                    {
                        hamilt::BaseMatrix<std::complex<double>>* matrix_ptr = this->current_term[i]->find_matrix(iat1, iat2, R_vector[0], R_vector[1], R_vector[2]);
                        if (matrix_ptr != nullptr)
                        {
                            tmp_c[i] = matrix_ptr->get_pointer();
                        }
                    }
                    // if not found , skip this pair of atoms
                    if (tmp_c[0] != nullptr)
                    {
                        this->cal_vcomm_r_IJR(iat1,
                                            iat2,
                                            T0,
                                            paraV,
                                            nlm_tot[ad1],
                                            nlm_tot[ad2],
                                            tmp_c);
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("Velocity_op", "calculate_vcomm_r");
}

// cal_HR_IJR()
template <typename TR>
void Velocity_op<TR>::cal_vcomm_r_IJR(
    const int& iat1,
    const int& iat2,
    const int& T0,
    const Parallel_Orbitals* paraV,
    const std::vector<std::unordered_map<int, std::vector<double>>>& nlm1_all,
    const std::vector<std::unordered_map<int, std::vector<double>>>& nlm2_all,
    std::complex<double>** current_mat_p)
{
    // npol is the number of polarizations,
    // 1 for non-magnetic (one Hamiltonian matrix only has spin-up or spin-down),
    // 2 for magnetic (one Hamiltonian matrix has both spin-up and spin-down)
    const int npol = this->ucell->get_npol();
    // ---------------------------------------------
    // calculate the Nonlocal matrix for each pair of orbitals
    // ---------------------------------------------
    auto row_indexes = paraV->get_indexes_row(iat1);
    auto col_indexes = paraV->get_indexes_col(iat2);
    // step_trace = 0 for NSPIN=1,2; ={0, 1, local_col, local_col+1} for NSPIN=4
    std::vector<int> step_trace(npol * npol, 0);
    for (int is = 0; is < npol; is++)
    {
        for (int is2 = 0; is2 < npol; is2++)
        {
            step_trace[is * npol + is2] = col_indexes.size() * is + is2;
        }
    }
    // calculate the local matrix
    const TR* tmp_d = nullptr;
    for (int iw1l = 0; iw1l < row_indexes.size(); iw1l += npol)
    {
        // const std::vector<std::complex<double>>* nlm1 = &(nlm1_all[0].find(row_indexes[iw1l])->second);
        //std::vector<const std::vector<std::complex<double>>*> nlm1;
        std::vector<const std::vector<double>*> nlm1;
        for (int dir = 0; dir < 4; dir++)
        {
            nlm1.push_back(&(nlm1_all[dir].find(row_indexes[iw1l])->second));
        }

        for (int iw2l = 0; iw2l < col_indexes.size(); iw2l += npol)
        {
            //std::vector<const std::vector<std::complex<double>>*> nlm2;
            std::vector<const std::vector<double>*> nlm2;
            for (int dir = 0; dir < 4; dir++)
            {
                nlm2.push_back(&(nlm2_all[dir].find(col_indexes[iw2l])->second));
            }

#ifdef __DEBUG
            assert(nlm1.size() == nlm2.size());
#endif
            for (int is = 0; is < npol * npol; ++is)
            {
                for (int dir = 0; dir < 3; dir++)
                {
                    std::complex<double> nlm_r_tmp = std::complex<double>{0, 0};
                    std::complex<double> imag_unit = std::complex<double>{0, 1};
                    for (int no = 0; no < this->ucell->atoms[T0].ncpp.non_zero_count_soc[is]; no++)
                    {
                        const int p1 = this->ucell->atoms[T0].ncpp.index1_soc[is][no];
                        const int p2 = this->ucell->atoms[T0].ncpp.index2_soc[is][no];
                        this->ucell->atoms[T0].ncpp.get_d(is, p1, p2, tmp_d);
                        //<psi|rexp(-iAr)|beta><beta|exp(iAr)|psi>-<psi|exp(-iAr)|beta><beta|rexp(iAr)|psi>
                        // multiply d in the end
                        TR tmp = (nlm1[dir + 1]->at(p1) * nlm2[0]->at(p2)
                                        - nlm1[0]->at(p1) * nlm2[dir + 1]->at(p2))
                                        * (*tmp_d);
                        nlm_r_tmp += tmp;
                    }
                    // -i[r,Vnl], 2.0 due to the unit transformation
                    current_mat_p[dir][step_trace[is]] -= imag_unit * nlm_r_tmp / 2.0;
                }
            }
            for (int dir = 0; dir < 3; dir++)
            {
                current_mat_p[dir] += npol;
            }
        }
        for (int dir = 0; dir < 3; dir++)
        {
            current_mat_p[dir] += (npol - 1) * col_indexes.size();
        }
    }
}
template <typename TR>
void Velocity_op<TR>::calculate_grad_term()
{
    ModuleBase::TITLE("Velocity_op", "calculate_grad_term");
    if(this->current_term[0]==nullptr || this->current_term[0]->size_atom_pairs()<=0)
    {
        ModuleBase::WARNING_QUIT("Velocity_op::calculate_grad_term", "grad_term is nullptr or empty");
    }
    ModuleBase::timer::start("Velocity_op", "calculate_grad_term");

    const Parallel_Orbitals* paraV = this->current_term[0]->get_atom_pair(0).get_paraV();
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iat1 = 0; iat1 < this->ucell->nat; iat1++)
    {
        auto tau1 = ucell->get_tau(iat1);
        int T1 = 0, I1 = 0;
        ucell->iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo& adjs = this->adjs_grad[iat1];
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            const int iat2 = ucell->itia2iat(T2, I2);
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad];
            ModuleBase::Vector3<double> dtau = this->ucell->cal_dtau(iat1, iat2, R_index2);

            std::complex<double>* tmp_c[3] = {nullptr, nullptr, nullptr};
            for (int i = 0; i < 3; i++)
            {
                hamilt::BaseMatrix<std::complex<double>>* matrix_ptr = this->current_term[i]->find_matrix(iat1, iat2, R_index2);
                if (matrix_ptr != nullptr)
                {
                    tmp_c[i] = matrix_ptr->get_pointer();
                }
            }
            if (tmp_c[0] != nullptr)
            {
                this->cal_grad_IJR(iat1, iat2, paraV, dtau, tmp_c);
            }
            else
            {
                ModuleBase::WARNING_QUIT("Velocity_op::calculate_grad_term", "R_index not found in HR");
            }
        }
    }
    ModuleBase::timer::end("Velocity_op", "calculate_grad_term");
}
template <typename TR>
void Velocity_op<TR>::cal_grad_IJR(const int& iat1,
                              const int& iat2,
                              const Parallel_Orbitals* paraV,
                              const ModuleBase::Vector3<double>& dtau,
                              std::complex<double>** current_mat_p)
{
    // ---------------------------------------------
    // get info of orbitals of atom1 and atom2 from ucell
    // ---------------------------------------------
    int T1 = 0, I1 = 0;
    this->ucell->iat2iait(iat1, &I1, &T1);
    int T2 = 0, I2 = 0;
    this->ucell->iat2iait(iat2, &I2, &T2);
    Atom& atom1 = this->ucell->atoms[T1];
    Atom& atom2 = this->ucell->atoms[T2];

    // npol is the number of polarizations,
    // 1 for non-magnetic (one Hamiltonian matrix only has spin-up or spin-down),
    // 2 for magnetic (one Hamiltonian matrix has both spin-up and spin-down)
    const int npol = this->ucell->get_npol();

    const int* iw2l1 = atom1.iw2l.data();
    const int* iw2n1 = atom1.iw2n.data();
    const int* iw2m1 = atom1.iw2m.data();
    const int* iw2l2 = atom2.iw2l.data();
    const int* iw2n2 = atom2.iw2n.data();
    const int* iw2m2 = atom2.iw2m.data();
    // ---------------------------------------------
    // get tau1 (in cell <0,0,0>) and tau2 (in cell R)
    // in principle, only dtau is needed in this function
    // snap_psipsi should be refactored to use dtau directly
    // ---------------------------------------------
    const ModuleBase::Vector3<double>& tau1 = this->ucell->get_tau(iat1);
    const ModuleBase::Vector3<double> tau2 = tau1 + dtau;
    // ---------------------------------------------
    // calculate the Ekinetic matrix for each pair of orbitals
    // ---------------------------------------------
    double grad[3] = {0, 0, 0};
    auto row_indexes = paraV->get_indexes_row(iat1);
    auto col_indexes = paraV->get_indexes_col(iat2);
    const int step_trace = col_indexes.size() + 1;
    for(int iw1l = 0; iw1l < row_indexes.size(); iw1l += npol)
    {
        const int iw1 = row_indexes[iw1l] / npol;
        const int L1 = iw2l1[iw1];
        const int N1 = iw2n1[iw1];
        const int m1 = iw2m1[iw1];
        // convert m (0,1,...2l) to M (-l, -l+1, ..., l-1, l)
        int M1 = (m1 % 2 == 0) ? -m1 / 2 : (m1 + 1) / 2;

        for (int iw2l = 0; iw2l < col_indexes.size(); iw2l += npol)
        {
            const int iw2 = col_indexes[iw2l] / npol;
            const int L2 = iw2l2[iw2];
            const int N2 = iw2n2[iw2];
            const int m2 = iw2m2[iw2];
            // convert m (0,1,...2l) to M (-l, -l+1, ..., l-1, l)
            int M2 = (m2 % 2 == 0) ? -m2 / 2 : (m2 + 1) / 2;

            // calculate <psi|∇R|psi>, which equals to -<psi|∇r|psi>.
            intor_->calculate(T1, L1, N1, M1, T2, L2, N2, M2, dtau * this->ucell->lat0, nullptr, grad);
            ModuleBase::Vector3<double> grad_overlap(grad[0], grad[1], grad[2]);

            for (int dir = 0; dir < 3; dir++)
            {
                for (int ipol = 0; ipol < npol; ipol++)
                {
                    // part of Momentum operator, -i∇r,used to calculate the current
                    // here is actually i∇R
                    current_mat_p[dir][ipol * step_trace] += std::complex<double>(0, grad_overlap[dir]);
                }
                current_mat_p[dir] += npol;
            }
        }
        for (int dir = 0; dir < 3; dir++)
        {
            current_mat_p[dir] += (npol - 1) * col_indexes.size();
        }   
    }
}

template <typename TR>
void Velocity_op<TR>::initialize_hubbard(const Grid_Driver& grid, Plus_U_Base& dftu,
    const TwoCenterIntegrator& overlap, const RadialCollection& onsite,
    const double radius, const int nspin)
{
    std::vector<int> channels(ucell->ntype, -1);
    for (int type = 0; type < ucell->ntype; ++type)
    {
        if (dftu.has_l_channel(type)) { channels[type] = dftu.get_l_channel(type); }
    }
    const auto adjs = DFTU_LCAO::build_adjacent_atoms(ucell, &dftu, &grid, orb_.cutoffs(), radius);
    const auto overlaps = DFTU_LCAO::cal_nlm_all(*ucell, dftu, overlap, adjs, *paraV);
    PosOpBasis basis;
    basis.build_onsite(*ucell, orb_, onsite, channels);
    PosOpCalc position(basis);
    hubbard_moments_.resize(ucell->nat);
    hubbard_adjs_.resize(ucell->nat);
    const int nchannel = nspin == 2 ? 2 : 1;
    hubbard_terms_.resize(nchannel);
    for (auto& spin : hubbard_terms_)
    {
        spin.resize(3);
        for (auto& term : spin) { term.reset(new hamilt::HContainer<std::complex<double>>(paraV)); }
    }
    const int npol = ucell->get_npol();
    int correlated_atom = 0;
    for (int atom = 0; atom < ucell->nat; ++atom)
    {
        const int type = ucell->iat2it[atom];
        const int l = channels[type];
        if (l < 0) { continue; }
        const auto& neighbors = adjs.at(correlated_atom++);
        hubbard_adjs_[atom] = neighbors;
        auto& cache = hubbard_moments_[atom];
        cache.resize(neighbors.adj_num + 1);
        const auto center = ucell->get_tau(atom) * ucell->lat0;
        for (int neighbor = 0; neighbor <= neighbors.adj_num; ++neighbor)
        {
            const int bra_type = neighbors.ntype[neighbor];
            const auto bra_center = neighbors.adjacent_tau[neighbor] * ucell->lat0;
            const auto relative_center = bra_center - center;
            const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
            const Atom& bra_atom = ucell->atoms[bra_type];
            for (const auto& entry : overlaps[atom][neighbor])
            {
                const int orbital = entry.first / npol;
                auto& moments = cache[neighbor][entry.first];
                moments[0] = entry.second;
                for (int direction = 1; direction < 4; ++direction) { moments[direction].resize(2 * l + 1); }
                for (int m = 0; m <= 2 * l; ++m)
                {
                    // A common projector-centered origin cancels in [V,r] and
                    // avoids mixing the two integrators' overlap roundoff with
                    // a large absolute lattice coordinate.
                    const auto integral = position.pos_matrix(relative_center, bra_type,
                        bra_atom.iw2l[orbital], bra_atom.iw2m[orbital], bra_atom.iw2n[orbital],
                        origin, type, l, m, 0);
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        moments[direction + 1][m] = integral[direction];
                    }
                }
            }
        }
        for (int left = 0; left <= neighbors.adj_num; ++left)
        {
            const int i = ucell->itia2iat(neighbors.ntype[left], neighbors.natom[left]);
            for (int right = 0; right <= neighbors.adj_num; ++right)
            {
                const int j = ucell->itia2iat(neighbors.ntype[right], neighbors.natom[right]);
                if (paraV->is_invalid_atom_pair(i, j)) { continue; }
                const auto r = neighbors.box[right] - neighbors.box[left];
                hamilt::AtomPair<std::complex<double>> pair(i, j, r, paraV);
                for (auto& spin : hubbard_terms_)
                {
                    for (auto& term : spin) { term->insert_pair(pair); }
                }
            }
        }
    }
    for (auto& spin : hubbard_terms_)
    {
        for (auto& term : spin) { term->allocate(nullptr, true); }
    }
}

template <typename TR>
const hamilt::HContainer<std::complex<double>>* Velocity_op<TR>::get_hubbard_term_pointer(
    const int direction, const int spin) const
{
    if (hubbard_terms_.empty()) { return nullptr; }
    return hubbard_terms_.at(spin).at(direction).get();
}

template <typename TR>
void Velocity_op<TR>::update_hubbard(const std::vector<std::vector<std::vector<TR>>>& potentials)
{
    if (potentials.size() != hubbard_terms_.size())
    {
        throw std::invalid_argument("Hubbard current spin channels do not match Hamiltonian");
    }
    const int npol = ucell->get_npol();
    for (std::size_t spin = 0; spin < potentials.size(); ++spin)
    {
        for (auto& term : hubbard_terms_[spin]) { term->set_zero(); }
        for (int atom = 0; atom < ucell->nat; ++atom)
        {
            const auto& potential = potentials[spin].at(atom);
            if (potential.empty()) { continue; }
            const std::vector<std::complex<double>> complex_potential(potential.begin(), potential.end());
            const auto& neighbors = hubbard_adjs_[atom];
            const auto& cache = hubbard_moments_[atom];
            for (int left = 0; left <= neighbors.adj_num; ++left)
            {
                const int i = ucell->itia2iat(neighbors.ntype[left], neighbors.natom[left]);
                const auto rows = paraV->get_indexes_row(i);
                for (int right = 0; right <= neighbors.adj_num; ++right)
                {
                    const int j = ucell->itia2iat(neighbors.ntype[right], neighbors.natom[right]);
                    if (paraV->is_invalid_atom_pair(i, j)) { continue; }
                    const auto cols = paraV->get_indexes_col(j);
                    const auto r = neighbors.box[right] - neighbors.box[left];
                    std::complex<double>* values[3];
                    for (int d = 0; d < 3; ++d)
                    {
                        values[d] = hubbard_terms_[spin][d]->find_matrix(i, j, r)->get_pointer();
                    }
                    for (std::size_t row = 0; row < rows.size(); ++row)
                    {
                        const int row_spin = rows[row] % npol;
                        const auto& bra = cache[left].at(rows[row] - row_spin);
                        for (std::size_t col = 0; col < cols.size(); ++col)
                        {
                            const int col_spin = cols[col] % npol;
                            const auto& ket = cache[right].at(cols[col] - col_spin);
                            const auto velocity = ModuleRT::hubbard_commutator(
                                bra, ket, complex_potential, npol, row_spin, col_spin);
                            for (int d = 0; d < 3; ++d)
                            {
                                values[d][row * cols.size() + col] += velocity[d];
                            }
                        }
                    }
                }
            }
        }
    }
}

template <typename TR>
void Velocity_op<TR>::update_hubbard(hamilt::HamiltLCAO<std::complex<double>, TR>& hamiltonian)
{
    using Onsite = hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, TR>>;
    for (auto* op = hamiltonian.getOperator(); op != nullptr; op = op->next_op)
    {
        const auto* onsite = dynamic_cast<const Onsite*>(op);
        if (onsite != nullptr)
        {
            update_hubbard(onsite->potentials());
            return;
        }
    }
    throw std::logic_error("Hubbard current requires the radius-adjustable onsite Hamiltonian");
}

template class Velocity_op<double>;
template class Velocity_op<std::complex<double>>;
