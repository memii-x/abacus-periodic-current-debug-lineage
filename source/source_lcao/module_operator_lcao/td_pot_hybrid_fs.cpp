#include "td_pot_hybrid.h"
#include "source_lcao/module_rt/position_pairs.h"
#include "source_lcao/module_rt/zone_policy.h"
#include <cstdlib>
#include <cstring>
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/libm/libm.h"
#include "source_estate/module_pot/h_tddft_pw.h"

namespace hamilt
{
template <typename TK, typename TR>
void TD_pot_hybrid<OperatorLCAO<TK, TR>>::cal_force_stress(const bool cal_force,
                                                            const HContainer<TR>* dmR,
                                                            ModuleBase::matrix& force)
{
    if(!cal_force)
    {
        return;
    }
    Et = elecstate::H_TDDFT_pw::efield_ha * 2.0; // Hamiltonian and forces use Rydberg units.
    const Parallel_Orbitals* paraV = dmR->get_paraV();
    const char* option = std::getenv("ABACUS_RT_DIPOLE_PAIRS");
    const bool split = ucell->get_npol() == 1
        && module_rt::zone_policy::selected(option, "1", module_rt::zone_policy::automatic());
    const auto prepare = [&](int iat1, AdjacentAtomInfo& adjs) {
        auto tau1 = ucell->get_tau(iat1);
        int T1, I1;
        ucell->iat2iait(iat1, &I1, &T1);
        this->gridD->Find_atom(*ucell, tau1, T1, I1, &adjs);
        std::vector<bool> is_adj(adjs.adj_num + 1, false);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T2 = adjs.ntype[ad1];
            const int I2 = adjs.natom[ad1];
            const int iat2 = ucell->itia2iat(T2, I2);
            if (paraV->get_nrow_atom(iat1) <= 0 || paraV->get_ncol_atom(iat2) <= 0)
            {
                continue;
            }
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad1];
            // choose the real adjacent atoms
            // Note: the distance of atoms should less than the cutoff radius,
            // When equal, the theoretical value of matrix element is zero,
            // but the calculated value is not zero due to the numerical error, which would lead to result changes.
            if (this->ucell->cal_dtau(iat1, iat2, R_index2).norm() * this->ucell->lat0
                < orb_cutoff_[T1] + orb_cutoff_[T2])
            {
                is_adj[ad1] = true;
            }
        }
        filter_adjs(is_adj, adjs);
    };
    const auto accumulate = [&](int i, int j, const ModuleBase::Vector3<int>& image, ModuleBase::matrix& local) {
        const auto* block = dmR->find_matrix(i, j, image);
        if (!block)
        {
            ModuleBase::WARNING_QUIT("TD_pot_hybrid::cal_force_stress", "R_index not found in DMR");
            return;
        }
        const auto dtau = ucell->cal_dtau(i, j, image);
        const auto dR = ucell->cal_dtau(i, i, image);
        this->cal_force_IJR(i, j, paraV, dtau, dR, block->get_pointer(), &local(j, 0), &local(i, 0));
    };

    // Keep the same image order within one directed pair. The two endpoint
    // gradients use different origins, including for periodic self images.
    std::vector<AdjacentAtomInfo> neighbours(split ? ucell->nat : 0);
    module_rt::PositionPairs pairs;
    if (split)
    {
        for (int i = 0; i < ucell->nat; ++i)
        {
            auto& list = neighbours[i];
            prepare(i, list);
            for (int k = 0; k <= list.adj_num; ++k)
            {
                const int j = ucell->itia2iat(list.ntype[k], list.natom[k]);
                pairs.add(i, j, k, paraV->get_nrow_atom(i), paraV->get_ncol_atom(j));
            }
        }
    }
    const auto groups = pairs.take();
#pragma omp parallel
    {
        ModuleBase::matrix local(force.nr, force.nc);
        if (split)
        {
#pragma omp for schedule(dynamic, 1)
            for (int n = 0; n < static_cast<int>(groups.size()); ++n)
            {
                const auto& g = groups[n];
                for (int k : g.images)
                {
                    accumulate(g.row, g.column, neighbours[g.row].box[k], local);
                }
            }
        }
        else
        {
#pragma omp for schedule(dynamic)
            for (int i = 0; i < ucell->nat; ++i)
            {
                AdjacentAtomInfo list;
                prepare(i, list);
                for (int k = 0; k <= list.adj_num; ++k)
                {
                    const int j = ucell->itia2iat(list.ntype[k], list.natom[k]);
                    accumulate(i, j, list.box[k], local);
                }
            }
        }
#pragma omp critical
        {
            force += local;
        }
    }

    if (cal_force)
    {
#ifdef __MPI
        // sum up the occupation matrix
        Parallel_Reduce::reduce_all(force.c, force.nr * force.nc);
#endif
        // for (int i = 0; i < force.nr * force.nc; i++)
        // {
        //     force.c[i] *= 2.0;
        // }
    }
}
template <typename TK, typename TR>
void TD_pot_hybrid<OperatorLCAO<TK, TR>>::cal_force_IJR(const int& iat1,
                                                        const int& iat2,
                                                        const Parallel_Orbitals* paraV,
                                                        const ModuleBase::Vector3<double>& dtau,
                                                        const ModuleBase::Vector3<double>& dR,
                                                        TR* dmR_pointer,
                                                        double* force1,
                                                        double* force2)
{
    // ---------------------------------------------
    // get info of orbitals of atom1 and atom2 from ucell
    // ---------------------------------------------
    int T1;
    int I1;
    this->ucell->iat2iait(iat1, &I1, &T1);
    int T2;
    int I2;
    this->ucell->iat2iait(iat2, &I2, &T2);
    Atom& atom1 = this->ucell->atoms[T1];
    Atom& atom2 = this->ucell->atoms[T2];

    const int* iw2l1 = atom1.iw2l.data();
    const int* iw2n1 = atom1.iw2n.data();
    const int* iw2m1 = atom1.iw2m.data();
    const int* iw2l2 = atom2.iw2l.data();
    const int* iw2n2 = atom2.iw2n.data();
    const int* iw2m2 = atom2.iw2m.data();

    // ---------------------------------------------
    // calculate the Ekinetic matrix for each pair of orbitals
    // ---------------------------------------------
    auto row_indexes = paraV->get_indexes_row(iat1);
    auto col_indexes = paraV->get_indexes_col(iat2);
    const int npol = this->ucell->get_npol();
    const ModuleBase::Vector3<double>& tau1 = this->ucell->get_tau(iat1);
    const ModuleBase::Vector3<double> tau2 = tau1 + dtau;
    for (int iw1l = 0; iw1l < row_indexes.size(); iw1l++)
    {
        const int iw1 = row_indexes[iw1l] / npol;
        const int L1 = iw2l1[iw1];
        const int N1 = iw2n1[iw1];
        const int m1 = iw2m1[iw1];

        for (int iw2l = 0; iw2l < col_indexes.size(); iw2l++)
        {
            // The electric dipole operator is spin diagonal. For spinors the
            // input is the full, phase-dressed spin block, not Pauli components.
            const int spin1 = row_indexes[iw1l] % npol;
            const int spin2 = col_indexes[iw2l] % npol;
            const int offset = iw1l * col_indexes.size() + iw2l;
            if (spin1 != spin2)
            {
                continue;
            }
            const double charge = std::real(dmR_pointer[offset]);
            const int iw2 = col_indexes[iw2l] / npol;
            const int L2 = iw2l2[iw2];
            const int N2 = iw2n2[iw2];
            const int m2 = iw2m2[iw2];
            
            ModuleBase::Vector3<double> tmp_grad = r_calculator->get_psi_r_gradpsi(tau1 * this->ucell->lat0, T1, L1, m1, N1, tau2 * this->ucell->lat0, T2, L2, m2, N2, Et, dR * this->ucell->lat0);
            ModuleBase::Vector3<double> tmp_grad1 = r_calculator->get_psi_r_gradpsi(tau2 * this->ucell->lat0, T2, L2, m2, N2, tau1 * this->ucell->lat0, T1, L1, m1, N1, Et, dR * this->ucell->lat0);

            for(int i = 0; i < 3; i++)
            {
                force1[i] -= charge * tmp_grad[i];
                force2[i] -= charge * tmp_grad1[i];
            }
        }
    }
}
// explicit member function instantiations for cal_force_stress
template void TD_pot_hybrid<OperatorLCAO<double, double>>::cal_force_stress(
    const bool cal_force, const HContainer<double>* dmR, ModuleBase::matrix& force);
template void TD_pot_hybrid<OperatorLCAO<std::complex<double>, double>>::cal_force_stress(
    const bool cal_force, const HContainer<double>* dmR, ModuleBase::matrix& force);
template void TD_pot_hybrid<OperatorLCAO<std::complex<double>, std::complex<double>>>::cal_force_stress(
    const bool cal_force, const HContainer<std::complex<double>>* dmR, ModuleBase::matrix& force);

// Explicit member function instantiations for the supported density types.
template void TD_pot_hybrid<OperatorLCAO<double, double>>::cal_force_IJR(
    const int& iat1, const int& iat2,
    const Parallel_Orbitals* paraV,
    const ModuleBase::Vector3<double>& dtau,
    const ModuleBase::Vector3<double>& dR,
    double* dmR_pointer,
    double* force1, double* force2);
template void TD_pot_hybrid<OperatorLCAO<std::complex<double>, double>>::cal_force_IJR(
    const int& iat1, const int& iat2,
    const Parallel_Orbitals* paraV,
    const ModuleBase::Vector3<double>& dtau,
    const ModuleBase::Vector3<double>& dR,
    double* dmR_pointer,
    double* force1, double* force2);

template void TD_pot_hybrid<OperatorLCAO<std::complex<double>, std::complex<double>>>::cal_force_IJR(
    const int& iat1, const int& iat2,
    const Parallel_Orbitals* paraV,
    const ModuleBase::Vector3<double>& dtau,
    const ModuleBase::Vector3<double>& dR,
    std::complex<double>* dmR_pointer,
    double* force1, double* force2);

}// namespace hamilt
