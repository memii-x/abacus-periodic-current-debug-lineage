#include "unk_overlap_lcao.h"
#include "source_base/parallel_comm.h" // use POOL_WORLD, etc.
#include "source_io/module_parameter/parameter.h"
#include "ctime"
#include "source_base/module_external/scalapack_connector.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_lcao/module_rt/td_info.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <sstream>
#ifdef ABACUS_BERRY_DIAGNOSTICS
#include "berryphase_diagnostics.h"
#include "source_io/module_wannier/fR_overlap.h"
#endif
#include "berryphase_lcao_determinant.h"

unkOverlap_lcao::unkOverlap_lcao()
{
}

unkOverlap_lcao::~unkOverlap_lcao()
{
}

void unkOverlap_lcao::initialize_second_position_moment_orbitals(const LCAO_Orbitals& orb)
{
    // Use the longest available radial mesh.  The auxiliary r^2 channels are
    // shared by every atom type, so choosing the first type would silently
    // truncate moments for a later species with a larger cutoff.
    int reference_type = 0;
    for (int type = 1; type < orb.get_ntype(); ++type)
    {
        if (orb.Phi[type].PhiLN(0, 0).getNr() > orb.Phi[reference_type].PhiLN(0, 0).getNr())
        {
            reference_type = type;
        }
    }
    const Numerical_Orbital_Lm& reference = orb.Phi[reference_type].PhiLN(0, 0);

    // Rebuild every row/column orbital on the same optional mesh as the
    // r^2 auxiliary channels.  Orb21's Fourier convolution assumes that both
    // input orbitals expose the same k-grid; changing only the auxiliary
    // orbital would otherwise read past the original Psi_k2 array.
    this->moment_orbitals_.clear();
    this->moment_orbitals_.resize(static_cast<std::size_t>(orb.get_ntype()));
    for (int type = 0; type < orb.get_ntype(); ++type)
    {
        auto& type_copies = this->moment_orbitals_[static_cast<std::size_t>(type)];
        type_copies.resize(static_cast<std::size_t>(orb.Phi[type].getLmax() + 1));
        for (int L = 0; L <= orb.Phi[type].getLmax(); ++L)
        {
            auto& copies = type_copies[static_cast<std::size_t>(L)];
            copies.resize(static_cast<std::size_t>(orb.Phi[type].getNchi(L)));
            for (int N = 0; N < orb.Phi[type].getNchi(L); ++N)
            {
                const Numerical_Orbital_Lm& source = orb.Phi[type].PhiLN(L, N);
                copies[static_cast<std::size_t>(N)].set_orbital_info(
                    source.getLabel(),
                    source.getType(),
                    source.getL(),
                    source.getChi(),
                    source.getNr(),
                    source.getRab(),
                    source.getRadial(),
                    Numerical_Orbital_Lm::Psi_Type::Psi,
                    source.getPsi(),
                    this->moment_kmesh_,
                    source.getDk(),
                    source.getDruniform(),
                    false,
                    true,
                    PARAM.inp.cal_force);
            }
        }
    }

    this->orb_r2_radial_.resize(static_cast<std::size_t>(reference.getNr()));
    for (int ir = 0; ir < reference.getNr(); ++ir)
    {
        const double radius = reference.getRadial(ir);
        this->orb_r2_radial_[static_cast<std::size_t>(ir)] = radius * radius;
    }

    this->orb_r2_scalar.set_orbital_info(reference.getLabel(),
                                         reference.getType(),
                                         0,
                                         1,
                                         reference.getNr(),
                                         reference.getRab(),
                                         reference.getRadial(),
                                         Numerical_Orbital_Lm::Psi_Type::Psi,
                                         this->orb_r2_radial_.data(),
                                         this->moment_kmesh_,
                                         reference.getDk(),
                                         reference.getDruniform(),
                                         false,
                                         true,
                                         PARAM.inp.cal_force);
    this->orb_r2_tensor.set_orbital_info(reference.getLabel(),
                                         reference.getType(),
                                         2,
                                         1,
                                         reference.getNr(),
                                         reference.getRab(),
                                         reference.getRadial(),
                                         Numerical_Orbital_Lm::Psi_Type::Psi,
                                         this->orb_r2_radial_.data(),
                                         this->moment_kmesh_,
                                         reference.getDk(),
                                         reference.getDruniform(),
                                         false,
                                         true,
                                         PARAM.inp.cal_force);

    if (this->link_order_ >= 3)
    {
        this->orb_r3_radial_.resize(static_cast<std::size_t>(reference.getNr()));
        for (int ir = 0; ir < reference.getNr(); ++ir)
        {
            const double radius = reference.getRadial(ir);
            this->orb_r3_radial_[static_cast<std::size_t>(ir)] = radius * radius * radius;
        }

        this->orb_r3_vector.set_orbital_info(reference.getLabel(),
                                             reference.getType(),
                                             1,
                                             1,
                                             reference.getNr(),
                                             reference.getRab(),
                                             reference.getRadial(),
                                             Numerical_Orbital_Lm::Psi_Type::Psi,
                                             this->orb_r3_radial_.data(),
                                             this->moment_kmesh_,
                                             reference.getDk(),
                                             reference.getDruniform(),
                                             false,
                                             true,
                                             PARAM.inp.cal_force);
        this->orb_r3_tensor.set_orbital_info(reference.getLabel(),
                                             reference.getType(),
                                             3,
                                             1,
                                             reference.getNr(),
                                             reference.getRab(),
                                             reference.getRadial(),
                                             Numerical_Orbital_Lm::Psi_Type::Psi,
                                             this->orb_r3_radial_.data(),
                                             this->moment_kmesh_,
                                             reference.getDk(),
                                             reference.getDruniform(),
                                             false,
                                             true,
                                             PARAM.inp.cal_force);
    }
}

void unkOverlap_lcao::initialize_second_position_moment_integrals(const UnitCell& ucell,
                                                                  const LCAO_Orbitals& orb)
{
    for (int TA = 0; TA < ucell.ntype; ++TA)
    {
        for (int TB = 0; TB < ucell.ntype; ++TB)
        {
            for (int LA = 0; LA <= orb.Phi[TA].getLmax(); ++LA)
            {
                for (int NA = 0; NA < orb.Phi[TA].getNchi(LA); ++NA)
                {
                    for (int LB = 0; LB <= orb.Phi[TB].getLmax(); ++LB)
                    {
                        for (int NB = 0; NB < orb.Phi[TB].getNchi(LB); ++NB)
                        {
                            center2_orb21_r2_scalar[TA][TB][LA][NA][LB].insert(
                                std::make_pair(NB,
                                               Center2_Orb::Orb21(moment_orbitals_[TA][LA][NA],
                                                                  orb_r2_scalar,
                                                                  moment_orbitals_[TB][LB][NB],
                                                                  psb_,
                                                                  MGT)));
                            center2_orb21_r2_tensor[TA][TB][LA][NA][LB].insert(
                                std::make_pair(NB,
                                               Center2_Orb::Orb21(moment_orbitals_[TA][LA][NA],
                                                                  orb_r2_tensor,
                                                                  moment_orbitals_[TB][LB][NB],
                                                                  psb_,
                                                                  MGT)));
                        }
                    }
                }
            }
        }
    }

    for (auto& co1 : center2_orb21_r2_scalar)
    {
        for (auto& co2 : co1.second)
        {
            for (auto& co3 : co2.second)
            {
                for (auto& co4 : co3.second)
                {
                    for (auto& co5 : co4.second)
                    {
                        for (auto& co6 : co5.second)
                        {
                            co6.second.init_radial_table();
                        }
                    }
                }
            }
        }
    }
    for (auto& co1 : center2_orb21_r2_tensor)
    {
        for (auto& co2 : co1.second)
        {
            for (auto& co3 : co2.second)
            {
                for (auto& co4 : co3.second)
                {
                    for (auto& co5 : co4.second)
                    {
                        for (auto& co6 : co5.second)
                        {
                            co6.second.init_radial_table();
                        }
                    }
                }
            }
        }
    }

    if (this->link_order_ >= 3)
    {
        for (int TA = 0; TA < ucell.ntype; ++TA)
        {
            for (int TB = 0; TB < ucell.ntype; ++TB)
            {
                for (int LA = 0; LA <= orb.Phi[TA].getLmax(); ++LA)
                {
                    for (int NA = 0; NA < orb.Phi[TA].getNchi(LA); ++NA)
                    {
                        for (int LB = 0; LB <= orb.Phi[TB].getLmax(); ++LB)
                        {
                            for (int NB = 0; NB < orb.Phi[TB].getNchi(LB); ++NB)
                            {
                                center2_orb21_r3_vector[TA][TB][LA][NA][LB].insert(
                                    std::make_pair(NB,
                                                   Center2_Orb::Orb21(moment_orbitals_[TA][LA][NA],
                                                                      orb_r3_vector,
                                                                      moment_orbitals_[TB][LB][NB],
                                                                      psb_,
                                                                      MGT)));
                                center2_orb21_r3_tensor[TA][TB][LA][NA][LB].insert(
                                    std::make_pair(NB,
                                                   Center2_Orb::Orb21(moment_orbitals_[TA][LA][NA],
                                                                      orb_r3_tensor,
                                                                      moment_orbitals_[TB][LB][NB],
                                                                      psb_,
                                                                      MGT)));
                            }
                        }
                    }
                }
            }
        }

        for (auto& co1 : center2_orb21_r3_vector)
        {
            for (auto& co2 : co1.second)
            {
                for (auto& co3 : co2.second)
                {
                    for (auto& co4 : co3.second)
                    {
                        for (auto& co5 : co4.second)
                        {
                            for (auto& co6 : co5.second)
                            {
                                co6.second.init_radial_table();
                            }
                        }
                    }
                }
            }
        }
        for (auto& co1 : center2_orb21_r3_tensor)
        {
            for (auto& co2 : co1.second)
            {
                for (auto& co3 : co2.second)
                {
                    for (auto& co4 : co3.second)
                    {
                        for (auto& co5 : co4.second)
                        {
                            for (auto& co6 : co5.second)
                            {
                                co6.second.init_radial_table();
                            }
                        }
                    }
                }
            }
        }
    }
}

void unkOverlap_lcao::init(const UnitCell& ucell,
                           const int nkstot, 
                           const LCAO_Orbitals& orb)
{
#ifdef ABACUS_BERRY_DIAGNOSTICS
    this->orbital_basis_ = &orb;
#endif
    const char* link_order_env = std::getenv("ABACUS_BERRY_LINK_ORDER");
    this->link_order_ = 1;
    if (link_order_env != nullptr && link_order_env[1] == '\0')
    {
        if (link_order_env[0] == '2')
        {
            this->link_order_ = 2;
        }
        else if (link_order_env[0] == '3')
        {
            this->link_order_ = 3;
        }
    }
    this->moment_kmesh_factor_ = 1;
    if (this->link_order_ >= 2)
    {
        const char* factor_env = std::getenv("ABACUS_BERRY_MOMENT_KMESH_FACTOR");
        if (factor_env != nullptr)
        {
            const int requested_factor = std::atoi(factor_env);
            if (requested_factor >= 1 && requested_factor <= 8)
            {
                this->moment_kmesh_factor_ = requested_factor;
            }
            else
            {
                GlobalV::ofs_running << " WARNING: ABACUS_BERRY_MOMENT_KMESH_FACTOR="
                                     << factor_env << " is outside the supported range [1, 8];"
                                     << " using factor=1" << std::endl;
            }
        }
    }
    GlobalV::ofs_running << " BERRY_LINK_ORDER active=" << this->link_order_ << std::endl;
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (this->exact_link_reference_requested() && GlobalV::MY_RANK == 0)
    {
        GlobalV::ofs_running << " BERRY_EXACT_LINK_REFERENCE active=1 limit="
                             << this->exact_link_reference_limit() << " direction="
                             << this->exact_link_reference_direction() << " radial_grid=400 lebedev_degree=302"
                             << std::endl;
    }
#endif
    const int ntype = orb.get_ntype();
    int lmax_orb = -1;
    for (int it = 0; it < ntype; it++)
    {
        lmax_orb = std::max(lmax_orb, orb.Phi[it].getLmax());
    }
    const double dr = orb.get_dR();
    const double dk = orb.get_dk();
    const long long base_kmesh = static_cast<long long>(orb.get_kmesh());
    const long long requested_moment_kmesh = base_kmesh * this->moment_kmesh_factor_
                                             - static_cast<long long>(this->moment_kmesh_factor_ - 1);
    this->moment_kmesh_ = static_cast<int>(std::max(1LL, requested_moment_kmesh));
    const int kmesh = static_cast<int>(std::max(base_kmesh * 4 + 1, static_cast<long long>(this->moment_kmesh_)));
    int Rmesh = static_cast<int>(orb.get_Rmax() / dr) + 4;
    Rmesh += 1 - Rmesh % 2;

    const int auxiliary_lmax = this->link_order_ >= 3 ? 3 : (this->link_order_ >= 2 ? 2 : 1);
    const int Lmax = lmax_orb + auxiliary_lmax;
    const int Lmax_used = 2 * lmax_orb + auxiliary_lmax;
    Center2_Orb::init_Table_Spherical_Bessel(Lmax_used,
                                             dr,
                                             dk,
                                             kmesh,
                                             Rmesh,
                                             psb_);

    ModuleBase::Ylm::set_coefficients();

    MGT.init_Gaunt_CH(Lmax);
    MGT.init_Gaunt(Lmax);

    const int T = 0;                                           // any selected element type
    orb_r.set_orbital_info(orb.Phi[T].PhiLN(0, 0).getLabel(),  // atom label
                           T,                                  // atom type
                           1,                                  // angular momentum L
                           1,                                  // number of orbitals of this L , just N
                           orb.Phi[T].PhiLN(0, 0).getNr(),     // number of radial mesh
                           orb.Phi[T].PhiLN(0, 0).getRab(),    // the mesh interval in radial mesh
                           orb.Phi[T].PhiLN(0, 0).getRadial(), // radial mesh value(a.u.)
                           Numerical_Orbital_Lm::Psi_Type::Psi,
                           orb.Phi[T].PhiLN(0, 0).getRadial(), // radial wave function
                           this->link_order_ >= 2 ? this->moment_kmesh_ : orb.Phi[T].PhiLN(0, 0).getNk(),
                           orb.Phi[T].PhiLN(0, 0).getDk(),
                           orb.Phi[T].PhiLN(0, 0).getDruniform(),
                           false,
                           true,
                           PARAM.inp.cal_force);
    if (this->link_order_ >= 2)
    {
        GlobalV::ofs_running << " BERRY_MOMENT_KMESH factor=" << this->moment_kmesh_factor_
                             << " base=" << orb.get_kmesh() << " auxiliary=" << this->moment_kmesh_ << std::endl;
        this->initialize_second_position_moment_orbitals(orb);
    }

    // The overlap data and its derived local cache are rebuilt by the
    // cal_R_number/cal_orb_overlap lifecycle below.  Keeping the orbital
    // indices once avoids repeating a linear global-index walk in every
    // matrix element.
    this->kpoints_number = nkstot;
    this->invalidate_overlap_cache();
    this->build_orbital_index(ucell);

    for (int TA = 0; TA < ucell.ntype; TA++)
    {
        for (int TB = 0; TB < ucell.ntype; TB++)
        {
            for (int LA = 0; LA <= orb.Phi[TA].getLmax(); LA++)
            {
                for (int NA = 0; NA < orb.Phi[TA].getNchi(LA); ++NA)
                {
                    for (int LB = 0; LB <= orb.Phi[TB].getLmax(); ++LB)
                    {
                        for (int NB = 0; NB < orb.Phi[TB].getNchi(LB); ++NB)
                        {
                            const Numerical_Orbital_Lm& row_orbital = this->link_order_ >= 2
                                                                            ? this->moment_orbitals_[TA][LA][NA]
                                                                            : orb.Phi[TA].PhiLN(LA, NA);
                            const Numerical_Orbital_Lm& column_orbital = this->link_order_ >= 2
                                                                               ? this->moment_orbitals_[TB][LB][NB]
                                                                               : orb.Phi[TB].PhiLN(LB, NB);
                            center2_orb11[TA][TB][LA][NA][LB].insert(
                                std::make_pair(NB,
                                               Center2_Orb::Orb11(row_orbital,
                                                                  column_orbital,
                                                                  psb_,
                                                                  MGT)));
                        }
                    }
                }
            }
        }
    }

    for (int TA = 0; TA < ucell.ntype; TA++)
    {
        for (int TB = 0; TB < ucell.ntype; TB++)
        {
            for (int LA = 0; LA <= orb.Phi[TA].getLmax(); LA++)
            {
                for (int NA = 0; NA < orb.Phi[TA].getNchi(LA); ++NA)
                {
                    for (int LB = 0; LB <= orb.Phi[TB].getLmax(); ++LB)
                    {
                        for (int NB = 0; NB < orb.Phi[TB].getNchi(LB); ++NB)
                        {
                            const Numerical_Orbital_Lm& row_orbital = this->link_order_ >= 2
                                                                            ? this->moment_orbitals_[TA][LA][NA]
                                                                            : orb.Phi[TA].PhiLN(LA, NA);
                            const Numerical_Orbital_Lm& column_orbital = this->link_order_ >= 2
                                                                               ? this->moment_orbitals_[TB][LB][NB]
                                                                               : orb.Phi[TB].PhiLN(LB, NB);
                            center2_orb21_r[TA][TB][LA][NA][LB].insert(
                                std::make_pair(NB,
                                               Center2_Orb::Orb21(row_orbital,
                                                                  orb_r,
                                                                  column_orbital,
                                                                  psb_,
                                                                  MGT)));
                        }
                    }
                }
            }
        }
    }

    if (this->link_order_ >= 2)
    {
        this->initialize_second_position_moment_integrals(ucell, orb);
    }

    for (auto& co1: center2_orb11) 
	{
		for (auto& co2: co1.second) 
		{
			for (auto& co3: co2.second) 
			{
				for (auto& co4: co3.second) 
				{
					for (auto& co5: co4.second) 
					{
						for (auto& co6: co5.second) 
						{
							co6.second.init_radial_table();
						}
					}
				}
			}
		}
	}

	for (auto& co1: center2_orb21_r) 
	{
		for (auto& co2: co1.second) 
		{
			for (auto& co3: co2.second) 
			{
				for (auto& co4: co3.second) 
				{
					for (auto& co5: co4.second) 
					{
						for (auto& co6: co5.second) 
						{
							co6.second.init_radial_table();
						}
					}
				}
			}
		}
	}

	rcut_orb_.resize(orb.get_ntype());
	for (int it = 0; it < orb.get_ntype(); ++it) 
	{
		rcut_orb_[it] = orb.Phi[it].getRcut();
	}

    return;
}

int unkOverlap_lcao::iw2it(const UnitCell& ucell, int iw)
{
    int ic = 0;
    int type = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            for (int L = 0; L < ucell.atoms[it].nwl + 1; L++)
            {
                for (int N = 0; N < ucell.atoms[it].l_nchi[L]; N++)
                {
                    for (int i = 0; i < (2 * L + 1); i++)
                    {
                        if (ic == iw)
                        {
                            type = it;
                        }
                        ic++;
                    }
                }
            }
        }
    }
    return type;
}

int unkOverlap_lcao::iw2ia(const UnitCell& ucell,int iw)
{
    int ic = 0;
    int na = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            for (int L = 0; L < ucell.atoms[it].nwl + 1; L++)
            {
                for (int N = 0; N < ucell.atoms[it].l_nchi[L]; N++)
                {
                    for (int i = 0; i < (2 * L + 1); i++)
                    {
                        if (ic == iw)
                        {
                            na = ia;
                        }
                        ic++;
                    }
                }
            }
        }
    }
    return na;
}

int unkOverlap_lcao::iw2iL(const UnitCell& ucell, int iw)
{
    int ic = 0;
    int iL = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            for (int L = 0; L < ucell.atoms[it].nwl + 1; L++)
            {
                for (int N = 0; N < ucell.atoms[it].l_nchi[L]; N++)
                {
                    for (int i = 0; i < (2 * L + 1); i++)
                    {
                        if (ic == iw)
                        {
                            iL = L;
                        }
                        ic++;
                    }
                }
            }
        }
    }
    return iL;
}

int unkOverlap_lcao::iw2iN(const UnitCell& ucell,int iw)
{
    int ic, iN;
    ic = 0;
    iN = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            for (int L = 0; L < ucell.atoms[it].nwl + 1; L++)
            {
                for (int N = 0; N < ucell.atoms[it].l_nchi[L]; N++)
                {
                    for (int i = 0; i < (2 * L + 1); i++)
                    {
                        if (ic == iw)
                        {
                            iN = N;
                        }
                        ic++;
                    }
                }
            }
        }
    }
    return iN;
}

int unkOverlap_lcao::iw2im(const UnitCell& ucell, int iw)
{
    int ic = 0;
    int im = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            for (int L = 0; L < ucell.atoms[it].nwl + 1; L++)
            {
                for (int N = 0; N < ucell.atoms[it].l_nchi[L]; N++)
                {
                    for (int i = 0; i < (2 * L + 1); i++)
                    {
                        if (ic == iw)
                        {
                            im = i;
                        }
                        ic++;
                    }
                }
            }
        }
    }
    return im;
}

// search for the nearest neighbor atoms
void unkOverlap_lcao::cal_R_number(const UnitCell& ucell, const Grid_Driver& gd)
{
#ifdef ABACUS_BERRY_DIAGNOSTICS
    this->grid_driver_ = &gd;
#endif
    // The number of overlaps between atomic orbitals 1 and atomic orbitals 2,
    // or the number of R, is empty when there is no overlap
    this->invalidate_overlap_cache();
    // The global orbital ordering follows the current cell's atom/orbital
    // layout.  Rebuild this compact index at the structural rebuild boundary,
    // even when the total number of orbitals happens to be unchanged.
    this->build_orbital_index(ucell);
    const std::size_t nlocal = static_cast<std::size_t>(PARAM.globalv.nlocal);
    orb1_orb2_R.assign(nlocal, std::vector<std::vector<ModuleBase::Vector3<double>>>(nlocal));

    ModuleBase::Vector3<double> tau1, tau2, dtau;
    for (int T1 = 0; T1 < ucell.ntype; ++T1)
    {
        Atom* atom1 = &ucell.atoms[T1];
        for (int I1 = 0; I1 < atom1->na; ++I1)
        {
            tau1 = atom1->tau[I1];
            gd.Find_atom(ucell, tau1, T1, I1);

            for (int ad = 0; ad < gd.getAdjacentNum() + 1; ++ad)
            {
                const int T2 = gd.getType(ad);
                const int I2 = gd.getNatom(ad);
                Atom* atom2 = &ucell.atoms[T2];
                const double R_direct_x = (double)gd.getBox(ad).x;
                const double R_direct_y = (double)gd.getBox(ad).y;
                const double R_direct_z = (double)gd.getBox(ad).z;

                tau2 = gd.getAdjacentTau(ad);
                dtau = tau2 - tau1;
                double distance = dtau.norm() * ucell.lat0;
                double rcut = rcut_orb_[T1] + rcut_orb_[T2];
                if (distance < rcut - 1.0e-15)
                {
                    // translate: the unit of R_car is ucell.lat0
                    ModuleBase::Vector3<double> R_car = R_direct_x * ucell.a1 + R_direct_y * ucell.a2
                                                        + R_direct_z * ucell.a3;

                    for (int iw1 = 0; iw1 < atom1->nw; iw1++)
                    {
                        int orb_index_in_NLOCAL_1 = ucell.itiaiw2iwt(T1, I1, iw1);
                        for (int iw2 = 0; iw2 < atom2->nw; iw2++)
                        {
                            int orb_index_in_NLOCAL_2 = ucell.itiaiw2iwt(T2, I2, iw2);
                            orb1_orb2_R[orb_index_in_NLOCAL_1][orb_index_in_NLOCAL_2].push_back(R_car);
                        } // end iw2

                    } // end iw1
                }

            } //  end ad

        } // end I1

    } // end T1

    return;
}

void unkOverlap_lcao::cal_orb_overlap(const UnitCell& ucell)
{
    // cal_orb_overlap is the numerical-data rebuild boundary.  Invalidate
    // pointers into the old vectors before replacing them, then capture the
    // geometry that makes the resulting R/integral data valid.
    this->invalidate_overlap_cache();
    const std::size_t nlocal = static_cast<std::size_t>(PARAM.globalv.nlocal);
    this->build_orbital_index(ucell);
    psi_psi.assign(nlocal, std::vector<std::vector<double>>(nlocal));
    psi_r_psi.assign(nlocal, std::vector<std::vector<ModuleBase::Vector3<double>>>(nlocal));
    if (this->link_order_ >= 2)
    {
        psi_rr_psi.assign(nlocal, std::vector<std::vector<SecondPositionMoment>>(nlocal));
    }
    else
    {
        psi_rr_psi.clear();
    }
    if (this->link_order_ >= 3)
    {
        psi_rrr_psi.assign(nlocal, std::vector<std::vector<ThirdPositionMoment>>(nlocal));
    }
    else
    {
        psi_rrr_psi.clear();
    }

    ModuleBase::Vector3<double> origin_point(0.0, 0.0, 0.0);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    static const bool moment_probe_requested = []() {
        const char* value = std::getenv("ABACUS_BERRY_MOMENT_PROBE");
        return value != nullptr && (value[0] == '1' || value[0] == 'y' || value[0] == 'Y');
    }();
    static const int moment_probe_l1 = []() {
        const char* value = std::getenv("ABACUS_BERRY_MOMENT_PROBE_L1");
        return value == nullptr ? 0 : std::atoi(value);
    }();
    static const int moment_probe_l2 = []() {
        const char* value = std::getenv("ABACUS_BERRY_MOMENT_PROBE_L2");
        return value == nullptr ? 0 : std::atoi(value);
    }();
    static const int moment_probe_m1 = []() {
        const char* value = std::getenv("ABACUS_BERRY_MOMENT_PROBE_M1");
        return value == nullptr ? 0 : std::atoi(value);
    }();
    static const int moment_probe_m2 = []() {
        const char* value = std::getenv("ABACUS_BERRY_MOMENT_PROBE_M2");
        return value == nullptr ? 0 : std::atoi(value);
    }();
    static int moment_probe_count = 0;
    static bool moment_probe_zero_emitted = false;
#endif

    for (int iw1 = 0; iw1 < PARAM.globalv.nlocal; iw1++)
    {
        for (int iw2 = 0; iw2 < PARAM.globalv.nlocal; iw2++)
        {
            // if ( !pv.in_this_processor(iw1,iw2) ) continue;

            // iw1 and iw2 never have overlap
			if (orb1_orb2_R[iw1][iw2].empty()) 
			{
				continue;
			}

            const OrbitalInfo& info1 = orbital_info_[iw1];
            const OrbitalInfo& info2 = orbital_info_[iw2];
            const int atomType1 = info1.atom_type;
            const int ia1 = info1.atom_index;
            const int N1 = info1.radial_index;
            const int L1 = info1.angular_momentum;
            const int m1 = info1.magnetic_index;
            const int atomType2 = info2.atom_type;
            const int ia2 = info2.atom_index;
            const int N2 = info2.radial_index;
            const int L2 = info2.angular_momentum;
            const int m2 = info2.magnetic_index;

            for (int iR = 0; iR < orb1_orb2_R[iw1][iw2].size(); iR++)
            {
                ModuleBase::Vector3<double> r_distance
                    = (ucell.atoms[atomType2].tau[ia2] - ucell.atoms[atomType1].tau[ia1]
                       + orb1_orb2_R[iw1][iw2][iR])
                      * ucell.lat0;
                psi_psi[iw1][iw2].push_back(
                    center2_orb11[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(origin_point,
                                                                                       r_distance,
                                                                                       m1,
                                                                                       m2));

                double overlap_x = -1 * sqrt(ModuleBase::FOUR_PI / 3.0)
                                   * center2_orb21_r[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(origin_point,
                                                                                                          r_distance,
                                                                                                          m1,
                                                                                                          1,
                                                                                                          m2); // m = 1
                double overlap_y = -1 * sqrt(ModuleBase::FOUR_PI / 3.0)
                                   * center2_orb21_r[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(origin_point,
                                                                                                          r_distance,
                                                                                                          m1,
                                                                                                          2,
                                                                                                          m2); // m = -1
                double overlap_z = sqrt(ModuleBase::FOUR_PI / 3.0)
                                   * center2_orb21_r[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(origin_point,
                                                                                                          r_distance,
                                                                                                          m1,
                                                                                                          0,
                                                                                                          m2); // m =0
                ModuleBase::Vector3<double> overlap(overlap_x, overlap_y, overlap_z);

                psi_r_psi[iw1][iw2].push_back(overlap);

                if (this->link_order_ >= 2)
                {
                    // The L=0/L=2 auxiliary channels are r^2 Y_lm in the
                    // real-harmonic convention used by Ylm::rl_sph_harm.
                    // Convert them to Cartesian (xx, xy, xz, yy, yz, zz)
                    // moments before the relative-coordinate Taylor term.
                    const double scalar = std::sqrt(ModuleBase::FOUR_PI)
                                           * center2_orb21_r2_scalar[atomType1][atomType2][L1][N1][L2]
                                                 .at(N2)
                                                 .cal_overlap(origin_point, r_distance, m1, 0, m2);
                    const double tensor_20
                        = center2_orb21_r2_tensor[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(
                            origin_point, r_distance, m1, 0, m2);
                    const double tensor_21
                        = center2_orb21_r2_tensor[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(
                            origin_point, r_distance, m1, 1, m2);
                    const double tensor_2m1
                        = center2_orb21_r2_tensor[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(
                            origin_point, r_distance, m1, 2, m2);
                    const double tensor_22
                        = center2_orb21_r2_tensor[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(
                            origin_point, r_distance, m1, 3, m2);
                    const double tensor_2m2
                        = center2_orb21_r2_tensor[atomType1][atomType2][L1][N1][L2].at(N2).cal_overlap(
                            origin_point, r_distance, m1, 4, m2);

                    const SecondPositionMoment second = berryphase_lcao::cartesian_second_position_moment(
                        scalar, tensor_20, tensor_21, tensor_2m1, tensor_22, tensor_2m2);
                    psi_rr_psi[iw1][iw2].push_back(second);
                    if (this->link_order_ >= 3)
                    {
                        std::array<double, 3> third_vector{};
                        // Keep the raw L=1 spherical channels here.  The
                        // Cartesian conversion below applies the Y_lm
                        // normalization and signs together with the L=3
                        // channels; applying the first-moment conversion
                        // factors here would double-count them.
                        third_vector[0] = center2_orb21_r3_vector[atomType1][atomType2][L1][N1][L2]
                                              .at(N2)
                                              .cal_overlap(origin_point, r_distance, m1, 0, m2);
                        third_vector[1] = center2_orb21_r3_vector[atomType1][atomType2][L1][N1][L2]
                                              .at(N2)
                                              .cal_overlap(origin_point, r_distance, m1, 1, m2);
                        third_vector[2] = center2_orb21_r3_vector[atomType1][atomType2][L1][N1][L2]
                                              .at(N2)
                                              .cal_overlap(origin_point, r_distance, m1, 2, m2);

                        std::array<double, 7> third_tensor{};
                        for (int channel = 0; channel < 7; ++channel)
                        {
                            third_tensor[static_cast<std::size_t>(channel)]
                                = center2_orb21_r3_tensor[atomType1][atomType2][L1][N1][L2]
                                      .at(N2)
                                      .cal_overlap(origin_point, r_distance, m1, channel, m2);
                        }
                        psi_rrr_psi[iw1][iw2].push_back(
                            berryphase_lcao::cartesian_third_position_moment(third_vector, third_tensor));
                    }
#ifdef ABACUS_BERRY_DIAGNOSTICS
                    const bool zero_separation = r_distance.norm() <= 1.0e-12;
                    // Use a non-negligible computed overlap instead of
                    // aggregate cutoff metadata, which may be a conservative
                    // sum of radii.  This keeps the small reference fixture
                    // focused on well-conditioned two-centre pairs.
                    const bool within_probe_cutoff = zero_separation
                                                     || std::abs(psi_psi[iw1][iw2].back()) > 1.0e-3;
                    const bool selected_probe = zero_separation ? !moment_probe_zero_emitted : moment_probe_count < 4;
                    if (moment_probe_requested && GlobalV::MY_RANK == 0 && L1 == moment_probe_l1
                        && L2 == moment_probe_l2 && m1 == moment_probe_m1 && m2 == moment_probe_m2
                        && within_probe_cutoff && selected_probe)
                    {
                        GlobalV::ofs_running << std::setprecision(17) << " BERRY_MOMENT_PROBE index="
                                             << moment_probe_count << " iw1=" << iw1 << " iw2=" << iw2
                                             << " atom1=" << atomType1 << " atom2=" << atomType2 << " L1=" << L1
                                             << " N1=" << N1 << " m1=" << m1 << " L2=" << L2 << " N2=" << N2
                                             << " m2=" << m2 << " R=(" << r_distance.x << "," << r_distance.y << ","
                                             << r_distance.z << ") S=" << psi_psi[iw1][iw2].back() << " T=("
                                             << overlap.x << "," << overlap.y << "," << overlap.z << ") rcut_sum="
                                             << (rcut_orb_[atomType1] + rcut_orb_[atomType2]) << " Q=(" << second[0]
                                             << "," << second[1]
                                             << "," << second[2] << "," << second[3] << "," << second[4] << ","
                                             << second[5] << ")";
                        if (this->link_order_ >= 3)
                        {
                            const ThirdPositionMoment& third = psi_rrr_psi[iw1][iw2].back();
                            GlobalV::ofs_running << " R3=(";
                            for (std::size_t component = 0; component < third.size(); ++component)
                            {
                                if (component != 0)
                                {
                                    GlobalV::ofs_running << ",";
                                }
                                GlobalV::ofs_running << third[component];
                            }
                            GlobalV::ofs_running << ")";
                        }
                        GlobalV::ofs_running << std::endl;
                        if (zero_separation)
                        {
                            moment_probe_zero_emitted = true;
                        }
                        else
                        {
                            ++moment_probe_count;
                        }
                    }
#endif
                }
            }
        }
    }

    this->capture_cell_geometry(ucell);
    return;
}

void unkOverlap_lcao::BerryWorkspace::resize(const std::size_t local_size,
                                             const int local_rows,
                                             const int block_size)
{
    midmatrix.resize(local_size);
    c_matrix.resize(local_size);
    out_matrix.resize(local_size);
    const long long pivot_length = static_cast<long long>(std::max(local_rows, 0))
                                   + static_cast<long long>(std::max(block_size, 0));
    const std::size_t pivot_size = static_cast<std::size_t>(std::max(1LL, pivot_length));
    ipiv.resize(pivot_size);
}

void unkOverlap_lcao::build_orbital_index(const UnitCell& ucell)
{
    const std::size_t nlocal = static_cast<std::size_t>(PARAM.globalv.nlocal);
    orbital_info_.assign(nlocal, OrbitalInfo());

    std::size_t iw = 0;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ++ia)
        {
            for (int L = 0; L < ucell.atoms[it].nwl + 1; ++L)
            {
                for (int N = 0; N < ucell.atoms[it].l_nchi[L]; ++N)
                {
                    for (int m = 0; m < 2 * L + 1; ++m)
                    {
                        if (iw < orbital_info_.size())
                        {
                            OrbitalInfo& info = orbital_info_[iw];
                            info.atom_type = it;
                            info.atom_index = ia;
                            info.angular_momentum = L;
                            info.radial_index = N;
                            info.magnetic_index = m;
                        }
                        ++iw;
                    }
                }
            }
        }
    }
}

void unkOverlap_lcao::invalidate_overlap_cache()
{
    ++overlap_generation_;
    this->invalidate_moment_contraction_cache();
    local_elements_.clear();
    local_phase_ids_.clear();
    phase_keys_.clear();
    phase_values_.clear();
    unique_translations_.clear();
    field_phase_arguments_.clear();
    local_cache_valid_ = false;
    phase_cache_valid_ = false;
    field_phase_cache_valid_ = false;
    geometry_cache_.valid = false;
}

bool unkOverlap_lcao::cell_geometry_matches(const UnitCell& ucell) const
{
    if (!geometry_cache_.valid || geometry_cache_.ntype != ucell.ntype || geometry_cache_.nat != ucell.nat
        || geometry_cache_.lat0 != ucell.lat0 || geometry_cache_.tpiba != ucell.tpiba
        || geometry_cache_.a1 != ucell.a1 || geometry_cache_.a2 != ucell.a2 || geometry_cache_.a3 != ucell.a3)
    {
        return false;
    }

    std::size_t atom_index = 0;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ++ia)
        {
            if (atom_index >= geometry_cache_.atom_tau.size() || geometry_cache_.atom_tau[atom_index] != ucell.atoms[it].tau[ia])
            {
                return false;
            }
            ++atom_index;
        }
    }
    return atom_index == geometry_cache_.atom_tau.size();
}

void unkOverlap_lcao::capture_cell_geometry(const UnitCell& ucell)
{
    geometry_cache_.valid = true;
    geometry_cache_.ntype = ucell.ntype;
    geometry_cache_.nat = ucell.nat;
    geometry_cache_.lat0 = ucell.lat0;
    geometry_cache_.tpiba = ucell.tpiba;
    geometry_cache_.a1 = ucell.a1;
    geometry_cache_.a2 = ucell.a2;
    geometry_cache_.a3 = ucell.a3;
    geometry_cache_.atom_tau.clear();
    geometry_cache_.atom_tau.reserve(static_cast<std::size_t>(ucell.nat));
    for (int it = 0; it < ucell.ntype; ++it)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ++ia)
        {
            geometry_cache_.atom_tau.push_back(ucell.atoms[it].tau[ia]);
        }
    }
}

bool unkOverlap_lcao::layout_matches(const Parallel_Orbitals& pv) const
{
    if (layout_owner_ != &pv || layout_nrow_ != pv.nrow || layout_ncol_ != pv.ncol
        || layout_nloc_ != static_cast<long long>(pv.nloc) || layout_block_size_ != pv.get_block_size()
        || layout_dim0_ != pv.get_dim0() || layout_dim1_ != pv.get_dim1()
        || layout_coord_row_ != pv.get_coord_row() || layout_coord_column_ != pv.get_coord_col())
    {
        return false;
    }
#ifdef __MPI
    for (std::size_t i = 0; i < layout_descriptor_.size(); ++i)
    {
        if (layout_descriptor_[i] != pv.desc[i])
        {
            return false;
        }
    }
#endif
    return true;
}

void unkOverlap_lcao::capture_layout(const Parallel_Orbitals& pv)
{
    layout_owner_ = &pv;
    layout_nrow_ = pv.nrow;
    layout_ncol_ = pv.ncol;
    layout_nloc_ = static_cast<long long>(pv.nloc);
    layout_block_size_ = pv.get_block_size();
    layout_dim0_ = pv.get_dim0();
    layout_dim1_ = pv.get_dim1();
    layout_coord_row_ = pv.get_coord_row();
    layout_coord_column_ = pv.get_coord_col();
#ifdef __MPI
    for (std::size_t i = 0; i < layout_descriptor_.size(); ++i)
    {
        layout_descriptor_[i] = pv.desc[i];
    }
#endif
}

bool unkOverlap_lcao::build_local_element_cache(const UnitCell& ucell, const Parallel_Orbitals& pv)
{
    this->invalidate_moment_contraction_cache();
    ++local_cache_epoch_;
    local_elements_.clear();
    local_phase_ids_.clear();
    phase_keys_.clear();
    phase_values_.clear();
    unique_translations_.clear();
    phase_cache_valid_ = false;
    field_phase_cache_valid_ = false;

    const std::size_t nlocal = static_cast<std::size_t>(PARAM.globalv.nlocal);
    if (orbital_info_.size() != nlocal || pv.nrow < 0 || pv.ncol < 0 || pv.nloc < 0
        || static_cast<long long>(pv.nrow) * static_cast<long long>(pv.ncol) != static_cast<long long>(pv.nloc)
        || orb1_orb2_R.size() != nlocal || psi_psi.size() != nlocal || psi_r_psi.size() != nlocal
        || (this->link_order_ >= 2 && psi_rr_psi.size() != nlocal)
        || (this->link_order_ >= 3 && psi_rrr_psi.size() != nlocal))
    {
        local_cache_valid_ = false;
        return false;
    }

    std::map<ModuleBase::Vector3<double>, std::size_t> translation_ids;
    std::map<PhaseKey, std::size_t> phase_ids;
    for (int ilc = 0; ilc < pv.ncol; ++ilc)
    {
        const int global_column = pv.local2global_col(ilc);
        if (global_column < 0 || static_cast<std::size_t>(global_column) >= nlocal)
        {
            local_cache_valid_ = false;
            return false;
        }
        for (int ilr = 0; ilr < pv.nrow; ++ilr)
        {
            const int global_row = pv.local2global_row(ilr);
            if (global_row < 0 || static_cast<std::size_t>(global_row) >= nlocal)
            {
                local_cache_valid_ = false;
                return false;
            }

            if (orb1_orb2_R[global_row].size() != nlocal || psi_psi[global_row].size() != nlocal
                || psi_r_psi[global_row].size() != nlocal
                || (this->link_order_ >= 2 && psi_rr_psi[global_row].size() != nlocal)
                || (this->link_order_ >= 3 && psi_rrr_psi[global_row].size() != nlocal))
            {
                local_cache_valid_ = false;
                return false;
            }

            const std::vector<ModuleBase::Vector3<double>>& translations = orb1_orb2_R[global_row][global_column];
            if (translations.empty())
            {
                continue;
            }
            const std::vector<double>& overlaps = psi_psi[global_row][global_column];
            const std::vector<ModuleBase::Vector3<double>>& position_overlaps = psi_r_psi[global_row][global_column];
            const std::vector<SecondPositionMoment>* second_position_overlaps = nullptr;
            if (this->link_order_ >= 2)
            {
                second_position_overlaps = &psi_rr_psi[global_row][global_column];
            }
            const std::vector<ThirdPositionMoment>* third_position_overlaps = nullptr;
            if (this->link_order_ >= 3)
            {
                third_position_overlaps = &psi_rrr_psi[global_row][global_column];
            }
            if (overlaps.size() < translations.size() || position_overlaps.size() < translations.size()
                || (second_position_overlaps != nullptr && second_position_overlaps->size() < translations.size())
                || (third_position_overlaps != nullptr && third_position_overlaps->size() < translations.size()))
            {
                local_cache_valid_ = false;
                return false;
            }

            LocalElement element;
            element.global_row = global_row;
            element.global_column = global_column;
            element.local_index = ilc * pv.nrow + ilr;
            element.translations = &translations;
            element.overlaps = &overlaps;
            element.position_overlaps = &position_overlaps;
            element.second_position_overlaps = second_position_overlaps;
            element.third_position_overlaps = third_position_overlaps;
            element.phase_offset = local_phase_ids_.size();
            local_elements_.push_back(element);

            for (std::size_t iR = 0; iR < translations.size(); ++iR)
            {
                const auto inserted = translation_ids.emplace(translations[iR], unique_translations_.size());
                if (inserted.second)
                {
                    unique_translations_.push_back(translations[iR]);
                }
                const OrbitalInfo& row_info = orbital_info_[global_row];
                PhaseKey phase_key;
                phase_key.atom_type = row_info.atom_type;
                phase_key.atom_index = row_info.atom_index;
                phase_key.translation_id = inserted.first->second;
                const auto phase_inserted = phase_ids.emplace(phase_key, phase_keys_.size());
                if (phase_inserted.second)
                {
                    phase_keys_.push_back(phase_key);
                }
                local_phase_ids_.push_back(phase_inserted.first->second);
            }
        }
    }

    phase_values_.assign(phase_keys_.size(), std::complex<double>(0.0, 0.0));
    capture_layout(pv);
    local_cache_generation_ = overlap_generation_;
    local_cache_valid_ = cell_geometry_matches(ucell);
    return local_cache_valid_;
}

bool unkOverlap_lcao::ensure_local_element_cache(const UnitCell& ucell, const Parallel_Orbitals& pv)
{
    if (!cell_geometry_matches(ucell))
    {
        return false;
    }
    if (!local_cache_valid_ || local_cache_generation_ != overlap_generation_ || !layout_matches(pv))
    {
        return this->build_local_element_cache(ucell, pv);
    }
    return true;
}

void unkOverlap_lcao::invalidate_moment_contraction_cache()
{
    moment_contraction_cache_valid_ = false;
    contracted_second_moments_.clear();
    contracted_third_moments_.clear();
}

bool unkOverlap_lcao::ensure_moment_contraction_cache(const ModuleBase::Vector3<double>& q)
{
    if (this->link_order_ < 2 || !local_cache_valid_ || local_cache_generation_ != overlap_generation_)
    {
        return false;
    }

    const std::size_t entry_count = local_phase_ids_.size();
    const bool cache_matches = moment_contraction_cache_valid_
                               && moment_contraction_overlap_generation_ == overlap_generation_
                               && moment_contraction_local_cache_epoch_ == local_cache_epoch_
                               && moment_contraction_entry_count_ == entry_count
                               && moment_contraction_link_order_ == this->link_order_
                               && moment_contraction_q_ == q
                               && contracted_second_moments_.size() == entry_count
                               && (this->link_order_ < 3 || contracted_third_moments_.size() == entry_count);
    if (cache_matches)
    {
        return true;
    }

    // Validate the complete rank-local flat-array partition and moment extents
    // before the OpenMP fill.  No worker may invalidate shared state or return.
    std::size_t expected_offset = 0;
    for (const LocalElement& element : local_elements_)
    {
        if (element.translations == nullptr)
        {
            this->invalidate_moment_contraction_cache();
            return false;
        }
        const std::vector<ModuleBase::Vector3<double>>& translations = *element.translations;
        const std::vector<SecondPositionMoment>* second_position_overlaps = element.second_position_overlaps;
        const std::vector<ThirdPositionMoment>* third_position_overlaps = element.third_position_overlaps;
        if (element.phase_offset != expected_offset || expected_offset > entry_count
            || translations.size() > entry_count - expected_offset || second_position_overlaps == nullptr
            || second_position_overlaps->size() < translations.size()
            || (this->link_order_ >= 3
                && (third_position_overlaps == nullptr || third_position_overlaps->size() < translations.size())))
        {
            this->invalidate_moment_contraction_cache();
            return false;
        }
        expected_offset += translations.size();
    }
    if (expected_offset != entry_count)
    {
        this->invalidate_moment_contraction_cache();
        return false;
    }

    moment_contraction_cache_valid_ = false;
    contracted_second_moments_.assign(entry_count, 0.0);
    if (this->link_order_ >= 3)
    {
        contracted_third_moments_.assign(entry_count, 0.0);
    }
    else
    {
        contracted_third_moments_.clear();
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (long long element_index = 0; element_index < static_cast<long long>(local_elements_.size()); ++element_index)
    {
        const LocalElement& element = local_elements_[static_cast<std::size_t>(element_index)];
        const std::vector<ModuleBase::Vector3<double>>& translations = *element.translations;
        const std::vector<SecondPositionMoment>* second_position_overlaps = element.second_position_overlaps;
        const std::vector<ThirdPositionMoment>* third_position_overlaps = element.third_position_overlaps;
        for (std::size_t iR = 0; iR < translations.size(); ++iR)
        {
            const std::size_t moment_index = element.phase_offset + iR;
            if (second_position_overlaps != nullptr)
            {
                const SecondPositionMoment& second = (*second_position_overlaps)[iR];
                contracted_second_moments_[moment_index] =
                    q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
                    + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
                    + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
            }
            if (this->link_order_ >= 3 && third_position_overlaps != nullptr)
            {
                const ThirdPositionMoment& third = (*third_position_overlaps)[iR];
                contracted_third_moments_[moment_index] =
                    q.x * q.x * q.x * third[0] + 3.0 * q.x * q.x * q.y * third[1]
                    + 3.0 * q.x * q.x * q.z * third[2] + 3.0 * q.x * q.y * q.y * third[3]
                    + 6.0 * q.x * q.y * q.z * third[4] + 3.0 * q.x * q.z * q.z * third[5]
                    + q.y * q.y * q.y * third[6] + 3.0 * q.y * q.y * q.z * third[7]
                    + 3.0 * q.y * q.z * q.z * third[8] + q.z * q.z * q.z * third[9];
            }
        }
    }

    moment_contraction_q_ = q;
    moment_contraction_overlap_generation_ = overlap_generation_;
    moment_contraction_local_cache_epoch_ = local_cache_epoch_;
    moment_contraction_entry_count_ = entry_count;
    moment_contraction_link_order_ = this->link_order_;
    moment_contraction_cache_valid_ = true;
    return true;
}

void unkOverlap_lcao::refresh_phase_cache(const int ik_R,
                                          const ModuleBase::Vector3<double>& dk,
                                          const ModuleBase::Vector3<double>& k_R,
                                          const UnitCell& ucell)
{
    if (phase_cache_valid_ && phase_cache_generation_ == overlap_generation_ && phase_cache_ik_R_ == ik_R
        && phase_cache_dk_ == dk && phase_cache_k_R_ == k_R && phase_cache_lat0_ == ucell.lat0
        && phase_cache_A_ == TD_info::cart_At_end)
    {
        return;
    }

    this->refresh_field_phase_cache(ucell);
    phase_values_.resize(phase_keys_.size());
    for (std::size_t phase_id = 0; phase_id < phase_keys_.size(); ++phase_id)
    {
        const PhaseKey& phase_key = phase_keys_[phase_id];
        const ModuleBase::Vector3<double>& tau1 = ucell.atoms[phase_key.atom_type].tau[phase_key.atom_index];
        const ModuleBase::Vector3<double>& R = unique_translations_[phase_key.translation_id];
        const double kRn = (k_R * R - dk * tau1) * ModuleBase::TWO_PI
                           + field_phase_arguments_[phase_key.translation_id];
        phase_values_[phase_id] = std::complex<double>(cos(kRn), sin(kRn));
    }

    phase_cache_valid_ = true;
    phase_cache_generation_ = overlap_generation_;
    phase_cache_ik_R_ = ik_R;
    phase_cache_dk_ = dk;
    phase_cache_k_R_ = k_R;
    phase_cache_lat0_ = ucell.lat0;
    phase_cache_A_ = TD_info::cart_At_end;
}

void unkOverlap_lcao::refresh_field_phase_cache(const UnitCell& ucell)
{
    if (field_phase_cache_valid_ && field_phase_lat0_ == ucell.lat0 && field_phase_A_ == TD_info::cart_At_end)
    {
        return;
    }

    field_phase_arguments_.resize(unique_translations_.size());
    for (std::size_t iR = 0; iR < unique_translations_.size(); ++iR)
    {
        field_phase_arguments_[iR] = TD_info::cart_At_end * unique_translations_[iR] * ucell.lat0;
    }
    field_phase_cache_valid_ = true;
    field_phase_lat0_ = ucell.lat0;
    field_phase_A_ = TD_info::cart_At_end;
}

void unkOverlap_lcao::prepare_midmatrix_legacy(const UnitCell& ucell,
                                               const int ik_R,
                                               const ModuleBase::Vector3<double>& dk,
                                               std::complex<double>* midmatrix,
                                               const Parallel_Orbitals& pv,
                                               const K_Vectors& kv)
{
    if (midmatrix == nullptr || pv.nloc <= 0)
    {
        return;
    }
    if (orbital_info_.size() != static_cast<std::size_t>(PARAM.globalv.nlocal))
    {
        this->build_orbital_index(ucell);
    }
    std::fill(midmatrix, midmatrix + pv.nloc, std::complex<double>(0.0, 0.0));
    const ModuleBase::Vector3<double> q = dk * ucell.tpiba;
    for (int iw_row = 0; iw_row < PARAM.globalv.nlocal; ++iw_row)
    {
        for (int iw_col = 0; iw_col < PARAM.globalv.nlocal; ++iw_col)
        {
            const int ir = pv.global2local_row(iw_row);
            const int ic = pv.global2local_col(iw_col);
            if (ir >= 0 && ic >= 0)
            {
                const int index = ic * pv.nrow + ir;
                const ModuleBase::Vector3<double>& tau1
                    = ucell.atoms[orbital_info_[iw_row].atom_type].tau[orbital_info_[iw_row].atom_index];
                const std::vector<ModuleBase::Vector3<double>>& translations = orb1_orb2_R[iw_row][iw_col];
                for (std::size_t iR = 0; iR < translations.size(); ++iR)
                {
                    const double arg_td = TD_info::cart_At_end * translations[iR] * ucell.lat0;
                    const double kRn = (kv.kvec_c[ik_R] * translations[iR] - dk * tau1) * ModuleBase::TWO_PI + arg_td;
                    const std::complex<double> kRn_phase(cos(kRn), sin(kRn));
                    double quadratic = 0.0;
                    if (this->link_order_ >= 2)
                    {
                        const SecondPositionMoment& second = psi_rr_psi[iw_row][iw_col][iR];
                        quadratic = q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
                                    + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
                                    + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
                    }
                    double cubic = 0.0;
                    if (this->link_order_ >= 3)
                    {
                        const ThirdPositionMoment& third = psi_rrr_psi[iw_row][iw_col][iR];
                        cubic = q.x * q.x * q.x * third[0] + 3.0 * q.x * q.x * q.y * third[1]
                                + 3.0 * q.x * q.x * q.z * third[2] + 3.0 * q.x * q.y * q.y * third[3]
                                + 6.0 * q.x * q.y * q.z * third[4] + 3.0 * q.x * q.z * q.z * third[5]
                                + q.y * q.y * q.y * third[6] + 3.0 * q.y * q.y * q.z * third[7]
                                + 3.0 * q.y * q.z * q.z * third[8] + q.z * q.z * q.z * third[9];
                    }
                    const std::complex<double> orb_overlap(psi_psi[iw_row][iw_col][iR] - 0.5 * quadratic,
                                                            (-q * psi_r_psi[iw_row][iw_col][iR] + cubic / 6.0));
                    midmatrix[index] = midmatrix[index] + kRn_phase * orb_overlap;
                }
            }
        }
    }
}

#ifdef ABACUS_BERRY_DIAGNOSTICS
bool unkOverlap_lcao::prepare_compare_requested() const
{
    static const bool requested = []() {
        const char* value = std::getenv("ABACUS_BERRY_PREPARE_COMPARE");
        return value != nullptr && (value[0] == '1' || value[0] == 'y' || value[0] == 'Y');
    }();
    return requested;
}

bool unkOverlap_lcao::link_order_compare_requested() const
{
    static const bool requested = []() {
        const char* value = std::getenv("ABACUS_BERRY_LINK_ORDER_COMPARE");
        return value != nullptr && (value[0] == '1' || value[0] == 'y' || value[0] == 'Y');
    }();
    return requested;
}

bool unkOverlap_lcao::determinant_order_compare_requested() const
{
    static const bool requested = []() {
        const char* value = std::getenv("ABACUS_BERRY_DETERMINANT_ORDER_COMPARE");
        return value != nullptr && (value[0] == '1' || value[0] == 'y' || value[0] == 'Y');
    }();
    return requested;
}

bool unkOverlap_lcao::determinant_reference_requested() const
{
    static const bool requested = []() {
        const char* value = std::getenv("ABACUS_BERRY_DETERMINANT_REFERENCE");
        return value != nullptr && (value[0] == '1' || value[0] == 'y' || value[0] == 'Y');
    }();
    return requested;
}

bool unkOverlap_lcao::exact_link_reference_requested() const
{
    static const bool requested = []() {
        const char* value = std::getenv("ABACUS_BERRY_EXACT_LINK_REFERENCE");
        return value != nullptr && (value[0] == '1' || value[0] == 'y' || value[0] == 'Y');
    }();
    return requested;
}

int unkOverlap_lcao::exact_link_reference_limit() const
{
    static const int limit = []() {
        const char* value = std::getenv("ABACUS_BERRY_EXACT_LINK_REFERENCE_LIMIT");
        if (value == nullptr || value[0] == '\0')
        {
            return 1;
        }
        const int requested = std::atoi(value);
        return requested > 0 ? std::min(requested, 16) : 1;
    }();
    return limit;
}

int unkOverlap_lcao::exact_link_reference_direction() const
{
    static const int direction = []() {
        const char* value = std::getenv("ABACUS_BERRY_EXACT_LINK_REFERENCE_DIRECTION");
        if (value == nullptr || value[0] == '\0')
        {
            return 0;
        }
        const int requested = std::atoi(value);
        return requested >= 1 && requested <= 3 ? requested : 0;
    }();
    return direction;
}

bool unkOverlap_lcao::exact_link_reference_matches_direction(const ModuleBase::Vector3<double>& dk) const
{
    const int requested_direction = this->exact_link_reference_direction();
    if (requested_direction == 0)
    {
        return true;
    }
    if (this->diagnostics_direction_ >= 1 && this->diagnostics_direction_ <= 3)
    {
        return this->diagnostics_direction_ == requested_direction;
    }
    const double magnitude = std::abs(dk.x) + std::abs(dk.y) + std::abs(dk.z);
    if (magnitude <= 1.0e-12)
    {
        return requested_direction == 3;
    }
    int dominant_direction = 1;
    if (std::abs(dk.y) > std::abs(dk.x) && std::abs(dk.y) >= std::abs(dk.z))
    {
        dominant_direction = 2;
    }
    else if (std::abs(dk.z) > std::abs(dk.x) && std::abs(dk.z) > std::abs(dk.y))
    {
        dominant_direction = 3;
    }
    return dominant_direction == requested_direction;
}

bool unkOverlap_lcao::build_exact_link_matrix(const UnitCell& ucell,
                                              const int ik_R,
                                              const ModuleBase::Vector3<double> dk,
                                              std::vector<std::complex<double>>& exact_midmatrix,
                                              const Parallel_Orbitals& pv,
                                              const K_Vectors& kv) const
{
    exact_midmatrix.assign(pv.nloc > 0 ? static_cast<std::size_t>(pv.nloc) : 0,
                           std::complex<double>(0.0, 0.0));
    if (pv.nloc <= 0 || this->grid_driver_ == nullptr || this->orbital_basis_ == nullptr)
    {
        return false;
    }

    const ModuleBase::Vector3<double> q = dk * ucell.tpiba;
    const auto exact_operator = [q](const ModuleBase::Vector3<double>& position) {
        return std::exp(std::complex<double>(0.0, -(q * position)));
    };
    // This path is diagnostics-only.  It reuses ABACUS's independent
    // real-space Lebedev/Gauss integrator, rather than the production
    // Fourier two-centre tables, and is intentionally bounded to a few links.
    FR_overlap<std::complex<double>> exact_overlap;
    exact_overlap.set_parameters(exact_operator,
                                 &ucell,
                                 this->orbital_basis_,
                                 this->grid_driver_,
                                 &pv,
                                 400,
                                 302);
    exact_overlap.calculate_FR();
    const hamilt::HContainer<std::complex<double>>* exact_container = exact_overlap.get_FR_pointer();
    if (exact_container == nullptr)
    {
        return false;
    }

    for (int atom_pair_index = 0; atom_pair_index < exact_container->size_atom_pairs(); ++atom_pair_index)
    {
        const hamilt::AtomPair<std::complex<double>>& atom_pair = exact_container->get_atom_pair(atom_pair_index);
        const int atom_i = atom_pair.get_atom_i();
        const int atom_j = atom_pair.get_atom_j();
        const std::vector<int> row_indexes = pv.get_indexes_row(atom_i);
        const std::vector<int> col_indexes = pv.get_indexes_col(atom_j);
        const int npol = std::max(1, ucell.get_npol());
        const int row_count = static_cast<int>(row_indexes.size()) / npol;
        const int col_count = static_cast<int>(col_indexes.size()) / npol;
        for (int iR = 0; iR < atom_pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> R_index = atom_pair.get_R_index(iR);
            const ModuleBase::Vector3<double> R_car = static_cast<double>(R_index.x) * ucell.a1
                                                       + static_cast<double>(R_index.y) * ucell.a2
                                                       + static_cast<double>(R_index.z) * ucell.a3;
            const double field_phase = TD_info::cart_At_end * R_car * ucell.lat0;
            const double k_phase = (kv.kvec_c[ik_R] * R_car) * ModuleBase::TWO_PI + field_phase;
            const std::complex<double> phase(std::cos(k_phase), std::sin(k_phase));
            const hamilt::BaseMatrix<std::complex<double>>& matrix = atom_pair.get_HR_values(iR);
            for (int irow = 0; irow < row_count; ++irow)
            {
                for (int icol = 0; icol < col_count; ++icol)
                {
                    const std::complex<double> value = matrix.get_value(irow, icol) * phase;
                    for (int ipol = 0; ipol < npol; ++ipol)
                    {
                        const int global_row = ucell.get_iat2iwt()[atom_i] + row_indexes[npol * irow + ipol];
                        const int global_column = ucell.get_iat2iwt()[atom_j] + col_indexes[npol * icol + ipol];
                        const int local_row = pv.global2local_row(global_row);
                        const int local_column = pv.global2local_col(global_column);
                        if (local_row >= 0 && local_column >= 0)
                        {
                            exact_midmatrix[static_cast<std::size_t>(local_column) * pv.nrow
                                           + static_cast<std::size_t>(local_row)] += value;
                        }
                    }
                }
            }
        }
    }
    return true;
}

bool unkOverlap_lcao::compare_cached_prepare(const UnitCell& ucell,
                                             const int ik_R,
                                             const ModuleBase::Vector3<double>& dk,
                                             const std::complex<double>* cached_midmatrix,
                                             const Parallel_Orbitals& pv,
                                             const K_Vectors& kv)
{
    const std::size_t local_size = pv.nloc > 0 ? static_cast<std::size_t>(pv.nloc) : 0;
    if (local_size > 0 && cached_midmatrix == nullptr)
    {
        return false;
    }

    std::vector<std::complex<double>> legacy_midmatrix(local_size, std::complex<double>(0.0, 0.0));
    this->prepare_midmatrix_legacy(ucell, ik_R, dk, legacy_midmatrix.data(), pv, kv);

    const double absolute_tolerance = 1.0e-12;
    const double relative_tolerance = 1.0e-12;
    std::size_t mismatch_count = 0;
    std::size_t nonfinite_count = 0;
    double maximum_absolute_difference = 0.0;
    double maximum_relative_difference = 0.0;
    for (std::size_t index = 0; index < local_size; ++index)
    {
        const bool cached_finite = berryphase_lcao::complex_is_finite(cached_midmatrix[index]);
        const bool legacy_finite = berryphase_lcao::complex_is_finite(legacy_midmatrix[index]);
        if (!cached_finite || !legacy_finite)
        {
            ++nonfinite_count;
            ++mismatch_count;
            continue;
        }
        const double absolute_difference = std::abs(cached_midmatrix[index] - legacy_midmatrix[index]);
        const double scale = std::max(std::abs(cached_midmatrix[index]), std::abs(legacy_midmatrix[index]));
        const double relative_difference = scale > 0.0 ? absolute_difference / scale : absolute_difference;
        maximum_absolute_difference = std::max(maximum_absolute_difference, absolute_difference);
        maximum_relative_difference = std::max(maximum_relative_difference, relative_difference);
        if (absolute_difference > absolute_tolerance + relative_tolerance * scale)
        {
            ++mismatch_count;
        }
    }

    unsigned long long global_mismatch_count = static_cast<unsigned long long>(mismatch_count);
    unsigned long long global_nonfinite_count = static_cast<unsigned long long>(nonfinite_count);
    double global_maximum_absolute_difference = maximum_absolute_difference;
    double global_maximum_relative_difference = maximum_relative_difference;
#ifdef __MPI
    const unsigned long long local_mismatch_count = global_mismatch_count;
    const unsigned long long local_nonfinite_count = global_nonfinite_count;
    MPI_Allreduce(&local_mismatch_count,
                  &global_mismatch_count,
                  1,
                  MPI_UNSIGNED_LONG_LONG,
                  MPI_SUM,
                  DIAG_WORLD);
    MPI_Allreduce(&local_nonfinite_count,
                  &global_nonfinite_count,
                  1,
                  MPI_UNSIGNED_LONG_LONG,
                  MPI_SUM,
                  DIAG_WORLD);
    MPI_Allreduce(&maximum_absolute_difference,
                  &global_maximum_absolute_difference,
                  1,
                  MPI_DOUBLE,
                  MPI_MAX,
                  DIAG_WORLD);
    MPI_Allreduce(&maximum_relative_difference,
                  &global_maximum_relative_difference,
                  1,
                  MPI_DOUBLE,
                  MPI_MAX,
                  DIAG_WORLD);
#endif

    GlobalV::ofs_running << " BERRY_PREPARE_COMPARE ik_R=" << ik_R << " local_elements=" << local_elements_.size()
                         << " phase_ids=" << phase_keys_.size() << " compared=" << local_size
                         << " global_mismatches=" << global_mismatch_count
                         << " global_nonfinite=" << global_nonfinite_count
                         << " max_abs=" << global_maximum_absolute_difference
                         << " max_rel=" << global_maximum_relative_difference
                         << " status=" << (global_mismatch_count == 0 ? "PASS" : "FAIL") << std::endl;
    return global_mismatch_count == 0;
}

void unkOverlap_lcao::compare_link_orders(const UnitCell& ucell,
                                          const int ik_R,
                                          const ModuleBase::Vector3<double>& dk,
                                          const std::complex<double>* second_order_midmatrix,
                                          const Parallel_Orbitals& pv,
                                          const K_Vectors& kv)
{
    const std::size_t local_size = pv.nloc > 0 ? static_cast<std::size_t>(pv.nloc) : 0;
    if (local_size > 0 && second_order_midmatrix == nullptr)
    {
        GlobalV::ofs_running << " BERRY_LINK_ORDER_COMPARE ik_R=" << ik_R << " status=SKIP null_matrix"
                             << std::endl;
        return;
    }

    std::vector<std::complex<double>> first_order_midmatrix(local_size, std::complex<double>(0.0, 0.0));
    const int saved_link_order = this->link_order_;
    this->link_order_ = 1;
    this->prepare_midmatrix_legacy(ucell, ik_R, dk, first_order_midmatrix.data(), pv, kv);
    this->link_order_ = saved_link_order;

    double maximum_absolute_difference = 0.0;
    double maximum_relative_difference = 0.0;
    unsigned long long nonfinite_count = 0;
    for (std::size_t index = 0; index < local_size; ++index)
    {
        const std::complex<double> first_order = first_order_midmatrix[index];
        const std::complex<double> second_order = second_order_midmatrix[index];
        if (!berryphase_lcao::complex_is_finite(first_order) || !berryphase_lcao::complex_is_finite(second_order))
        {
            ++nonfinite_count;
            continue;
        }
        const double absolute_difference = std::abs(second_order - first_order);
        const double scale = std::max(std::abs(first_order), std::abs(second_order));
        const double relative_difference = scale > 0.0 ? absolute_difference / scale : absolute_difference;
        maximum_absolute_difference = std::max(maximum_absolute_difference, absolute_difference);
        maximum_relative_difference = std::max(maximum_relative_difference, relative_difference);
    }

    double global_maximum_absolute_difference = maximum_absolute_difference;
    double global_maximum_relative_difference = maximum_relative_difference;
    unsigned long long global_nonfinite_count = nonfinite_count;
#ifdef __MPI
    MPI_Allreduce(&maximum_absolute_difference,
                  &global_maximum_absolute_difference,
                  1,
                  MPI_DOUBLE,
                  MPI_MAX,
                  DIAG_WORLD);
    MPI_Allreduce(&maximum_relative_difference,
                  &global_maximum_relative_difference,
                  1,
                  MPI_DOUBLE,
                  MPI_MAX,
                  DIAG_WORLD);
    MPI_Allreduce(&nonfinite_count,
                  &global_nonfinite_count,
                  1,
                  MPI_UNSIGNED_LONG_LONG,
                  MPI_SUM,
                  DIAG_WORLD);
#endif

    GlobalV::ofs_running << " BERRY_LINK_ORDER_COMPARE ik_R=" << ik_R << " order1=legacy order2=cached"
                         << " compared=" << local_size << " global_nonfinite=" << global_nonfinite_count
                         << " max_abs_delta=" << global_maximum_absolute_difference
                         << " max_rel_delta=" << global_maximum_relative_difference << " status="
                         << (global_nonfinite_count == 0 ? "PASS" : "FAIL") << std::endl;
}

void unkOverlap_lcao::compare_determinant_orders(
    const UnitCell& ucell,
    const int ik_L,
    const int ik_R,
    const ModuleBase::Vector3<double>& dk,
    const int occ_bands,
    const Parallel_Orbitals& para_orb,
    const psi::Psi<std::complex<double>>* psi_in,
    const K_Vectors& kv,
    const std::complex<double>& second_order_result)
{
#ifdef __MPI
    const std::size_t local_size = para_orb.nloc > 0 ? static_cast<std::size_t>(para_orb.nloc) : 0;
    std::vector<std::complex<double>> first_order_midmatrix(local_size, std::complex<double>(0.0, 0.0));
    const int saved_link_order = this->link_order_;
    this->link_order_ = 1;
    this->prepare_midmatrix_legacy(ucell, ik_R, dk, first_order_midmatrix.data(), para_orb, kv);
    this->link_order_ = saved_link_order;

    const int occBands = occ_bands;
    const int nlocal = PARAM.globalv.nlocal;
    const int one = 1;
    const std::complex<double> alpha = {1.0, 0.0};
    const std::complex<double> beta = {0.0, 0.0};
    std::vector<std::complex<double>> first_order_c(local_size, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> first_order_out(local_size, std::complex<double>(0.0, 0.0));
    const long long pivot_length = static_cast<long long>(std::max(para_orb.nrow, 0))
                                   + static_cast<long long>(std::max(para_orb.get_block_size(), 0));
    const std::size_t pivot_size = static_cast<std::size_t>(std::max(1LL, pivot_length));
    std::vector<int> first_order_ipiv(pivot_size, 0);
    int first_order_info = 0;

    ScalapackConnector::gemm('C',
                             'N',
                             occBands,
                             nlocal,
                             nlocal,
                             alpha,
                             &psi_in[0](ik_L, 0, 0),
                             one,
                             one,
                             para_orb.desc,
                             first_order_midmatrix.data(),
                             one,
                             one,
                             para_orb.desc,
                             beta,
                             first_order_c.data(),
                             one,
                             one,
                             para_orb.desc);
    ScalapackConnector::gemm('N',
                             'N',
                             occBands,
                             occBands,
                             nlocal,
                             alpha,
                             first_order_c.data(),
                             one,
                             one,
                             para_orb.desc,
                             &psi_in[0](ik_R, 0, 0),
                             one,
                             one,
                             para_orb.desc,
                             beta,
                             first_order_out.data(),
                             one,
                             one,
                             para_orb.desc);
    ScalapackConnector::getrf(
        occBands, occBands, first_order_out.data(), one, one, para_orb.desc, first_order_ipiv.data(), &first_order_info);

    berryphase_lcao::DeterminantPhase first_order_local_phase
        = berryphase_lcao::determinant_phase_from_local_lu(occBands, para_orb, first_order_out.data(), first_order_ipiv.data());
    if (first_order_info != 0)
    {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        first_order_local_phase.phase = invalid;
        first_order_local_phase.log_abs = invalid;
    }
    const berryphase_lcao::DeterminantPhase first_order_phase
        = berryphase_lcao::reduce_determinant_phase(first_order_local_phase);
    const std::complex<double> first_order_result = berryphase_lcao::complex_from_determinant_phase(first_order_phase);
    const bool first_order_finite = berryphase_lcao::determinant_has_defined_phase(0, first_order_result);
    const bool second_order_finite = berryphase_lcao::determinant_has_defined_phase(0, second_order_result);
    double phase_delta = std::numeric_limits<double>::quiet_NaN();
    if (first_order_finite && second_order_finite)
    {
        phase_delta = std::remainder(std::arg(second_order_result) - std::arg(first_order_result), ModuleBase::TWO_PI);
    }

    GlobalV::ofs_running << " BERRY_DETERMINANT_ORDER_COMPARE ik_L=" << ik_L << " ik_R=" << ik_R
                         << " first_order_info=" << first_order_info << " first_phase=" << std::arg(first_order_result)
                         << " second_phase=" << std::arg(second_order_result) << " delta_phase=" << phase_delta
                         << " status=" << ((first_order_finite && second_order_finite) ? "PASS" : "FAIL") << std::endl;
#else
    (void)ucell;
    (void)ik_L;
    (void)ik_R;
    (void)dk;
    (void)occ_bands;
    (void)para_orb;
    (void)psi_in;
    (void)kv;
    (void)second_order_result;
#endif
}

void unkOverlap_lcao::compare_determinant_reference(
    const int ik_L,
    const int ik_R,
    const int occ_bands,
    const Parallel_Orbitals& para_orb,
    const std::vector<std::complex<double>>& local_matrix,
    const berryphase_lcao::DeterminantPhase& production_phase)
{
    const std::size_t global_size = static_cast<std::size_t>(std::max(0, occ_bands));
    std::vector<std::complex<double>> global_matrix(global_size * global_size, std::complex<double>(0.0, 0.0));
    const std::size_t expected_local_size = para_orb.nloc > 0 ? static_cast<std::size_t>(para_orb.nloc) : 0;
    if (local_matrix.size() != expected_local_size)
    {
        GlobalV::ofs_running << " BERRY_DETERMINANT_REFERENCE ik_L=" << ik_L << " ik_R=" << ik_R
                             << " status=FAIL reason=local_matrix_size" << std::endl;
        return;
    }

    for (int column = 0; column < para_orb.ncol; ++column)
    {
        const int global_column = para_orb.local2global_col(column);
        if (global_column < 0 || global_column >= occ_bands)
        {
            continue;
        }
        for (int row = 0; row < para_orb.nrow; ++row)
        {
            const int global_row = para_orb.local2global_row(row);
            if (global_row < 0 || global_row >= occ_bands)
            {
                continue;
            }
            global_matrix[static_cast<std::size_t>(global_column) * global_size + static_cast<std::size_t>(global_row)]
                = local_matrix[static_cast<std::size_t>(column) * static_cast<std::size_t>(para_orb.nrow)
                               + static_cast<std::size_t>(row)];
        }
    }
#ifdef __MPI
    if (!global_matrix.empty())
    {
        MPI_Allreduce(MPI_IN_PLACE,
                      global_matrix.data(),
                      static_cast<int>(global_matrix.size()),
                      MPI_DOUBLE_COMPLEX,
                      MPI_SUM,
                      DIAG_WORLD);
    }
#endif

    const berryphase_lcao::DeterminantPhase reference_phase =
        berryphase_lcao::determinant_phase_from_reference_matrix(occ_bands, global_matrix.data());
    const bool reference_defined = berryphase_lcao::determinant_phase_is_defined(reference_phase);
    const bool production_defined = berryphase_lcao::determinant_phase_is_defined(production_phase);
    double phase_delta = std::numeric_limits<double>::quiet_NaN();
    double log_abs_delta = std::numeric_limits<double>::quiet_NaN();
    if (reference_defined && production_defined)
    {
        phase_delta = std::remainder(reference_phase.phase - production_phase.phase, ModuleBase::TWO_PI);
        log_abs_delta = reference_phase.log_abs - production_phase.log_abs;
    }
    const double phase_tolerance = 1.0e-10;
    const double log_abs_tolerance = 1.0e-10;
    const bool pass = reference_defined && production_defined && std::isfinite(phase_delta)
                      && std::isfinite(log_abs_delta) && std::abs(phase_delta) <= phase_tolerance
                      && std::abs(log_abs_delta) <= log_abs_tolerance;
    if (GlobalV::MY_RANK == 0)
    {
        GlobalV::ofs_running << " BERRY_DETERMINANT_REFERENCE ik_L=" << ik_L << " ik_R=" << ik_R
                             << " reference_phase=" << reference_phase.phase
                             << " production_phase=" << production_phase.phase
                             << " delta_phase=" << phase_delta << " delta_log_abs=" << log_abs_delta
                             << " tolerance_phase=" << phase_tolerance << " tolerance_log_abs=" << log_abs_tolerance
                             << " status=" << (pass ? "PASS" : "FAIL") << std::endl;
    }
}

void unkOverlap_lcao::compare_exact_determinant_reference(
    const UnitCell& ucell,
    const int ik_L,
    const int ik_R,
    const ModuleBase::Vector3<double> dk,
    const int occ_bands,
    const Parallel_Orbitals& para_orb,
    const psi::Psi<std::complex<double>>* psi_in,
    const K_Vectors& kv,
    const berryphase_lcao::DeterminantPhase& production_phase)
{
#ifdef __MPI
    std::vector<std::complex<double>> exact_midmatrix;
    const bool matrix_defined = this->build_exact_link_matrix(ucell, ik_R, dk, exact_midmatrix, para_orb, kv);
    if (!matrix_defined)
    {
        if (GlobalV::MY_RANK == 0)
        {
            GlobalV::ofs_running << " BERRY_EXACT_LINK_REFERENCE ik_L=" << ik_L << " ik_R=" << ik_R
                                 << " status=FAIL reason=exact_matrix_unavailable" << std::endl;
        }
        return;
    }

    double local_max_matrix_difference = 0.0;
    double local_exact_matrix_norm = 0.0;
    double local_production_matrix_norm = 0.0;
    for (std::size_t index = 0; index < exact_midmatrix.size(); ++index)
    {
        local_max_matrix_difference = std::max(local_max_matrix_difference,
                                               std::abs(exact_midmatrix[index] - workspace_.midmatrix[index]));
        local_exact_matrix_norm += std::norm(exact_midmatrix[index]);
        local_production_matrix_norm += std::norm(workspace_.midmatrix[index]);
    }
    double global_max_matrix_difference = local_max_matrix_difference;
    double global_exact_matrix_norm = local_exact_matrix_norm;
    double global_production_matrix_norm = local_production_matrix_norm;
    MPI_Allreduce(&local_max_matrix_difference,
                  &global_max_matrix_difference,
                  1,
                  MPI_DOUBLE,
                  MPI_MAX,
                  DIAG_WORLD);
    MPI_Allreduce(&local_exact_matrix_norm,
                  &global_exact_matrix_norm,
                  1,
                  MPI_DOUBLE,
                  MPI_SUM,
                  DIAG_WORLD);
    MPI_Allreduce(&local_production_matrix_norm,
                  &global_production_matrix_norm,
                  1,
                  MPI_DOUBLE,
                  MPI_SUM,
                  DIAG_WORLD);

    const std::size_t local_size = para_orb.nloc > 0 ? static_cast<std::size_t>(para_orb.nloc) : 0;
    std::vector<std::complex<double>> exact_c(local_size, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> exact_out(local_size, std::complex<double>(0.0, 0.0));
    const long long pivot_length = static_cast<long long>(std::max(para_orb.nrow, 0))
                                   + static_cast<long long>(std::max(para_orb.get_block_size(), 0));
    const std::size_t pivot_size = static_cast<std::size_t>(std::max(1LL, pivot_length));
    std::vector<int> exact_ipiv(pivot_size, 0);

    const int one = 1;
    const int nlocal = PARAM.globalv.nlocal;
    const int occBands = occ_bands;
    const std::complex<double> alpha = {1.0, 0.0};
    const std::complex<double> beta = {0.0, 0.0};
    ScalapackConnector::gemm('C',
                             'N',
                             occBands,
                             nlocal,
                             nlocal,
                             alpha,
                             &psi_in[0](ik_L, 0, 0),
                             one,
                             one,
                             para_orb.desc,
                             exact_midmatrix.data(),
                             one,
                             one,
                             para_orb.desc,
                             beta,
                             exact_c.data(),
                             one,
                             one,
                             para_orb.desc);
    ScalapackConnector::gemm('N',
                             'N',
                             occBands,
                             occBands,
                             nlocal,
                             alpha,
                             exact_c.data(),
                             one,
                             one,
                             para_orb.desc,
                             &psi_in[0](ik_R, 0, 0),
                             one,
                             one,
                             para_orb.desc,
                             beta,
                             exact_out.data(),
                             one,
                             one,
                             para_orb.desc);

    int exact_info = 0;
    ScalapackConnector::getrf(
        occBands, occBands, exact_out.data(), one, one, para_orb.desc, exact_ipiv.data(), &exact_info);
    berryphase_lcao::DeterminantPhase local_phase = berryphase_lcao::determinant_phase_from_local_lu(
        occBands, para_orb, exact_out.data(), exact_ipiv.data());
    if (exact_info != 0)
    {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        local_phase.phase = invalid;
        local_phase.log_abs = invalid;
    }
    const berryphase_lcao::DeterminantPhase exact_phase = berryphase_lcao::reduce_determinant_phase(local_phase);
    const bool exact_defined = berryphase_lcao::determinant_phase_is_defined(exact_phase);
    const bool production_defined = berryphase_lcao::determinant_phase_is_defined(production_phase);
    double phase_delta = std::numeric_limits<double>::quiet_NaN();
    double log_abs_delta = std::numeric_limits<double>::quiet_NaN();
    if (exact_defined && production_defined)
    {
        phase_delta = std::remainder(exact_phase.phase - production_phase.phase, ModuleBase::TWO_PI);
        log_abs_delta = exact_phase.log_abs - production_phase.log_abs;
    }
    const bool reference_available = exact_defined && production_defined && std::isfinite(phase_delta)
                                    && std::isfinite(log_abs_delta);
    if (GlobalV::MY_RANK == 0)
    {
        auto& log = GlobalV::ofs_running;
        const std::ios::fmtflags old_flags = log.flags();
        const std::streamsize old_precision = log.precision();
        log << std::scientific << std::setprecision(17);
        log << " BERRY_EXACT_LINK_REFERENCE ik_L=" << ik_L << " ik_R=" << ik_R
                             << " exact_info=" << exact_info << " exact_phase=" << exact_phase.phase
                             << " production_phase=" << production_phase.phase << " delta_phase=" << phase_delta
                             << " delta_log_abs=" << log_abs_delta << " matrix_max_abs_delta="
                             << global_max_matrix_difference << " exact_matrix_norm=" << std::sqrt(global_exact_matrix_norm)
                             << " production_matrix_norm=" << std::sqrt(global_production_matrix_norm)
                             << " status=" << (reference_available ? "AVAILABLE" : "FAIL") << std::endl;
        log.flags(old_flags);
        log.precision(old_precision);
    }
#else
    (void)ucell;
    (void)ik_L;
    (void)ik_R;
    (void)dk;
    (void)occ_bands;
    (void)para_orb;
    (void)psi_in;
    (void)kv;
    (void)production_phase;
#endif
}
#endif

void unkOverlap_lcao::prepare_midmatrix_pblas(const UnitCell& ucell,
                                              const int ik_L,
                                              const int ik_R,
                                              const ModuleBase::Vector3<double> dk,
                                              std::complex<double>* midmatrix,
                                              const Parallel_Orbitals& pv,
                                              const K_Vectors& kv)
{
    (void)ik_L;
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::AllocationZero);
    }
#endif
    if (midmatrix != nullptr && pv.nloc > 0)
    {
        std::fill(midmatrix, midmatrix + pv.nloc, std::complex<double>(0.0, 0.0));
    }
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::AllocationZero);
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::Prepare);
    }
#endif
    bool force_legacy_prepare = false;
#ifdef ABACUS_BERRY_DIAGNOSTICS
    const char* legacy_env = std::getenv("ABACUS_BERRY_PREPARE_LEGACY");
    force_legacy_prepare = legacy_env != nullptr && legacy_env[0] == '1' && legacy_env[1] == '\0';
#endif
    const bool use_cached_elements = !force_legacy_prepare && this->ensure_local_element_cache(ucell, pv);
    const ModuleBase::Vector3<double> q = dk * ucell.tpiba;
    if (use_cached_elements)
    {
        const bool use_contracted_moments =
            this->link_order_ >= 2 && this->ensure_moment_contraction_cache(q);
        this->refresh_phase_cache(ik_R, dk, kv.kvec_c[ik_R], ucell);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (long long element_index = 0; element_index < static_cast<long long>(local_elements_.size()); ++element_index)
        {
            const LocalElement& element = local_elements_[static_cast<std::size_t>(element_index)];
            const std::vector<ModuleBase::Vector3<double>>& translations = *element.translations;
            const std::vector<double>& overlaps = *element.overlaps;
            const std::vector<ModuleBase::Vector3<double>>& position_overlaps = *element.position_overlaps;
            const std::vector<SecondPositionMoment>* second_position_overlaps = element.second_position_overlaps;
            const std::vector<ThirdPositionMoment>* third_position_overlaps = element.third_position_overlaps;
            std::complex<double> value(0.0, 0.0);
            for (std::size_t iR = 0; iR < translations.size(); ++iR)
            {
                const std::complex<double>& kRn_phase = phase_values_[local_phase_ids_[element.phase_offset + iR]];
                const std::size_t moment_index = element.phase_offset + iR;
                double quadratic = 0.0;
                if (this->link_order_ >= 2 && second_position_overlaps != nullptr)
                {
                    if (use_contracted_moments)
                    {
                        quadratic = contracted_second_moments_[moment_index];
                    }
                    else
                    {
                        const SecondPositionMoment& second = (*second_position_overlaps)[iR];
                        quadratic = q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
                                    + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
                                    + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
                    }
                }
                double cubic = 0.0;
                if (this->link_order_ >= 3 && third_position_overlaps != nullptr)
                {
                    if (use_contracted_moments)
                    {
                        cubic = contracted_third_moments_[moment_index];
                    }
                    else
                    {
                        const ThirdPositionMoment& third = (*third_position_overlaps)[iR];
                        cubic = q.x * q.x * q.x * third[0] + 3.0 * q.x * q.x * q.y * third[1]
                                + 3.0 * q.x * q.x * q.z * third[2] + 3.0 * q.x * q.y * q.y * third[3]
                                + 6.0 * q.x * q.y * q.z * third[4] + 3.0 * q.x * q.z * q.z * third[5]
                                + q.y * q.y * q.y * third[6] + 3.0 * q.y * q.y * q.z * third[7]
                                + 3.0 * q.y * q.z * q.z * third[8] + q.z * q.z * q.z * third[9];
                    }
                }
                const std::complex<double> orb_overlap(overlaps[iR] - 0.5 * quadratic,
                                                        (-dk * ucell.tpiba * position_overlaps[iR] + cubic / 6.0));
                value = value + kRn_phase * orb_overlap;
            }
            midmatrix[element.local_index] = value;
        }
    }
    else
    {
        this->prepare_midmatrix_legacy(ucell, ik_R, dk, midmatrix, pv, kv);
    }
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::Prepare);
    }
    if (use_cached_elements && this->prepare_compare_requested())
    {
        if (!this->compare_cached_prepare(ucell, ik_R, dk, midmatrix, pv, kv))
        {
            ModuleBase::WARNING_QUIT("unkOverlap_lcao::prepare_midmatrix_pblas",
                                     "cached and legacy Berry prepare matrices differ");
        }
    }
    if (use_cached_elements && this->link_order_ >= 2 && this->link_order_compare_requested())
    {
        this->compare_link_orders(ucell, ik_R, dk, midmatrix, pv, kv);
    }
#endif
}

std::complex<double> unkOverlap_lcao::det_berryphase(const UnitCell& ucell,
                                                     const int ik_L,
                                                     const int ik_R,
                                                     const ModuleBase::Vector3<double> dk,
                                                     const int occ_bands,
                                                     const Parallel_Orbitals& para_orb,
                                                     const psi::Psi<std::complex<double>>* psi_in,
                                                     const K_Vectors& kv)
{
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::AllocationZero);
    }
#endif
    const std::size_t local_size = para_orb.nloc > 0 ? static_cast<std::size_t>(para_orb.nloc) : 0;
    workspace_.resize(local_size, para_orb.nrow, para_orb.get_block_size());
    std::fill(workspace_.c_matrix.begin(), workspace_.c_matrix.end(), std::complex<double>(0.0, 0.0));
    std::fill(workspace_.out_matrix.begin(), workspace_.out_matrix.end(), std::complex<double>(0.0, 0.0));
    std::fill(workspace_.ipiv.begin(), workspace_.ipiv.end(), 0);
    std::complex<double>* midmatrix = workspace_.midmatrix.data();
    std::complex<double>* C_matrix = workspace_.c_matrix.data();
    std::complex<double>* out_matrix = workspace_.out_matrix.data();
#ifdef ABACUS_BERRY_DIAGNOSTICS
    std::complex<double> local_determinant(1.0, 0.0);
    std::vector<std::complex<double>> reference_local_matrix;
    if (this->determinant_reference_requested())
    {
        reference_local_matrix.resize(local_size);
    }
#endif
    berryphase_lcao::DeterminantPhase local_phase;
    int info = 0;
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::AllocationZero);
    }
#endif

    this->prepare_midmatrix_pblas(ucell,ik_L, ik_R, dk, midmatrix, para_orb, kv);

    char transa = 'C';
    char transb = 'N';
    int occBands = occ_bands;
    int nlocal = PARAM.globalv.nlocal;
    std::complex<double> alpha = {1.0, 0.0}, beta = {0.0, 0.0};
    int one = 1;
#ifdef __MPI
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::Gemm1);
    }
#endif
    ScalapackConnector::gemm(transa,
            transb,
            occBands,
            nlocal,
            nlocal,
            alpha,
            &psi_in[0](ik_L, 0, 0),
            one,
            one,
            para_orb.desc,
            midmatrix,
            one,
            one,
            para_orb.desc,
            beta,
            C_matrix,
            one,
            one,
            para_orb.desc);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::Gemm1);
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::Gemm2);
    }
#endif

    ScalapackConnector::gemm(transb,
            transb,
            occBands,
            occBands,
            nlocal,
            alpha,
            C_matrix,
            one,
            one,
            para_orb.desc,
            &psi_in[0](ik_R, 0, 0),
            one,
            one,
            para_orb.desc,
            beta,
            out_matrix,
            one,
            one,
            para_orb.desc);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (this->determinant_reference_requested() && !reference_local_matrix.empty())
    {
        reference_local_matrix = workspace_.out_matrix;
    }
#endif
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::Gemm2);
    }
#endif

    int* ipiv = workspace_.ipiv.data();
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::Lu);
    }
#endif
    ScalapackConnector::getrf(occBands, occBands, out_matrix, one, one, para_orb.desc, ipiv, &info);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::Lu);
        diagnostics_->record_lu_info(info);
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::PivotDeterminant);
    }
#endif

    local_phase = berryphase_lcao::determinant_phase_from_local_lu(occBands, para_orb, out_matrix, ipiv);
    if (info != 0)
    {
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        local_phase.phase = invalid;
        local_phase.log_abs = invalid;
    }
#ifdef ABACUS_BERRY_DIAGNOSTICS
    // Keep the raw determinant only for the existing diagnostic magnitude
    // fields.  The production phase below uses the logarithmic path and does
    // not form this potentially overflowing product when diagnostics are off.
    if (diagnostics_ != nullptr)
    {
        local_determinant = berryphase_lcao::determinant_from_local_lu(occBands, para_orb, out_matrix, ipiv);
        if (info != 0)
        {
            const double invalid = std::numeric_limits<double>::quiet_NaN();
            local_determinant = std::complex<double>(invalid, invalid);
        }
    }
#endif
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::PivotDeterminant);
    }
#endif
#endif

#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr)
    {
        diagnostics_->start_stage(BerryPhaseDiagnostics::Stage::Allreduce);
    }
#endif
    const berryphase_lcao::DeterminantPhase determinant_phase =
        berryphase_lcao::reduce_determinant_phase(local_phase);
    const std::complex<double> result = berryphase_lcao::complex_from_determinant_phase(determinant_phase);
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (this->link_order_ >= 2 && this->determinant_order_compare_requested())
    {
        this->compare_determinant_orders(ucell, ik_L, ik_R, dk, occ_bands, para_orb, psi_in, kv, result);
    }
    if (this->determinant_reference_requested())
    {
        this->compare_determinant_reference(ik_L, ik_R, occ_bands, para_orb, reference_local_matrix, determinant_phase);
    }
    if (this->exact_link_reference_requested()
        && this->exact_link_reference_matches_direction(dk)
        && this->exact_link_reference_count_ < this->exact_link_reference_limit())
    {
        ++this->exact_link_reference_count_;
        this->compare_exact_determinant_reference(
            ucell, ik_L, ik_R, dk, occ_bands, para_orb, psi_in, kv, determinant_phase);
    }
    if (diagnostics_ != nullptr)
    {
        diagnostics_->stop_stage(BerryPhaseDiagnostics::Stage::Allreduce);
        const std::complex<double> raw_result = berryphase_lcao::reduce_determinant_product(local_determinant);
        diagnostics_->record_determinant(std::abs(raw_result), std::isfinite(std::abs(raw_result)));
    }
#endif
    if (!berryphase_lcao::determinant_phase_is_defined(determinant_phase)
        || !berryphase_lcao::determinant_has_defined_phase(0, result))
    {
        std::ostringstream message;
        message << "invalid Berry determinant phase: local_lu_info=" << info << ", phase=(" << result.real() << ","
                << result.imag() << "), log_abs=" << determinant_phase.log_abs
                << "; this Berry sample is marked NaN while TD propagation continues";
        ModuleBase::WARNING("unkOverlap_lcao::det_berryphase", message.str());
        const double invalid = std::numeric_limits<double>::quiet_NaN();
        return std::complex<double>(invalid, invalid);
    }
    return result;
}
