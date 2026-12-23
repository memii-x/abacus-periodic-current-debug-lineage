#include "unk_overlap_lcao.h"

#include <exception>
#include "source_base/complexmatrix.h"
#include "source_base/parallel_reduce.h"
#include "source_base/parallel_comm.h" // use POOL_WORLD, etc.
#include "source_io/module_parameter/parameter.h"
#include "ctime"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <tuple>
#ifdef ABACUS_BERRY_DIAGNOSTICS
#include "berryphase_diagnostics.h"
#endif
#include "berryphase_lcao_determinant.h"

namespace
{
bool descriptor_is_initialized(const int* descriptor)
{
    return descriptor != nullptr && (descriptor[0] == 1 || descriptor[0] == 2) && descriptor[1] >= 0
           && descriptor[2] > 0 && descriptor[3] > 0 && descriptor[8] > 0;
}

// A distributed rank with no local coefficients must still enter collectives,
// but must not form a reference to a nonexistent Psi element.
const std::complex<double>* berry_wavefunction_data(
    const psi::Psi<std::complex<double>>* states, const int ik,
    const Parallel_Orbitals& pv, const std::complex<double>& empty)
{
    // WFC storage follows the band distribution, not the square H/S matrix
    // distribution. A rank may own AO rows while owning no WFC columns;
    // dereferencing Psi in that case is invalid even though the matrix nloc
    // is nonzero. The scalar is still passed to the collectives.
#ifdef __MPI
    const bool has_wfc_layout = descriptor_is_initialized(pv.desc_wfc);
    const bool no_local_wfc = has_wfc_layout ? (pv.nloc_wfc == 0) : (pv.nloc == 0);
#else
    const bool no_local_wfc = pv.nloc == 0;
#endif
    if (states == nullptr || no_local_wfc)
    {
        return &empty;
    }
    return &states[0](ik, 0, 0);
}
}

unkOverlap_lcao::unkOverlap_lcao()
{
}

unkOverlap_lcao::~unkOverlap_lcao()
{
}

void unkOverlap_lcao::set_endpoint_vector_potential(const ModuleBase::Vector3<double>& a_ha)
{
    if (!std::isfinite(a_ha.x) || !std::isfinite(a_ha.y) || !std::isfinite(a_ha.z))
    {
        throw std::invalid_argument("Nonfinite Berry endpoint vector potential");
    }
    endpoint_A_ha_ = a_ha;
}

void unkOverlap_lcao::capture_integral_layout(const Parallel_Orbitals& pv)
{
    capture_layout(pv);
}

bool unkOverlap_lcao::can_reuse_integrals(const UnitCell& ucell,
                                         const LCAO_Orbitals& orb,
                                         const Parallel_Orbitals& pv,
                                         const int nkstot) const
{
    if (!cell_geometry_matches(ucell) || orbital_owner_ != &orb
        || kpoints_number != nkstot || basis_kmesh_ != orb.get_kmesh()
        || basis_dk_ != orb.get_dk() || basis_dr_ != orb.get_dR()
        || basis_rmax_ != orb.get_Rmax() || !layout_matches(pv)
        || orbital_info_.size() * ucell.get_npol() != static_cast<std::size_t>(pv.get_global_row_size()))
    {
        return false;
    }
    if (rcut_orb_.size() != static_cast<std::size_t>(orb.get_ntype()))
    {
        return false;
    }
    for (int type = 0; type < orb.get_ntype(); ++type)
    {
        if (rcut_orb_[type] != orb.Phi[type].getRcut())
        {
            return false;
        }
    }
    return true;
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
}

void unkOverlap_lcao::init(const UnitCell& ucell,
                           const int nkstot,
                           const LCAO_Orbitals& orb,
                           const int link_order)
{
    orbital_owner_ = &orb;
    basis_kmesh_ = orb.get_kmesh();
    basis_dk_ = orb.get_dk();
    basis_dr_ = orb.get_dR();
    basis_rmax_ = orb.get_Rmax();
    if (link_order != 1 && link_order != 2)
    {
        ModuleBase::WARNING_QUIT("unkOverlap_lcao::init", "Berry link order must be 1 or 2");
    }
    this->link_order_ = link_order;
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

    const int auxiliary_lmax = this->link_order_ >= 2 ? 2 : 1;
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
    // The number of overlaps between atomic orbitals 1 and atomic orbitals 2,
    // or the number of R, is empty when there is no overlap
    this->invalidate_overlap_cache();
    // The global orbital ordering follows the current cell's atom/orbital
    // layout.  Rebuild this compact index at the structural rebuild boundary,
    // even when the total number of orbitals happens to be unchanged.
    this->build_orbital_index(ucell);
    const int npol = ucell.get_npol();
    const std::size_t nlocal = PARAM.globalv.nlocal / npol;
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
                        const int orb_index_in_NLOCAL_1 = ucell.itiaiw2iwt(T1, I1, 0) / npol + iw1;
                        for (int iw2 = 0; iw2 < atom2->nw; iw2++)
                        {
                            const int orb_index_in_NLOCAL_2 = ucell.itiaiw2iwt(T2, I2, 0) / npol + iw2;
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
    const int npol = ucell.get_npol();
    const std::size_t nlocal = PARAM.globalv.nlocal / npol;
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

    for (std::size_t iw1 = 0; iw1 < nlocal; ++iw1)
    {
        for (std::size_t iw2 = 0; iw2 < nlocal; ++iw2)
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
                                             << second[5] << ")" << std::endl;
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
    const std::size_t allocated_size = std::max(std::size_t(1), local_size);
    midmatrix.resize(allocated_size);
    c_matrix.resize(allocated_size);
    out_matrix.resize(allocated_size);
    const long long pivot_length = static_cast<long long>(std::max(local_rows, 0))
                                   + static_cast<long long>(std::max(block_size, 0));
    const std::size_t pivot_size = static_cast<std::size_t>(std::max(1LL, pivot_length));
    ipiv.resize(pivot_size);
}

void unkOverlap_lcao::build_orbital_index(const UnitCell& ucell)
{
    const int npol = ucell.get_npol();
    const std::size_t nlocal = PARAM.globalv.nlocal / npol;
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
    second_cache_valid_ = false;
    second_contractions_.clear();
    ++overlap_generation_;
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
        || geometry_cache_.a1 != ucell.a1 || geometry_cache_.a2 != ucell.a2 || geometry_cache_.a3 != ucell.a3
        || geometry_cache_.orbital_counts.size() != static_cast<std::size_t>(ucell.ntype))
    {
        return false;
    }

    std::size_t atom_index = 0;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        if (geometry_cache_.orbital_counts[it] != ucell.atoms[it].nw
            || geometry_cache_.angular_cutoffs[it] != ucell.atoms[it].nwl
            || geometry_cache_.radial_counts[it] != ucell.atoms[it].l_nchi)
        {
            return false;
        }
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
    geometry_cache_.orbital_counts.clear();
    geometry_cache_.angular_cutoffs.clear();
    geometry_cache_.radial_counts.clear();
    for (int it = 0; it < ucell.ntype; ++it)
    {
        geometry_cache_.orbital_counts.push_back(ucell.atoms[it].nw);
        geometry_cache_.angular_cutoffs.push_back(ucell.atoms[it].nwl);
        geometry_cache_.radial_counts.push_back(ucell.atoms[it].l_nchi);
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
    ++layout_epoch_;
    second_cache_valid_ = false;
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
    local_elements_.clear();
    local_phase_ids_.clear();
    phase_keys_.clear();
    phase_values_.clear();
    unique_translations_.clear();
    phase_cache_valid_ = false;
    field_phase_cache_valid_ = false;

    const int npol = ucell.get_npol();
    const std::size_t nlocal = PARAM.globalv.nlocal / npol;
    if (orbital_info_.size() != nlocal || pv.nrow < 0 || pv.ncol < 0 || pv.nloc < 0
        || static_cast<long long>(pv.nrow) * static_cast<long long>(pv.ncol) != static_cast<long long>(pv.nloc)
        || orb1_orb2_R.size() != nlocal || psi_psi.size() != nlocal || psi_r_psi.size() != nlocal
        || (this->link_order_ >= 2 && psi_rr_psi.size() != nlocal))
    {
        local_cache_valid_ = false;
        return false;
    }

    std::map<ModuleBase::Vector3<double>, std::size_t> translation_ids;
    std::map<PhaseKey, std::size_t> phase_ids;
    for (int ilc = 0; ilc < pv.ncol; ++ilc)
    {
        const int spinor_column = pv.local2global_col(ilc);
        const int global_column = spinor_column / npol;
        if (global_column < 0 || static_cast<std::size_t>(global_column) >= nlocal)
        {
            local_cache_valid_ = false;
            return false;
        }
        for (int ilr = 0; ilr < pv.nrow; ++ilr)
        {
            const int spinor_row = pv.local2global_row(ilr);
            if (spinor_row % npol != spinor_column % npol) { continue; }
            const int global_row = spinor_row / npol;
            if (global_row < 0 || static_cast<std::size_t>(global_row) >= nlocal)
            {
                local_cache_valid_ = false;
                return false;
            }

            if (orb1_orb2_R[global_row].size() != nlocal || psi_psi[global_row].size() != nlocal
                || psi_r_psi[global_row].size() != nlocal
                || (this->link_order_ >= 2 && psi_rr_psi[global_row].size() != nlocal))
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
            if (overlaps.size() < translations.size() || position_overlaps.size() < translations.size()
                || (second_position_overlaps != nullptr && second_position_overlaps->size() < translations.size()))
            {
                local_cache_valid_ = false;
                return false;
            }

            LocalElement element;
            element.global_row = spinor_row;
            element.global_column = spinor_column;
            element.local_index = ilc * pv.nrow + ilr;
            element.translations = &translations;
            element.overlaps = &overlaps;
            element.position_overlaps = &position_overlaps;
            element.second_position_overlaps = second_position_overlaps;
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

void unkOverlap_lcao::refresh_phase_cache(const int ik_R,
                                          const ModuleBase::Vector3<double>& dk,
                                          const ModuleBase::Vector3<double>& k_R,
                                          const UnitCell& ucell)
{
    if (phase_cache_valid_ && phase_cache_generation_ == overlap_generation_ && phase_cache_ik_R_ == ik_R
        && phase_cache_dk_ == dk && phase_cache_k_R_ == k_R && phase_cache_lat0_ == ucell.lat0
        && phase_cache_A_ == endpoint_A_ha_)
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
        const double bloch_angle = (k_R * R - dk * tau1) * ModuleBase::TWO_PI;
        const double field_angle = field_phase_arguments_[phase_key.translation_id];
        phase_values_[phase_id] = berryphase_lcao::link_phase(bloch_angle, field_angle);
    }

    phase_cache_valid_ = true;
    phase_cache_generation_ = overlap_generation_;
    phase_cache_ik_R_ = ik_R;
    phase_cache_dk_ = dk;
    phase_cache_k_R_ = k_R;
    phase_cache_lat0_ = ucell.lat0;
    phase_cache_A_ = endpoint_A_ha_;
}

void unkOverlap_lcao::refresh_field_phase_cache(const UnitCell& ucell)
{
    if (field_phase_cache_valid_ && field_phase_lat0_ == ucell.lat0 && field_phase_A_ == endpoint_A_ha_)
    {
        return;
    }

    field_phase_arguments_.resize(unique_translations_.size());
    for (std::size_t iR = 0; iR < unique_translations_.size(); ++iR)
    {
        field_phase_arguments_[iR] = endpoint_A_ha_ * unique_translations_[iR] * ucell.lat0;
    }
    field_phase_cache_valid_ = true;
    field_phase_lat0_ = ucell.lat0;
    field_phase_A_ = endpoint_A_ha_;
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
    const int npol = ucell.get_npol();
    if (orbital_info_.size() * npol != static_cast<std::size_t>(PARAM.globalv.nlocal))
    {
        this->build_orbital_index(ucell);
    }
    std::fill(midmatrix, midmatrix + pv.nloc, std::complex<double>(0.0, 0.0));
    const ModuleBase::Vector3<double> q = dk * ucell.tpiba;
    for (int row = 0; row < pv.nrow; ++row)
    {
        for (int col = 0; col < pv.ncol; ++col)
        {
            const int spinor_row = pv.local2global_row(row);
            const int spinor_col = pv.local2global_col(col);
            const int iw_row = spinor_row / npol;
            const int iw_col = spinor_col / npol;
            if (spinor_row % npol == spinor_col % npol)
            {
                const int index = col * pv.nrow + row;
                const ModuleBase::Vector3<double>& tau1
                    = ucell.atoms[orbital_info_[iw_row].atom_type].tau[orbital_info_[iw_row].atom_index];
                const std::vector<ModuleBase::Vector3<double>>& translations = orb1_orb2_R[iw_row][iw_col];
                for (std::size_t iR = 0; iR < translations.size(); ++iR)
                {
                    const double arg_td = endpoint_A_ha_ * translations[iR] * ucell.lat0;
                    const double bloch_angle = (kv.kvec_c[ik_R] * translations[iR] - dk * tau1) * ModuleBase::TWO_PI;
                    const std::complex<double> kRn_phase = berryphase_lcao::link_phase(bloch_angle, arg_td);
                    double quadratic = 0.0;
                    if (this->link_order_ >= 2)
                    {
                        const SecondPositionMoment& second = psi_rr_psi[iw_row][iw_col][iR];
                        quadratic = q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
                                    + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
                                    + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
                    }
                    const std::complex<double> orb_overlap(psi_psi[iw_row][iw_col][iR] - 0.5 * quadratic,
                                                            (-q * psi_r_psi[iw_row][iw_col][iR]));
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
    Parallel_Reduce::reduce_comm(&local_mismatch_count, &global_mismatch_count, 1, MPI_SUM, DIAG_WORLD);
    Parallel_Reduce::reduce_comm(&local_nonfinite_count, &global_nonfinite_count, 1, MPI_SUM, DIAG_WORLD);
    Parallel_Reduce::reduce_comm(&maximum_absolute_difference, &global_maximum_absolute_difference, 1, MPI_MAX, DIAG_WORLD);
    Parallel_Reduce::reduce_comm(&maximum_relative_difference, &global_maximum_relative_difference, 1, MPI_MAX, DIAG_WORLD);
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
    Parallel_Reduce::reduce_comm(&maximum_absolute_difference, &global_maximum_absolute_difference, 1, MPI_MAX, DIAG_WORLD);
    Parallel_Reduce::reduce_comm(&maximum_relative_difference, &global_maximum_relative_difference, 1, MPI_MAX, DIAG_WORLD);
    Parallel_Reduce::reduce_comm(&nonfinite_count, &global_nonfinite_count, 1, MPI_SUM, DIAG_WORLD);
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
    const std::size_t wfc_size = para_orb.nloc_wfc > 0 ? static_cast<std::size_t>(para_orb.nloc_wfc) : local_size;
    const std::size_t eij_size = para_orb.nloc_Eij > 0 ? static_cast<std::size_t>(para_orb.nloc_Eij) : local_size;
    const std::size_t allocated_size = std::max(std::size_t(1), std::max(local_size, std::max(wfc_size, eij_size)));
    const int* wfc_desc = descriptor_is_initialized(para_orb.desc_wfc) ? para_orb.desc_wfc : para_orb.desc;
    const int* wfc_transposed_desc = descriptor_is_initialized(para_orb.desc_wfc1) ? para_orb.desc_wfc1 : para_orb.desc;
    const int* eij_desc = descriptor_is_initialized(para_orb.desc_Eij) ? para_orb.desc_Eij : para_orb.desc;
    const std::complex<double> empty(0.0, 0.0);
    const auto* left_wfc = berry_wavefunction_data(psi_in, ik_L, para_orb, empty);
    const auto* right_wfc = berry_wavefunction_data(psi_in, ik_R, para_orb, empty);
    std::vector<std::complex<double>> first_order_midmatrix(allocated_size, std::complex<double>(0.0, 0.0));
    const int saved_link_order = this->link_order_;
    this->link_order_ = 1;
    this->prepare_midmatrix_legacy(ucell, ik_R, dk, first_order_midmatrix.data(), para_orb, kv);
    this->link_order_ = saved_link_order;

    const int occBands = occ_bands;
    const int nlocal = para_orb.get_global_row_size();
    const int one = 1;
    const std::complex<double> alpha = {1.0, 0.0};
    const std::complex<double> beta = {0.0, 0.0};
    std::vector<std::complex<double>> first_order_c(allocated_size, std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> first_order_out(allocated_size, std::complex<double>(0.0, 0.0));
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
                             left_wfc,
                             one,
                             one,
                             wfc_desc,
                             first_order_midmatrix.data(),
                             one,
                             one,
                             para_orb.desc,
                             beta,
                             first_order_c.data(),
                             one,
                             one,
                             wfc_transposed_desc);
    ScalapackConnector::gemm('N',
                             'N',
                             occBands,
                             occBands,
                             nlocal,
                             alpha,
                             first_order_c.data(),
                             one,
                             one,
                             wfc_transposed_desc,
                             right_wfc,
                             one,
                             one,
                             wfc_desc,
                             beta,
                             first_order_out.data(),
                             one,
                             one,
                             eij_desc);
    ScalapackConnector::getrf(
        occBands, occBands, first_order_out.data(), one, one, eij_desc, first_order_ipiv.data(), &first_order_info);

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
#endif

bool unkOverlap_lcao::refresh_second_contraction_cache(const ModuleBase::Vector3<double>& q)
{
    const char* enabled = std::getenv("ABACUS_BERRY_Q_CACHE");
    const bool disabled = enabled != nullptr && enabled[0] == '0' && enabled[1] == '\0';
    if (link_order_ != 2 || disabled)
    {
        return false;
    }
    if (second_cache_valid_ && second_cache_q_ == q && second_cache_order_ == link_order_
        && second_cache_epoch_ == layout_epoch_ && second_cache_generation_ == overlap_generation_
        && second_contractions_.size() == local_elements_.size())
    {
        return true;
    }
    second_cache_valid_ = false;
    second_contractions_.assign(local_elements_.size(), std::vector<double>());
    for (std::size_t index = 0; index < local_elements_.size(); ++index)
    {
        const LocalElement& element = local_elements_[index];
        if (element.second_position_overlaps == nullptr
            || element.second_position_overlaps->size() != element.translations->size())
        {
            return false;
        }
        auto& values = second_contractions_[index];
        values.reserve(element.translations->size());
        for (const auto& second : *element.second_position_overlaps)
        {
            const double contraction = q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
                                       + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
                                       + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
            if (!std::isfinite(contraction))
            {
                return false;
            }
            values.push_back(contraction);
        }
    }
    second_cache_q_ = q;
    second_cache_order_ = link_order_;
    second_cache_epoch_ = layout_epoch_;
    second_cache_generation_ = overlap_generation_;
    second_cache_valid_ = true;
    return true;
}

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
    const bool use_second_cache = use_cached_elements && this->refresh_second_contraction_cache(q);
    if (use_cached_elements)
    {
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
            std::complex<double> value(0.0, 0.0);
            for (std::size_t iR = 0; iR < translations.size(); ++iR)
            {
                const std::complex<double>& kRn_phase = phase_values_[local_phase_ids_[element.phase_offset + iR]];
                double quadratic = 0.0;
                if (this->link_order_ >= 2 && second_position_overlaps != nullptr)
                {
                    if (use_second_cache)
                    {
                        quadratic = second_contractions_[static_cast<std::size_t>(element_index)][iR];
                    }
                    else
                    {
                        const SecondPositionMoment& second = (*second_position_overlaps)[iR];
                        quadratic = q.x * q.x * second[0] + 2.0 * q.x * q.y * second[1]
                                    + 2.0 * q.x * q.z * second[2] + q.y * q.y * second[3]
                                    + 2.0 * q.y * q.z * second[4] + q.z * q.z * second[5];
                    }
                }
                const double linear = q * position_overlaps[iR];
                const std::complex<double> orb_overlap = berryphase_lcao::taylor_link_overlap(overlaps[iR], linear, quadratic);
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

std::array<std::complex<double>, 3> unkOverlap_lcao::relative_second_order_link_gradient_xyz(
    const OrbitalInfo& row, const OrbitalInfo& column, const ModuleBase::Vector3<double>& distance,
    const ModuleBase::Vector3<double>& q) const
{
    const ModuleBase::Vector3<double> origin;
    const int row_type = row.atom_type;
    const int column_type = column.atom_type;
    const int row_l = row.angular_momentum;
    const int column_l = column.angular_momentum;
    const int row_n = row.radial_index;
    const int column_n = column.radial_index;
    const int row_m = row.magnetic_index;
    const int column_m = column.magnetic_index;

    const auto& s = center2_orb11.at(row_type).at(column_type).at(row_l).at(row_n).at(column_l).at(column_n);
    const auto& r = center2_orb21_r.at(row_type).at(column_type).at(row_l).at(row_n).at(column_l).at(column_n);
    const auto& scalar = center2_orb21_r2_scalar.at(row_type).at(column_type).at(row_l).at(row_n)
                                              .at(column_l).at(column_n);
    const auto& tensor = center2_orb21_r2_tensor.at(row_type).at(column_type).at(row_l).at(row_n)
                                              .at(column_l).at(column_n);

    const auto overlap = s.cal_overlap_interpolant_gradient(origin, distance, row_m, column_m);
    const auto rx = r.cal_overlap_interpolant_gradient(origin, distance, row_m, 1, column_m);
    const auto ry = r.cal_overlap_interpolant_gradient(origin, distance, row_m, 2, column_m);
    const auto rz = r.cal_overlap_interpolant_gradient(origin, distance, row_m, 0, column_m);
    const double cartesian_prefactor = std::sqrt(ModuleBase::FOUR_PI / 3.0);
    const auto scalar_gradient = scalar.cal_overlap_interpolant_gradient(origin, distance, row_m, 0, column_m);
    std::array<ModuleBase::Vector3<double>, 5> tensor_gradient;
    for (int m = 0; m < 5; ++m)
    {
        tensor_gradient[m] = tensor.cal_overlap_interpolant_gradient(origin, distance, row_m, m, column_m);
    }
    std::array<std::complex<double>, 3> gradient;
    for (int cart = 0; cart < 3; ++cart)
    {
        const double linear = cartesian_prefactor * (-q.x * rx[cart] - q.y * ry[cart] + q.z * rz[cart]);
        const SecondPositionMoment second = berryphase_lcao::cartesian_second_position_moment(
            std::sqrt(ModuleBase::FOUR_PI) * scalar_gradient[cart], tensor_gradient[0][cart],
            tensor_gradient[1][cart], tensor_gradient[2][cart], tensor_gradient[3][cart], tensor_gradient[4][cart]);
        const double quadratic = berryphase_lcao::second_position_contraction(q, second);
        gradient[cart] = berryphase_lcao::taylor_link_overlap(overlap[cart], linear, quadratic);
    }
    return gradient;
}

std::complex<double> unkOverlap_lcao::relative_second_order_link_gradient(
    const OrbitalInfo& row, const OrbitalInfo& column, const ModuleBase::Vector3<double>& distance,
    const ModuleBase::Vector3<double>& q, const int cart) const
{
    return relative_second_order_link_gradient_xyz(row, column, distance, q)[cart];
}

std::vector<std::complex<double>> unkOverlap_lcao::second_order_link_derivative(
    const UnitCell& ucell, const int right_k, const ModuleBase::Vector3<double>& dk,
    const Parallel_Orbitals& pv, const K_Vectors& kv, const int atom, const int cart)
{
    if (link_order_ != 2 || atom < 0 || atom >= ucell.nat || cart < 0 || cart >= 3
        || right_k < 0 || right_k >= static_cast<int>(kv.kvec_c.size()))
    {
        throw std::invalid_argument("order-two Berry link derivative requires valid k, atom and direction");
    }
    if (!ensure_local_element_cache(ucell, pv))
    {
        throw std::invalid_argument("order-two Berry link derivative requires moments of the current geometry");
    }
    this->refresh_phase_cache(right_k, dk, kv.kvec_c[right_k], ucell);
    const auto q = dk * ucell.tpiba;
    const int npol = ucell.get_npol();
    std::vector<std::complex<double>> derivative(pv.nloc);
    for (const LocalElement& element : local_elements_)
    {
        const OrbitalInfo& row = orbital_info_[element.global_row / npol];
        const OrbitalInfo& column = orbital_info_[element.global_column / npol];
        const bool move_row = atom == ucell.itia2iat(row.atom_type, row.atom_index);
        const bool move_column = atom == ucell.itia2iat(column.atom_type, column.atom_index);
        const int relative_shift = static_cast<int>(move_column) - static_cast<int>(move_row);
        if (!move_row && !move_column)
        {
            continue;
        }
        const auto& row_tau = ucell.atoms[row.atom_type].tau[row.atom_index];
        const auto& column_tau = ucell.atoms[column.atom_type].tau[column.atom_index];
        for (std::size_t image = 0; image < element.translations->size(); ++image)
        {
            const std::size_t phase_index = local_phase_ids_[element.phase_offset + image];
            const std::complex<double> phase = phase_values_[phase_index];
            if (relative_shift != 0)
            {
                const auto distance = (column_tau - row_tau + (*element.translations)[image]) * ucell.lat0;
                const auto relative_gradient = relative_second_order_link_gradient(row, column, distance, q, cart);
                derivative[element.local_index] += static_cast<double>(relative_shift) * phase * relative_gradient;
            }
            if (move_row)
            {
                const double overlap = (*element.overlaps)[image];
                const double linear = q * (*element.position_overlaps)[image];
                const double quadratic = berryphase_lcao::second_position_contraction(q,
                    (*element.second_position_overlaps)[image]);
                const auto link = berryphase_lcao::taylor_link_overlap(overlap, linear, quadratic);
                const std::complex<double> phase_gradient(0.0, -q[cart]);
                derivative[element.local_index] += phase_gradient * phase * link;
            }
        }
    }
    return derivative;
}

std::array<double, 3> unkOverlap_lcao::contract_second_order_link_derivatives(
    const UnitCell& ucell, const ModuleBase::Vector3<double>& dk,
    const Parallel_Orbitals& pv, const K_Vectors& kv,
    const std::vector<int>& right_k, const std::vector<ModuleBase::ComplexMatrix>& adjoints,
    const int atom, const bool threads)
{
    using Complex = std::complex<double>;
    if (link_order_ != 2 || atom < 0 || atom >= ucell.nat || right_k.size() != adjoints.size()
        || !ensure_local_element_cache(ucell, pv))
    {
        throw std::invalid_argument("invalid order-two link contraction geometry or layout");
    }
    const int npol = ucell.get_npol();
    // Spin channels share spatial integrals and phases, but each rank contracts
    // only the AO entries it actually owns in the block-cyclic distribution.
    std::map<std::pair<int, int>, std::vector<int>> spatial;
    for (int i = 0; i < static_cast<int>(local_elements_.size()); ++i)
    {
        const auto& element = local_elements_[i];
        const auto& row = orbital_info_[element.global_row / npol];
        const auto& column = orbital_info_[element.global_column / npol];
        if (atom == ucell.itia2iat(row.atom_type, row.atom_index)
            || atom == ucell.itia2iat(column.atom_type, column.atom_index))
        {
            spatial[{element.global_row / npol, element.global_column / npol}].push_back(i);
        }
    }
    std::vector<std::vector<int>> groups;
    std::vector<std::vector<Complex>> coefficients;
    for (const auto& entry : spatial)
    {
        groups.push_back(entry.second);
        coefficients.emplace_back(local_elements_[entry.second.front()].translations->size(), Complex{});
    }
    const int count = static_cast<int>(groups.size());
    for (int left = 0; left < static_cast<int>(right_k.size()); ++left)
    {
        const int right = right_k[left];
        if (right < 0 || right >= static_cast<int>(kv.kvec_c.size())
            || adjoints[left].nr != pv.get_global_row_size() || adjoints[left].nc != pv.get_global_col_size())
        {
            throw std::invalid_argument("invalid endpoint or adjoint in order-two link contraction");
        }
        // Cache mutation stays outside OpenMP; workers only read its values.
        refresh_phase_cache(right, dk, kv.kvec_c[right], ucell);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(threads)
#endif
        for (int group = 0; group < count; ++group)
        {
            const auto& element = local_elements_[groups[group].front()];
            Complex weight = 0.0;
            for (const int index : groups[group])
            {
                const auto& spin = local_elements_[index];
                weight += std::conj(adjoints[left](spin.global_row, spin.global_column));
            }
            for (std::size_t image = 0; image < coefficients[group].size(); ++image)
            {
                coefficients[group][image] += weight * phase_values_[local_phase_ids_[element.phase_offset + image]];
            }
        }
    }
    const auto q = dk * ucell.tpiba;
    std::vector<std::array<double, 3>> contributions(count, {{0.0, 0.0, 0.0}});
    std::vector<std::exception_ptr> errors(count);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) if(threads)
#endif
    for (int group = 0; group < count; ++group)
    {
        try
        {
            const auto& element = local_elements_[groups[group].front()];
            const auto& row = orbital_info_[element.global_row / npol];
            const auto& column = orbital_info_[element.global_column / npol];
            const bool move_row = atom == ucell.itia2iat(row.atom_type, row.atom_index);
            const bool move_column = atom == ucell.itia2iat(column.atom_type, column.atom_index);
            const int relative = static_cast<int>(move_column) - static_cast<int>(move_row);
            const auto& row_tau = ucell.atoms[row.atom_type].tau[row.atom_index];
            const auto& column_tau = ucell.atoms[column.atom_type].tau[column.atom_index];
            for (std::size_t image = 0; image < coefficients[group].size(); ++image)
            {
                std::array<Complex, 3> gradient = {{0.0, 0.0, 0.0}};
                if (relative != 0)
                {
                    const auto distance = (column_tau - row_tau + (*element.translations)[image]) * ucell.lat0;
                    gradient = relative_second_order_link_gradient_xyz(row, column, distance, q);
                    for (auto& component : gradient) { component *= relative; }
                }
                if (move_row)
                {
                    const double linear = q * (*element.position_overlaps)[image];
                    const double quadratic = berryphase_lcao::second_position_contraction(q,
                        (*element.second_position_overlaps)[image]);
                    const auto link = berryphase_lcao::taylor_link_overlap((*element.overlaps)[image], linear, quadratic);
                    for (int cart = 0; cart < 3; ++cart) { gradient[cart] += Complex(0.0, -q[cart]) * link; }
                }
                for (int cart = 0; cart < 3; ++cart)
                {
                    contributions[group][cart] += std::real(coefficients[group][image] * gradient[cart]);
                }
            }
        }
        catch (...) { errors[group] = std::current_exception(); }
    }
    for (const auto& error : errors) { if (error) { std::rethrow_exception(error); } }
    std::array<double, 3> result = {{0.0, 0.0, 0.0}};
    for (const auto& part : contributions)
    {
        for (int cart = 0; cart < 3; ++cart) { result[cart] += part[cart]; }
    }
    return result;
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
    const std::size_t wfc_size = para_orb.nloc_wfc > 0 ? static_cast<std::size_t>(para_orb.nloc_wfc) : local_size;
    const std::size_t eij_size = para_orb.nloc_Eij > 0 ? static_cast<std::size_t>(para_orb.nloc_Eij) : local_size;
    const std::size_t workspace_size = std::max(local_size, std::max(wfc_size, eij_size));
    workspace_.resize(workspace_size, para_orb.nrow, para_orb.get_block_size());
    std::fill(workspace_.c_matrix.begin(), workspace_.c_matrix.end(), std::complex<double>(0.0, 0.0));
    std::fill(workspace_.out_matrix.begin(), workspace_.out_matrix.end(), std::complex<double>(0.0, 0.0));
    std::fill(workspace_.ipiv.begin(), workspace_.ipiv.end(), 0);
    std::complex<double>* midmatrix = workspace_.midmatrix.data();
    std::complex<double>* C_matrix = workspace_.c_matrix.data();
    std::complex<double>* out_matrix = workspace_.out_matrix.data();
#ifdef ABACUS_BERRY_DIAGNOSTICS
    std::complex<double> local_determinant(1.0, 0.0);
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
    int nlocal = para_orb.get_global_row_size();
    std::complex<double> alpha = {1.0, 0.0}, beta = {0.0, 0.0};
    int one = 1;
#ifdef __MPI
    const int* wfc_desc = descriptor_is_initialized(para_orb.desc_wfc) ? para_orb.desc_wfc : para_orb.desc;
    const int* wfc_transposed_desc = descriptor_is_initialized(para_orb.desc_wfc1) ? para_orb.desc_wfc1 : para_orb.desc;
    const int* eij_desc = descriptor_is_initialized(para_orb.desc_Eij) ? para_orb.desc_Eij : para_orb.desc;
    const std::complex<double> empty(0.0, 0.0);
    const auto* left_wfc = berry_wavefunction_data(psi_in, ik_L, para_orb, empty);
    const auto* right_wfc = berry_wavefunction_data(psi_in, ik_R, para_orb, empty);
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
            left_wfc,
            one,
            one,
                             wfc_desc,
            midmatrix,
            one,
            one,
            para_orb.desc,
            beta,
            C_matrix,
            one,
            one,
            wfc_transposed_desc);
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
            wfc_transposed_desc,
            right_wfc,
            one,
            one,
            wfc_desc,
            beta,
            out_matrix,
            one,
            one,
            eij_desc);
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
    ScalapackConnector::getrf(occBands, occBands, out_matrix, one, one, eij_desc, ipiv, &info);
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

bool unkOverlap_lcao::compute_string_phases_lcao(const UnitCell& ucell,
                                                 const std::vector<std::vector<int>>& k_index,
                                                 const int nppstr,
                                                 const ModuleBase::Vector3<double>& dk,
                                                 const int occ_bands,
                                                 const Parallel_Orbitals& para_orb,
                                                 const psi::Psi<std::complex<double>>* psi_in,
                                                 const K_Vectors& kv,
                                                 std::vector<double>& phik)
{
    int ranks = 1;
    int me = 0;
#ifdef __MPI
    const MPI_Comm comm = para_orb.comm();
    if (comm == MPI_COMM_NULL)
    {
        return false;
    }
    std::unique_ptr<Parallel::ParaWorld> world = Parallel::ParaWorld::make_mpi_ptr("berry_lcao", comm);
    ranks = world->size();
    me = world->rank();
#endif

    int eligible = 1;
    const char* dist_env = std::getenv("ABACUS_BERRY_DISTRIBUTED");
    if (dist_env != nullptr && (std::strcmp(dist_env, "0") == 0 || std::strcmp(dist_env, "off") == 0))
    {
        eligible = 0;
    }
#ifdef ABACUS_BERRY_DIAGNOSTICS
    if (diagnostics_ != nullptr || prepare_compare_requested()
        || link_order_compare_requested() || determinant_order_compare_requested())
    {
        eligible = 0;
    }
    const char* legacy_env = std::getenv("ABACUS_BERRY_PREPARE_LEGACY");
    if (legacy_env != nullptr && legacy_env[0] == '1' && legacy_env[1] == '\0')
    {
        eligible = 0;
    }
#endif

    const int total_string = static_cast<int>(k_index.size());
    const int nlocal = para_orb.get_global_row_size();
    const int nk = kv.get_nks();
    const int npol = ucell.get_npol();
    if (eligible
        && (total_string <= 0 || nppstr < 2 || occ_bands <= 0 || nlocal <= 0 || nlocal > 1024
            || psi_in == nullptr || ucell.atoms == nullptr || nk <= 0 || nk != kv.get_nkstot()
            || static_cast<int>(kv.kvec_c.size()) < nk || psi_in->get_nk() < nk
            || occ_bands > nlocal || npol <= 0 || nlocal % npol != 0))
    {
        eligible = 0;
    }
    if (eligible && orbital_info_.size() * static_cast<std::size_t>(npol) != static_cast<std::size_t>(nlocal))
    {
        this->build_orbital_index(ucell);
    }
    const std::size_t n_spatial_sz = orbital_info_.size();
    if (eligible
        && (n_spatial_sz * static_cast<std::size_t>(npol) != static_cast<std::size_t>(nlocal)
            || orb1_orb2_R.size() != n_spatial_sz
            || psi_psi.size() != n_spatial_sz
            || psi_r_psi.size() != n_spatial_sz))
    {
        eligible = 0;
    }
    if (eligible)
    {
        const bool require_second = this->link_order_ >= 2;
        if (require_second && psi_rr_psi.size() != n_spatial_sz)
        {
            eligible = 0;
        }
        for (std::size_t iw1 = 0; iw1 < n_spatial_sz && eligible; ++iw1)
        {
            if (orb1_orb2_R[iw1].size() != n_spatial_sz
                || psi_psi[iw1].size() != n_spatial_sz
                || psi_r_psi[iw1].size() != n_spatial_sz
                || (require_second && psi_rr_psi[iw1].size() != n_spatial_sz))
            {
                eligible = 0;
                break;
            }
            for (std::size_t iw2 = 0; iw2 < n_spatial_sz; ++iw2)
            {
                const std::size_t nr = orb1_orb2_R[iw1][iw2].size();
                if (psi_psi[iw1][iw2].size() != nr || psi_r_psi[iw1][iw2].size() != nr
                    || (require_second && psi_rr_psi[iw1][iw2].size() != nr))
                {
                    eligible = 0;
                    break;
                }
            }
        }
    }

    // Verify uniform dk and valid k indices across all strings.
    if (eligible)
    {
        for (int s = 0; s < total_string; ++s)
        {
            if (static_cast<int>(k_index[s].size()) < nppstr)
            {
                eligible = 0;
                break;
            }
            for (int p = 0; p < nppstr; ++p)
            {
                if (k_index[s][p] < 0 || k_index[s][p] >= nk)
                {
                    eligible = 0;
                    break;
                }
            }
            if (!eligible)
            {
                break;
            }
            if (nppstr > 2)
            {
                const ModuleBase::Vector3<double> str_dk = kv.kvec_c[k_index[s][1]] - kv.kvec_c[k_index[s][0]];
                if ((str_dk - dk).norm2() > 1.0e-22)
                {
                    eligible = 0;
                    break;
                }
            }
        }
    }

    int local_cols = para_orb.ncol;
    int global_bands = nlocal;
#ifdef __MPI
    if (eligible)
    {
        const bool has_wfc_desc = descriptor_is_initialized(para_orb.desc_wfc);
        if (has_wfc_desc)
        {
            if (para_orb.desc_wfc[1] != para_orb.desc[1] || para_orb.desc_wfc[2] != nlocal
                || para_orb.desc_wfc[4] != para_orb.desc[4] || para_orb.desc_wfc[5] != para_orb.desc[5]
                || para_orb.desc_wfc[6] != 0 || para_orb.desc_wfc[7] != 0 || para_orb.desc_wfc[8] != para_orb.nrow)
            {
                eligible = 0;
            }
            else
            {
                local_cols = para_orb.ncol_bands;
                global_bands = para_orb.desc_wfc[3];
            }
        }
    }
#endif
    if (eligible
        && (para_orb.nrow < 0 || local_cols < 0 || local_cols > para_orb.ncol
            || occ_bands > global_bands || !psi_in->get_k_first()
            || psi_in->get_nbands() < local_cols || psi_in->get_nbasis() != para_orb.nrow))
    {
        eligible = 0;
    }

#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&eligible, 1, MPI_MIN, comm);
#endif
    if (!eligible)
    {
        return false;
    }

    const int extent = nlocal * occ_bands;

    // Build local-to-global mapping for occupied wavefunction columns [0, occ_bands).
    std::vector<int> local_src_indices;
    std::vector<int> local_dst_indices;
    local_dst_indices.push_back(0);
    for (int lc = 0; lc < local_cols; ++lc)
    {
        const int gcol = para_orb.local2global_col(lc);
        if (gcol < 0 || gcol >= occ_bands)
        {
            continue;
        }
        for (int lr = 0; lr < para_orb.nrow; ++lr)
        {
            const int grow = para_orb.local2global_row(lr);
            if (grow < 0 || grow >= nlocal)
            {
                continue;
            }
            local_src_indices.push_back(lc * para_orb.nrow + lr);
            local_dst_indices.push_back(grow + nlocal * gcol);
        }
    }
    const int active = static_cast<int>(local_src_indices.size());
    local_dst_indices[0] = active;

    // Partition strings across ranks and determine each rank's unique k-points.
    std::vector<int> str_begin(ranks);
    std::vector<int> str_end(ranks);
    std::vector<std::vector<int>> rank_k(ranks);
    for (int r = 0; r < ranks; ++r)
    {
        str_begin[r] = static_cast<int>(1LL * total_string * r / ranks);
        str_end[r] = static_cast<int>(1LL * total_string * (r + 1) / ranks);
        std::vector<int>& ks = rank_k[r];
        for (int s = str_begin[r]; s < str_end[r]; ++s)
        {
            for (int p = 0; p < nppstr; ++p)
            {
                ks.push_back(k_index[s][p]);
            }
        }
        std::sort(ks.begin(), ks.end());
        ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
    }

    // Exchange local occupied-column maps and verify exact global coverage.
    std::vector<std::vector<int>> maps(ranks);
    int coverage_ok = 1;
    std::vector<int> seen(extent, 0);
#ifdef __MPI
    const std::vector<int> all_indices = Parallel_Reduce::allgather_comm(local_dst_indices, comm);
    std::size_t cursor = 0;
    for (int r = 0; r < ranks; ++r)
    {
        if (cursor >= all_indices.size())
        {
            coverage_ok = 0;
            break;
        }
        const int length = all_indices[cursor++];
        if (length < 0 || cursor + static_cast<std::size_t>(length) > all_indices.size())
        {
            coverage_ok = 0;
            break;
        }
        maps[r].assign(all_indices.begin() + cursor, all_indices.begin() + cursor + length);
        cursor += static_cast<std::size_t>(length);
        for (int idx : maps[r])
        {
            if (idx < 0 || idx >= extent)
            {
                coverage_ok = 0;
                break;
            }
            ++seen[idx];
        }
    }
#else
    maps[0].assign(local_dst_indices.begin() + 1, local_dst_indices.end());
    for (int idx : maps[0])
    {
        if (idx < 0 || idx >= extent)
        {
            coverage_ok = 0;
            break;
        }
        ++seen[idx];
    }
#endif
    if (coverage_ok)
    {
        for (int count : seen)
        {
            if (count != 1)
            {
                coverage_ok = 0;
                break;
            }
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&coverage_ok, 1, MPI_MIN, comm);
#endif
    if (!coverage_ok)
    {
        return false;
    }

    // Gather occupied wavefunctions for this rank's owned strings in one alltoallv.
    const std::vector<int>& my_k = rank_k[me];
    const int my_k_count = static_cast<int>(my_k.size());
    std::vector<int> k_to_owned(nk, -1);
    for (int idx = 0; idx < my_k_count; ++idx)
    {
        k_to_owned[my_k[idx]] = idx;
    }

    std::vector<int> send_counts(ranks, 0);
    std::vector<int> send_offsets(ranks, 0);
    std::vector<int> recv_counts(ranks, 0);
    std::vector<int> recv_offsets(ranks, 0);
    long long total_send = 0;
    long long total_recv = 0;
    for (int r = 0; r < ranks; ++r)
    {
        const long long sc = static_cast<long long>(rank_k[r].size()) * static_cast<long long>(active);
        const long long rc = static_cast<long long>(my_k_count) * static_cast<long long>(maps[r].size());
        if (sc > std::numeric_limits<int>::max() || rc > std::numeric_limits<int>::max()
            || total_send + sc > std::numeric_limits<int>::max()
            || total_recv + rc > std::numeric_limits<int>::max())
        {
            coverage_ok = 0;
            break;
        }
        send_counts[r] = static_cast<int>(sc);
        send_offsets[r] = static_cast<int>(total_send);
        recv_counts[r] = static_cast<int>(rc);
        recv_offsets[r] = static_cast<int>(total_recv);
        total_send += sc;
        total_recv += rc;
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&coverage_ok, 1, MPI_MIN, comm);
#endif
    if (!coverage_ok)
    {
        return false;
    }

    std::vector<std::complex<double>> send_buf(static_cast<std::size_t>(total_send) + 1);
    std::vector<std::complex<double>> recv_buf(static_cast<std::size_t>(total_recv) + 1);
    if (active > 0)
    {
        const std::complex<double> empty(0.0, 0.0);
        for (int r = 0; r < ranks; ++r)
        {
            std::complex<double>* dst_r = send_buf.data() + send_offsets[r];
            const std::vector<int>& ks = rank_k[r];
            const int nkr = static_cast<int>(ks.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (nkr >= 16)
#endif
            for (int ik_idx = 0; ik_idx < nkr; ++ik_idx)
            {
                const std::complex<double>* src = berry_wavefunction_data(psi_in, ks[ik_idx], para_orb, empty);
                std::complex<double>* dst = dst_r + static_cast<std::size_t>(ik_idx) * static_cast<std::size_t>(active);
                for (int j = 0; j < active; ++j)
                {
                    dst[j] = src[local_src_indices[j]];
                }
            }
        }
    }
#ifdef __MPI
    Parallel::alltoallv_complex(send_buf.data(), send_counts.data(), send_offsets.data(),
                                recv_buf.data(), recv_counts.data(), recv_offsets.data(), *world);
#else
    std::copy_n(send_buf.data(), total_send, recv_buf.data());
#endif
    std::vector<std::complex<double>>().swap(send_buf);

    std::vector<std::complex<double>> owned_wfc(
        static_cast<std::size_t>(my_k_count) * static_cast<std::size_t>(extent));
    for (int r = 0; r < ranks; ++r)
    {
        const std::vector<int>& map_r = maps[r];
        const int len_r = static_cast<int>(map_r.size());
        if (len_r == 0 || my_k_count == 0)
        {
            continue;
        }
        const std::complex<double>* src_r = recv_buf.data() + recv_offsets[r];
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (my_k_count >= 16)
#endif
        for (int ik_idx = 0; ik_idx < my_k_count; ++ik_idx)
        {
            const std::complex<double>* src = src_r + static_cast<std::size_t>(ik_idx) * static_cast<std::size_t>(len_r);
            std::complex<double>* dst = owned_wfc.data() + static_cast<std::size_t>(ik_idx) * static_cast<std::size_t>(extent);
            for (int j = 0; j < len_r; ++j)
            {
                dst[map_r[j]] = src[j];
            }
        }
    }
    std::vector<std::complex<double>>().swap(recv_buf);

    // Precompute the dk- and A-dependent static overlap coefficients once for all links.
    struct StaticLinkTerm
    {
        int row;
        int col;
        int r_id;
        std::complex<double> term;
    };
    std::vector<ModuleBase::Vector3<double>> unique_R;
    std::map<std::tuple<double, double, double>, int> r_lookup;
    std::vector<StaticLinkTerm> static_terms;
    const int n_spatial = static_cast<int>(orbital_info_.size());
    const ModuleBase::Vector3<double> q = dk * ucell.tpiba;
    for (int iw_row = 0; iw_row < n_spatial; ++iw_row)
    {
        const ModuleBase::Vector3<double>& tau1
            = ucell.atoms[orbital_info_[iw_row].atom_type].tau[orbital_info_[iw_row].atom_index];
        const double tau_angle = -(dk * tau1) * ModuleBase::TWO_PI;
        for (int iw_col = 0; iw_col < n_spatial; ++iw_col)
        {
            const std::vector<ModuleBase::Vector3<double>>& translations = orb1_orb2_R[iw_row][iw_col];
            if (translations.empty())
            {
                continue;
            }
            const std::vector<double>& overlaps = psi_psi[iw_row][iw_col];
            const std::vector<ModuleBase::Vector3<double>>& pos_overlaps = psi_r_psi[iw_row][iw_col];
            const bool use_second = (this->link_order_ >= 2 && iw_row < static_cast<int>(psi_rr_psi.size())
                                     && iw_col < static_cast<int>(psi_rr_psi[iw_row].size())
                                     && psi_rr_psi[iw_row][iw_col].size() == translations.size());
            for (std::size_t iR = 0; iR < translations.size(); ++iR)
            {
                const ModuleBase::Vector3<double>& R = translations[iR];
                const std::tuple<double, double, double> key(R.x, R.y, R.z);
                int r_id = 0;
                const auto it = r_lookup.find(key);
                if (it == r_lookup.end())
                {
                    r_id = static_cast<int>(unique_R.size());
                    r_lookup.emplace(key, r_id);
                    unique_R.push_back(R);
                }
                else
                {
                    r_id = it->second;
                }
                const double field_angle = endpoint_A_ha_ * R * ucell.lat0;
                const std::complex<double> static_phase = berryphase_lcao::link_phase(tau_angle, field_angle);
                double quadratic = 0.0;
                if (use_second)
                {
                    quadratic = berryphase_lcao::second_position_contraction(q, psi_rr_psi[iw_row][iw_col][iR]);
                }
                const double linear = q * pos_overlaps[iR];
                const std::complex<double> orb_ov = berryphase_lcao::taylor_link_overlap(overlaps[iR], linear, quadratic);
                static_terms.push_back({iw_row, iw_col, r_id, static_phase * orb_ov});
            }
        }
    }

    // Evaluate owned Berry strings in parallel using local BLAS/LAPACK.
    std::vector<double> local_phik(total_string, 0.0);
    std::vector<int> string_ok(total_string, 1);
    const int my_str_begin = str_begin[me];
    const int my_str_end = str_end[me];
    const int num_unique_r = static_cast<int>(unique_R.size());
    const std::size_t num_terms = static_terms.size();
    const double pi = std::acos(-1.0);
    const std::complex<double> one_c(1.0, 0.0);
    const std::complex<double> zero_c(0.0, 0.0);

#ifdef _OPENMP
#pragma omp parallel if (my_str_end - my_str_begin > 1)
#endif
    {
        std::vector<std::complex<double>> k_phases(num_unique_r);
        std::vector<std::complex<double>> midmatrix(static_cast<std::size_t>(nlocal) * static_cast<std::size_t>(nlocal));
        std::vector<std::complex<double>> c_mat(static_cast<std::size_t>(occ_bands) * static_cast<std::size_t>(nlocal));
        std::vector<std::complex<double>> out_mat(static_cast<std::size_t>(occ_bands) * static_cast<std::size_t>(occ_bands));
        std::vector<int> ipiv(occ_bands);

#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
        for (int istring = my_str_begin; istring < my_str_end; ++istring)
        {
            std::complex<double> zeta(1.0, 0.0);
            bool ok = true;
            for (int k_start = 0; k_start < nppstr - 1; ++k_start)
            {
                const int ik_L = k_index[istring][k_start];
                const int ik_R = k_index[istring][k_start + 1];
                const ModuleBase::Vector3<double>& k_R = kv.kvec_c[ik_R];
                for (int r_id = 0; r_id < num_unique_r; ++r_id)
                {
                    const double angle = (k_R * unique_R[r_id]) * ModuleBase::TWO_PI;
                    k_phases[r_id] = std::complex<double>(std::cos(angle), std::sin(angle));
                }
                std::fill(midmatrix.begin(), midmatrix.end(), zero_c);
                if (npol == 1)
                {
                    for (std::size_t t = 0; t < num_terms; ++t)
                    {
                        const StaticLinkTerm& st = static_terms[t];
                        midmatrix[static_cast<std::size_t>(st.col) * static_cast<std::size_t>(nlocal) + st.row]
                            += k_phases[st.r_id] * st.term;
                    }
                }
                else
                {
                    for (std::size_t t = 0; t < num_terms; ++t)
                    {
                        const StaticLinkTerm& st = static_terms[t];
                        const std::complex<double> val = k_phases[st.r_id] * st.term;
                        const int base_row = npol * st.row;
                        const int base_col = npol * st.col;
                        for (int s = 0; s < npol; ++s)
                        {
                            midmatrix[static_cast<std::size_t>(base_col + s) * static_cast<std::size_t>(nlocal)
                                      + (base_row + s)] += val;
                        }
                    }
                }

                const std::complex<double>* left_wfc
                    = owned_wfc.data() + static_cast<std::size_t>(k_to_owned[ik_L]) * static_cast<std::size_t>(extent);
                const std::complex<double>* right_wfc
                    = owned_wfc.data() + static_cast<std::size_t>(k_to_owned[ik_R]) * static_cast<std::size_t>(extent);

                BlasConnector::gemm_cm('C', 'N', occ_bands, nlocal, nlocal, one_c,
                                       left_wfc, nlocal, midmatrix.data(), nlocal,
                                       zero_c, c_mat.data(), occ_bands);
                BlasConnector::gemm_cm('N', 'N', occ_bands, occ_bands, nlocal, one_c,
                                       c_mat.data(), occ_bands, right_wfc, nlocal,
                                       zero_c, out_mat.data(), occ_bands);

                int info = 0;
                zgetrf_(&occ_bands, &occ_bands, out_mat.data(), &occ_bands, ipiv.data(), &info);
                berryphase_lcao::DeterminantPhase det_phase;
                if (info != 0)
                {
                    ok = false;
                    break;
                }
                for (int ib = 0; ib < occ_bands; ++ib)
                {
                    const std::complex<double> diag = out_mat[static_cast<std::size_t>(ib) * occ_bands + ib];
                    const double mag = std::abs(diag);
                    if (!berryphase_lcao::complex_is_finite(diag) || !std::isfinite(mag) || mag <= 0.0)
                    {
                        ok = false;
                        break;
                    }
                    det_phase.phase += std::arg(diag);
                    det_phase.log_abs += std::log(mag);
                    if (ipiv[ib] != ib + 1)
                    {
                        det_phase.phase += pi;
                    }
                }
                if (!ok)
                {
                    break;
                }
                const std::complex<double> link_det = berryphase_lcao::complex_from_determinant_phase(det_phase);
                if (!berryphase_lcao::determinant_phase_is_defined(det_phase)
                    || !berryphase_lcao::determinant_has_defined_phase(0, link_det))
                {
                    ok = false;
                    break;
                }
                zeta *= link_det;
            }
            if (!ok || !berryphase_lcao::determinant_has_defined_phase(0, zeta))
            {
                string_ok[istring] = 0;
                continue;
            }
            const double phase = std::log(zeta).imag();
            if (!std::isfinite(phase))
            {
                string_ok[istring] = 0;
                continue;
            }
            local_phik[istring] = phase;
        }
    }

    int numeric_ok = 1;
    for (int istring = my_str_begin; istring < my_str_end; ++istring)
    {
        if (!string_ok[istring])
        {
            numeric_ok = 0;
            break;
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(&numeric_ok, 1, MPI_MIN, comm);
#endif
    if (!numeric_ok)
    {
        return false;
    }

#ifdef __MPI
    Parallel_Reduce::reduce_comm_in_place(local_phik.data(), total_string, MPI_SUM, comm);
#endif
    phik = std::move(local_phik);
    return true;
}
