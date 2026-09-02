#include "td_folding.h"
#include "source_base/libm/libm.h"
#include "source_lcao/module_rt/td_info.h"
namespace module_rt{
namespace
{
std::complex<double> hybrid_phase(const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                                  const ModuleBase::Vector3<int>& r_index,
                                  const ModuleBase::Vector3<double>& At,
                                  const UnitCell* ucell = nullptr)
{
    const auto phase_it = phase_hybrid.find(r_index);
    if (phase_it != phase_hybrid.end())
    {
        return phase_it->second;
    }

    // The phase map is normally initialized from the ordinary HR topology,
    // while auxiliary containers (for example EXX or endpoint caches) can
    // carry additional R keys.  Evaluate those keys from the lattice instead
    // of throwing from map::at.
    if (ucell != nullptr)
    {
        const ModuleBase::Vector3<double> dR = double(r_index.x) * ucell->a1
                                               + double(r_index.y) * ucell->a2
                                               + double(r_index.z) * ucell->a3;
        const double arg_td = At * dR * ucell->lat0;
        double sinp = 0.0;
        double cosp = 0.0;
        ModuleBase::libm::sincos(arg_td, &sinp, &cosp);
        return std::complex<double>(cosp, sinp);
    }

    if (TD_info::td_vel_op != nullptr)
    {
        return TD_info::td_vel_op->phase_hybrid_at(r_index, At);
    }

    // Hybrid folding requires an initialized TD_info object.  Keep the
    // original fail-fast behavior if a caller violates that contract.
    return phase_hybrid.at(r_index);
}
} // namespace

template<typename TR>
void folding_HR_td(const hamilt::HContainer<TR>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const ModuleBase::Vector3<double>& cart_At,
                const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                const int ncol,
                const int hk_type)
{
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int i = 0; i < hR.size_atom_pairs(); ++i)
    {
        hamilt::AtomPair<TR>& tmp = hR.get_atom_pair(i);
        for(int ir = 0;ir < tmp.get_R_size(); ++ir )
        {
            const ModuleBase::Vector3<int> r_index = tmp.get_R_index(ir);
            // cal k_phase
            // if TK==std::complex<double>, kphase is e^{ikR}
            const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);
            const double arg = (kvec_d_in * dR) * ModuleBase::TWO_PI;
            double sinp = 0.0, cosp = 0.0;
            ModuleBase::libm::sincos(arg, &sinp, &cosp);
            std::complex<double> kphase = std::complex<double>(cosp, sinp);
            kphase *= hybrid_phase(phase_hybrid, r_index, cart_At);

            tmp.add_to_matrix(ir, hk, ncol, kphase, hk_type);
        }
    }
}

template<typename TR>
void folding_partial_HR(const UnitCell& ucell,
                const hamilt::HContainer<TR>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const int ix,
                const int ncol,
                const int hk_type)
{
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int i = 0; i < hR.size_atom_pairs(); ++i)
    {
        hamilt::AtomPair<TR>& tmp = hR.get_atom_pair(i);
        for(int ir = 0;ir < tmp.get_R_size(); ++ir )
        {
            const ModuleBase::Vector3<int> r_index = tmp.get_R_index(ir);
            const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);
            const double arg = (kvec_d_in * dR) * ModuleBase::TWO_PI;
            double sinp = 0.0, cosp = 0.0;
            ModuleBase::libm::sincos(arg, &sinp, &cosp);
            std::complex<double> kphase = std::complex<double>(cosp, sinp);
            const ModuleBase::Vector3<double> dR_car = dR * ucell.latvec * ucell.lat0;

            tmp.add_to_matrix(ir, hk, ncol, kphase * ModuleBase::IMAG_UNIT * std::complex<double>(dR_car[ix]), hk_type);
        }
    }
}

template<typename TR>
void folding_partial_HR_td(const UnitCell& ucell,
                        const hamilt::HContainer<TR>& hR,
                        std::complex<double>* hk,
                        const ModuleBase::Vector3<double>& kvec_d_in,
                        const ModuleBase::Vector3<double>& cart_At,
                        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                        const int ix,
                        const int ncol,
                        const int hk_type)
{
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int i = 0; i < hR.size_atom_pairs(); ++i)
    {
        hamilt::AtomPair<TR>& tmp = hR.get_atom_pair(i);
        for(int ir = 0;ir < tmp.get_R_size(); ++ir )
        {
            const ModuleBase::Vector3<int> r_index = tmp.get_R_index(ir);

            //new
            // cal k_phase
            // if TK==std::complex<double>, kphase is e^{ikR}
            const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);
            const double arg = (kvec_d_in * dR) * ModuleBase::TWO_PI;
            double sinp = 0.0, cosp = 0.0;
            ModuleBase::libm::sincos(arg, &sinp, &cosp);
            std::complex<double> kphase = std::complex<double>(cosp, sinp);
            kphase *= hybrid_phase(phase_hybrid, r_index, cart_At, &ucell);
            const ModuleBase::Vector3<double> dR_car = dR * ucell.latvec * ucell.lat0;

            tmp.add_to_matrix(ir, hk, ncol, kphase * ModuleBase::IMAG_UNIT * std::complex<double>(dR_car[ix]), hk_type);
        }
    }
}
void folding_partial_dot(const hamilt::HContainer<double>& dR,
            std::complex<double>* dk,
            const ModuleBase::Vector3<double>& kvec_d_in,
            const int ncol,
            const int hk_type,
            const UnitCell* ucell,
            const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
            const ModuleBase::Vector3<double>& At,
            const ModuleBase::Vector3<double>& Et)
{
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int i = 0; i < dR.size_atom_pairs(); ++i)
    {
        hamilt::AtomPair<double>& tmp = dR.get_atom_pair(i);
        for(int ir = 0;ir < tmp.get_R_size(); ++ir )
        {
            const ModuleBase::Vector3<int> r_index = tmp.get_R_index(ir);
            const int iat1 = tmp.get_atom_i();
            const int iat2 = tmp.get_atom_j();
            // cal k_phase
            // if TK==std::complex<double>, kphase is e^{ikR}
            const ModuleBase::Vector3<double> dR(r_index.x, r_index.y, r_index.z);            
            const double arg = (kvec_d_in * dR) * ModuleBase::TWO_PI;
            double sinp, cosp;
            ModuleBase::libm::sincos(arg, &sinp, &cosp);
            std::complex<double> kphase = std::complex<double>(cosp, sinp);
            kphase *= hybrid_phase(phase_hybrid, r_index, At, ucell);
            ModuleBase::Vector3<double> dtau = ucell->cal_dtau(iat1, iat1, r_index);
            kphase *= Et * dtau * ucell->lat0;
            tmp.add_to_matrix(ir, dk, ncol, kphase, hk_type);
        }
    }
}
template
void folding_HR_td<double>(const hamilt::HContainer<double>& hR,
                        std::complex<double>* hk,
                        const ModuleBase::Vector3<double>& kvec_d_in,
                        const ModuleBase::Vector3<double>& At,
                        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                        const int ncol,
                        const int hk_type);
template
void folding_HR_td<std::complex<double>>(const hamilt::HContainer<std::complex<double>>& hR,
                                        std::complex<double>* hk,
                                        const ModuleBase::Vector3<double>& kvec_d_in,
                                        const ModuleBase::Vector3<double>& At,
                                        const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                                        const int ncol,
                                        const int hk_type);
template
void folding_partial_HR<std::complex<double>>(const UnitCell& ucell,
                const hamilt::HContainer<std::complex<double>>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const int ix,
                const int ncol,
                const int hk_type);
template
void folding_partial_HR<double>(const UnitCell& ucell,
                const hamilt::HContainer<double>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const int ix,
                const int ncol,
                const int hk_type);
template
void folding_partial_HR_td<std::complex<double>>(const UnitCell& ucell,
                const hamilt::HContainer<std::complex<double>>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const ModuleBase::Vector3<double>& cart_At,
                const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                const int ix,
                const int ncol,
                const int hk_type);
template
void folding_partial_HR_td<double>(const UnitCell& ucell,
                const hamilt::HContainer<double>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const ModuleBase::Vector3<double>& cart_At,
                const std::map<ModuleBase::Vector3<int>, std::complex<double>>& phase_hybrid,
                const int ix,
                const int ncol,
                const int hk_type);
}// namespace module_rt
