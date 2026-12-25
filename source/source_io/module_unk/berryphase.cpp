#include "berryphase.h"

#include <cmath>
#include <cstddef>

#include "source_base/module_external/lapack_connector.h"
#include "source_base/timer.h"

#include "source_io/module_parameter/parameter.h"
#include "source_cell/klist.h"

bool berryphase::berry_phase_flag = false;

berryphase::berryphase()
{
    GDIR = PARAM.inp.gdir;
}

#ifdef __LCAO
berryphase::berryphase(const Parallel_Orbitals* paraV_in) : paraV(paraV_in)
{
    GDIR = PARAM.inp.gdir;
}
#endif

berryphase::~berryphase()
{
}

void berryphase::get_occupation_bands()
{
    const bool spinor_lcao = PARAM.inp.basis_type == "lcao" && PARAM.inp.nspin == 4;
    const double degeneracy = spinor_lcao ? 1.0 : ModuleBase::DEGSPIN;
    double occupied_bands = PARAM.inp.nelec / degeneracy;
    if ((occupied_bands - std::floor(occupied_bands)) > 0.0)
    {
        occupied_bands = std::floor(occupied_bands) + 1.0;
    }

    occ_nbands = (int)occupied_bands;
    if (occ_nbands > PARAM.inp.nbands)
    {
        ModuleBase::WARNING_QUIT("berryphase::get_occupation_bands",
                                 "not enough bands for berryphase, increase band numbers.");
    }
}

#ifdef __LCAO
void berryphase::lcao_init(const UnitCell& ucell,
                           const Grid_Driver& gd,
                           const K_Vectors& kv,
                           const LCAO_Orbitals& orb,
                           const int link_order)
{
    ModuleBase::TITLE("berryphase", "lcao_init");
    lcao_method.init(ucell, kv.get_nkstot(), orb, link_order);
    lcao_method.cal_R_number(ucell, gd);
    lcao_method.cal_orb_overlap(ucell);
    if (paraV != nullptr)
    {
        lcao_method.capture_integral_layout(*paraV);
    }
    return;
}
#endif

// this routine depends on kpoint's mp method
void berryphase::set_kpoints(const K_Vectors& kv, const int direction)
{
    ModuleBase::TITLE("berryphase", "set_kpoints");

    const int mp_x = kv.nmp[0]; // no. of kpoints along x
    const int mp_y = kv.nmp[1]; // no. of kpoints along y
    const int mp_z = kv.nmp[2]; // no. of kpoints along z
    const int num_k = int(kv.get_nkstot() / 2);

    if (direction == 1) // x direction calculation
    {
        const int num_string = mp_y * mp_z;

        if (PARAM.inp.nspin == 1 || PARAM.inp.nspin == 4)
        {
            total_string = num_string;
            k_index.resize(total_string);
        }
        else if (PARAM.inp.nspin == 2)
        {
            total_string = 2 * num_string;
            k_index.resize(total_string);
        }

        for (int istring = 0; istring < total_string; istring++)
        {
            k_index[istring].resize(mp_x + 1); // adding 1 means every string from k=0 to k=G
        }

        int string_index = -1;
        for (int iz = 0; iz < mp_z; iz++)
        {
            for (int iy = 0; iy < mp_y; iy++)
            {
                string_index++;
                for (int ix = 0; ix < mp_x; ix++)
                {
                    k_index[string_index][ix] = ix + iy * mp_x + iz * mp_x * mp_y;
                    if (ix == (mp_x - 1)) {
                        k_index[string_index][ix + 1]
                            = k_index[string_index][0];
                    }
                }
            }
        }

        if (PARAM.inp.nspin == 2)
        {
            for (int istring = num_string; istring < total_string; istring++)
            {
                for (int count = 0; count < mp_x + 1; count++)
                {
                    k_index[istring][count] = k_index[istring - num_string][count] + num_k;
                }
            }
        }

        nppstr = mp_x + 1;
    }
    else if (direction == 2) /// compute the y direction
    {
        const int num_string = mp_x * mp_z;

        if (PARAM.inp.nspin == 1 || PARAM.inp.nspin == 4)
        {
            total_string = num_string;
            k_index.resize(total_string);
        }
        else if (PARAM.inp.nspin == 2)
        {
            total_string = 2 * num_string;
            k_index.resize(total_string);
        }

        for (int istring = 0; istring < total_string; istring++)
        {
            k_index[istring].resize(mp_y + 1); // adding 1 means every string from k=0 to k=G
        }

        int string_index = -1;
        for (int iz = 0; iz < mp_z; iz++)
        {
            for (int ix = 0; ix < mp_x; ix++)
            {
                string_index++;
                for (int iy = 0; iy < mp_y; iy++)
                {
                    k_index[string_index][iy] = ix + iy * mp_x + iz * mp_x * mp_y;
                    if (iy == (mp_y - 1)) {
                        k_index[string_index][iy + 1]
                            = k_index[string_index][0];
                    }
                }
            }
        }

        if (PARAM.inp.nspin == 2)
        {
            for (int istring = num_string; istring < total_string; istring++)
            {
                for (int count = 0; count < mp_y + 1; count++)
                {
                    k_index[istring][count] = k_index[istring - num_string][count] + num_k;
                }
            }
        }

        nppstr = mp_y + 1;
    }
    else if (direction == 3) /// compute the z direction
    {
        const int num_string = mp_x * mp_y;

        if (PARAM.inp.nspin == 1 || PARAM.inp.nspin == 4)
        {
            total_string = num_string;
            k_index.resize(total_string);
        }
        else if (PARAM.inp.nspin == 2)
        {
            total_string = 2 * num_string;
            k_index.resize(total_string);
        }

        for (int istring = 0; istring < total_string; istring++)
        {
            k_index[istring].resize(mp_z + 1); // adding 1 means every string from k=0 to k=G
        }

        int string_index = -1;
        for (int iy = 0; iy < mp_y; iy++)
        {
            for (int ix = 0; ix < mp_x; ix++)
            {
                string_index++;
                for (int iz = 0; iz < mp_z; iz++)
                {
                    k_index[string_index][iz] = ix + iy * mp_x + iz * mp_x * mp_y;
                    if (iz == (mp_z - 1)) {
                        k_index[string_index][iz + 1]
                            = k_index[string_index][0];
                    }
                }
            }
        }

        if (PARAM.inp.nspin == 2)
        {
            for (int istring = num_string; istring < total_string; istring++)
            {
                for (int count = 0; count < mp_z + 1; count++)
                {
                    k_index[istring][count] = k_index[istring - num_string][count] + num_k;
                }
            }
        }

        nppstr = mp_z + 1;
    }
}

#include "../../source_base/complexmatrix.h"
double berryphase::stringPhase(const UnitCell& ucell,
                               int index_str,
                               int nbands,
                               const int npwx,
                               const psi::Psi<std::complex<double>>* psi_in,
                               const ModulePW::PW_Basis* rhopw,
                               const ModulePW::PW_Basis_K* wfcpw,
                               const K_Vectors& kv)
{
    std::complex<double> zeta(1.0, 0.0);
    ModuleBase::ComplexMatrix mat(nbands, nbands);
    int ik_1 = 0;
    int ik_2 = 0;
    ModuleBase::Vector3<double> G(0.0, 0.0, 0.0);
    ModuleBase::Vector3<double> dk = kv.kvec_c[k_index[index_str][1]] - kv.kvec_c[k_index[index_str][0]];
    // A one-point string closes onto itself but still spans one reciprocal
    // lattice vector. In particular, slab gdir=0 must not use dk=0 along z.
    if (nppstr == 2)
    {
        const ModuleBase::Vector3<double> reciprocal_vectors[3] = {
            {ucell.G.e11, ucell.G.e12, ucell.G.e13},
            {ucell.G.e21, ucell.G.e22, ucell.G.e23},
            {ucell.G.e31, ucell.G.e32, ucell.G.e33}};
        dk = reciprocal_vectors[direction - 1];
    }

    for (int k_start = 0; k_start < (nppstr - 1); k_start++)
    {
        ik_1 = k_index[index_str][k_start];
        ik_2 = k_index[index_str][k_start + 1];

        if (PARAM.inp.basis_type == "pw")
        {
            for (int mb = 0; mb < nbands; mb++)
            {

                for (int nb = 0; nb < nbands; nb++)
                {

                    if (PARAM.inp.nspin != 4)
                    {
                        if (k_start == (nppstr - 2))
                        {
                            if (direction == 1)
                            {
                                ModuleBase::Vector3<double> tem_G(1.0, 0.0, 0.0);
                                G = tem_G;
                            }
                            if (direction == 2)
                            {
                                ModuleBase::Vector3<double> tem_G(0.0, 1.0, 0.0);
                                G = tem_G;
                            }
                            if (direction == 3)
                            {
                                ModuleBase::Vector3<double> tem_G(0.0, 0.0, 1.0);
                                G = tem_G;
                            }

                            mat(nb, mb) = pw_method.unkdotp_G0(rhopw, wfcpw, ik_1, ik_2, nb, mb, psi_in, G);
                        }
                        else
                        {
                            mat(nb, mb) = pw_method.unkdotp_G(wfcpw, ik_1, ik_2, nb, mb, psi_in);
                        }
                    }
                    else
                    {
                        if (k_start == (nppstr - 2))
                        {
                            if (direction == 1)
                            {
                                ModuleBase::Vector3<double> tem_G(1.0, 0.0, 0.0);
                                G = tem_G;
                            }
                            if (direction == 2)
                            {
                                ModuleBase::Vector3<double> tem_G(0.0, 1.0, 0.0);
                                G = tem_G;
                            }
                            if (direction == 3)
                            {
                                ModuleBase::Vector3<double> tem_G(0.0, 0.0, 1.0);
                                G = tem_G;
                            }

                            mat(nb, mb) = pw_method.unkdotp_soc_G0(rhopw, wfcpw, ik_1, ik_2, nb, mb, psi_in, G);
                        } else {
                            mat(nb, mb) = pw_method.unkdotp_soc_G(wfcpw,
                                                                  ik_1,
                                                                  ik_2,
                                                                  nb,
                                                                  mb,
                                                                  npwx,
                                                                  psi_in);
                        }
                    }

                } // nb

            } // mb

            std::complex<double> det(1.0, 0.0);
            int info = 0;
            std::vector<int> ipiv(nbands);
            LapackConnector::zgetrf(nbands, nbands, mat, nbands, ipiv.data(), &info);
            for (int ib = 0; ib < nbands; ib++)
            {
                if (ipiv[ib] != (ib + 1)) {
                    det = -det * mat(ib, ib);
                } else {
                    det = det * mat(ib, ib);
                }
            }

            zeta = zeta * det;

            // delete[] ipiv;
        }
#ifdef __LCAO
        else if (PARAM.inp.basis_type == "lcao")
        {
            zeta *= lcao_method.det_berryphase(ucell, ik_1, ik_2, dk, nbands, *this->paraV, psi_in, kv);
        }
#endif
    }

    return log(zeta).imag();
}

void berryphase::begin_rt_sample(const int electronic_step)
{
    if (rt_step_ < 0 || electronic_step - rt_step_ != 1)
    {
        for (auto& phases : rt_string_phases_) { phases.clear(); }
    }
    rt_step_ = electronic_step;
}

void berryphase::Berry_Phase(const UnitCell& ucell,
                             int nbands,
                             double& pdl_elec_tot,
                             int& mod_elec_tot,
                             const int npwx,
                             const psi::Psi<std::complex<double>>* psi_in,
                             const ModulePW::PW_Basis* rhopw,
                             const ModulePW::PW_Basis_K* wfcpw,
                             const K_Vectors& kv)
{
    std::complex<double> cave = 0.0;

    std::vector<double> phik(total_string);
    double phik_ave = 0.0;
    std::vector<std::complex<double>> cphik(total_string);
    std::vector<double> wistring(total_string);

    // electron polarization

    // get weight of every std::string
    const auto& inp = PARAM.inp;
    for (int istring = 0; istring < total_string; istring++)
    {
        wistring[istring] = 1.0 / total_string;
        if (inp.nspin == 2) {
            wistring[istring] = wistring[istring] * 2;
        }
    }

    bool computed_lcao = false;
#ifdef __LCAO
    if (inp.basis_type == "lcao" && this->paraV != nullptr && total_string > 0 && nppstr >= 2)
    {
        ModuleBase::Vector3<double> dk = kv.kvec_c[k_index[0][1]] - kv.kvec_c[k_index[0][0]];
        if (nppstr == 2)
        {
            const ModuleBase::Vector3<double> reciprocal_vectors[3] = {
                {ucell.G.e11, ucell.G.e12, ucell.G.e13},
                {ucell.G.e21, ucell.G.e22, ucell.G.e23},
                {ucell.G.e31, ucell.G.e32, ucell.G.e33}};
            dk = reciprocal_vectors[direction - 1];
        }
        computed_lcao = lcao_method.compute_string_phases_lcao(
            ucell, k_index, nppstr, dk, nbands, *this->paraV, psi_in, kv, phik);
    }
#endif
    for (int istring = 0; istring < total_string; istring++)
    {
        if (!computed_lcao)
        {
            phik[istring] = stringPhase(ucell, istring, nbands, npwx, psi_in, rhopw, wfcpw, kv);
        }
        // transfer phase to complex number
        cphik[istring] = std::complex<double>(cos(phik[istring]), sin(phik[istring]));
        cave = cave + std::complex<double>(wistring[istring], 0.0) * cphik[istring];
    }

    const bool valid_cave = std::abs(cave) > 1.0e-12;
    double theta0 = valid_cave ? atan2(cave.imag(), cave.real()) : 0.0;
    double dtheta = 0.0;
    for (int istring = 0; istring < total_string; istring++)
    {
        if (valid_cave)
        {
            cphik[istring] = cphik[istring] / cave;
        }
        dtheta = atan2(cphik[istring].imag(), cphik[istring].real());
        phik[istring] = (theta0 + dtheta) / (2 * ModuleBase::PI);
        // A spatial branch cut can pass through a string between two RT
        // samples. Follow each string before averaging: shifting a single
        // string by one produces a fractional change in the averaged phase.
        const auto& previous = rt_string_phases_[direction - 1];
        if (rt_step_ >= 0 && previous.size() == phik.size())
        {
            phik[istring] += std::round(previous[istring] - phik[istring]);
        }
        phik_ave = phik_ave + wistring[istring] * phik[istring];
    }

    if (rt_step_ >= 0) { rt_string_phases_[direction - 1] = phik; }

    if (inp.nspin == 1)
    {
        pdl_elec_tot = 2 * phik_ave;
    }
    else if (inp.nspin == 2 || inp.nspin == 4)
    {
        pdl_elec_tot = phik_ave;
    }

    if (inp.nspin == 1) // remap to [-1,1]
    {
        pdl_elec_tot = pdl_elec_tot - 2.0 * round(pdl_elec_tot / 2.0);
        mod_elec_tot = 2;
    }
    else if (inp.nspin == 2 || inp.nspin == 4) // remap to [-0.5,0.5]
    {
        pdl_elec_tot = pdl_elec_tot - 1.0 * round(pdl_elec_tot / 1.0);
        mod_elec_tot = 1;
    }

}

double berryphase::unwrapped_hg_phase(const UnitCell& ucell,
                                      const int nspin,
                                      int nbands,
                                      int nbands_down,
                                      int& mod_elec_tot,
                                      const int npwx,
                                      const psi::Psi<std::complex<double>>* psi_in,
                                      const ModulePW::PW_Basis* rhopw,
                                      const ModulePW::PW_Basis_K* wfcpw,
                                      const K_Vectors& kv,
                                      std::vector<double>& string_phases)
{
    const bool continuing = string_phases.size() == static_cast<size_t>(total_string);
    std::vector<double> phik(total_string, 0.0);
    if (nbands_down < 0)
    {
        bool computed_lcao = false;
#ifdef __LCAO
        if (this->paraV != nullptr && total_string > 0 && nppstr >= 2)
        {
            ModuleBase::Vector3<double> dk = kv.kvec_c[k_index[0][1]] - kv.kvec_c[k_index[0][0]];
            if (nppstr == 2)
            {
                const ModuleBase::Vector3<double> reciprocal_vectors[3] = {
                    {ucell.G.e11, ucell.G.e12, ucell.G.e13},
                    {ucell.G.e21, ucell.G.e22, ucell.G.e23},
                    {ucell.G.e31, ucell.G.e32, ucell.G.e33}};
                dk = reciprocal_vectors[direction - 1];
            }
            computed_lcao = lcao_method.compute_string_phases_lcao(
                ucell, k_index, nppstr, dk, nbands, *this->paraV, psi_in, kv, phik);
        }
#endif
        std::vector<std::complex<double>> cphik(total_string);
        std::complex<double> cave(0.0, 0.0);
        const double inv_strings = total_string > 0 ? 1.0 / double(total_string) : 0.0;
        for (int istring = 0; istring < total_string; ++istring)
        {
            if (!computed_lcao)
            {
                phik[istring] = stringPhase(ucell, istring, nbands, npwx, psi_in, rhopw, wfcpw, kv);
            }
            cphik[istring] = std::polar(1.0, phik[istring]);
            cave += inv_strings * cphik[istring];
        }
        const bool valid_cave = std::abs(cave) > 1.0e-12;
        const double theta0 = valid_cave ? std::arg(cave) : 0.0;
        double phik_ave = 0.0;
        for (int istring = 0; istring < total_string; ++istring)
        {
            if (continuing)
            {
                const double raw_cycles = phik[istring] / ModuleBase::TWO_PI;
                phik[istring] = string_phases[istring] + std::remainder(raw_cycles - string_phases[istring], 1.0);
            }
            else
            {
                const double dtheta = valid_cave ? std::arg(cphik[istring] * std::conj(cave)) : std::arg(cphik[istring]);
                phik[istring] = (theta0 + dtheta) / ModuleBase::TWO_PI;
            }
            phik_ave += inv_strings * phik[istring];
        }
        mod_elec_tot = (nspin == 1) ? 2 : 1;
        double pdl = (nspin == 1) ? 2.0 * phik_ave : phik_ave;
        if (!continuing)
        {
            const double shift = std::round(pdl / double(mod_elec_tot));
            pdl -= double(mod_elec_tot) * shift;
            for (int istring = 0; istring < total_string; ++istring)
            {
                phik[istring] -= shift;
            }
        }
        string_phases = phik;
        return pdl;
    }

    const int strings = total_string / 2;
    const double inv_strings = strings > 0 ? 1.0 / double(strings) : 0.0;
    double sum = 0.0;
    for (int spin = 0; spin < 2; ++spin)
    {
        const int count = (spin == 0) ? nbands : nbands_down;
        if (count == 0)
        {
            continue;
        }
        std::vector<double> raw(strings, 0.0);
        std::vector<std::complex<double>> phases(strings);
        std::complex<double> mean(0.0, 0.0);
        for (int j = 0; j < strings; ++j)
        {
            raw[j] = stringPhase(ucell, j + spin * strings, count, npwx, psi_in, rhopw, wfcpw, kv);
            phases[j] = std::polar(1.0, raw[j]);
            mean += inv_strings * phases[j];
        }
        if (!continuing && !(std::abs(mean) > 0.2))
        {
            ModuleBase::WARNING_QUIT("HG links", "Ambiguous spin-resolved Berry phase");
        }
        for (int j = 0; j < strings; ++j)
        {
            const int idx = j + spin * strings;
            if (continuing)
            {
                const double raw_cycles = raw[j] / ModuleBase::TWO_PI;
                phik[idx] = string_phases[idx] + std::remainder(raw_cycles - string_phases[idx], 1.0);
            }
            else
            {
                const double delta = std::arg(phases[j] * std::conj(mean));
                if (!(std::abs(delta) < 0.8 * ModuleBase::PI))
                {
                    ModuleBase::WARNING_QUIT("HG links", "Spin-resolved Berry phase near a cut");
                }
                phik[idx] = (std::arg(mean) + delta) / ModuleBase::TWO_PI;
            }
            sum += inv_strings * phik[idx];
        }
    }
    mod_elec_tot = 1;
    if (!continuing)
    {
        const double shift = std::round(sum);
        sum -= shift;
        const int active_spin = nbands > 0 ? 0 : 1;
        for (int j = 0; j < strings; ++j)
        {
            phik[j + active_spin * strings] -= shift;
        }
    }
    string_phases = phik;
    return sum;
}

void berryphase::Berry_Phase(const UnitCell& ucell,
                             int nbands,
                             double& pdl_elec_tot,
                             int& mod_elec_tot,
                             const int npwx,
                             const psi::Psi<std::complex<double>>* psi_in,
                             const ModulePW::PW_Basis* rhopw,
                             const ModulePW::PW_Basis_K* wfcpw,
                             const K_Vectors& kv,
                             int nbands_down)
{
    if (nbands_down < 0)
    {
        Berry_Phase(ucell, nbands, pdl_elec_tot, mod_elec_tot, npwx, psi_in, rhopw, wfcpw, kv);
        return;
    }
    const int strings = total_string / 2;
    if (PARAM.inp.static_hg())
    {
        // Unwrap each conserved spin channel before combining the polarizations.
        double sum = 0.0;
        for (int spin = 0; spin < 2; ++spin)
        {
            const int count = spin == 0 ? nbands : nbands_down;
            if (count == 0)
            {
                continue;
            }
            std::vector<std::complex<double>> phases(strings);
            std::complex<double> mean{};
            for (int j = 0; j < strings; ++j)
            {
                const double phase = stringPhase(ucell, j + spin * strings, count, npwx, psi_in, rhopw, wfcpw, kv);
                phases[j] = std::polar(1.0, phase);
                mean += phases[j] / double(strings);
            }
            if (!(std::abs(mean) > 0.2))
            {
                ModuleBase::WARNING_QUIT("HG links", "Ambiguous spin-resolved Berry phase");
            }
            for (const auto& z : phases)
            {
                const double delta = std::arg(z * std::conj(mean));
                if (!(std::abs(delta) < 0.8 * ModuleBase::PI))
                {
                    ModuleBase::WARNING_QUIT("HG links", "Spin-resolved Berry phase near a cut");
                }
                sum += (std::arg(mean) + delta) / (ModuleBase::TWO_PI * strings);
            }
        }
        pdl_elec_tot = sum - std::round(sum);
        mod_elec_tot = 1;
        return;
    }
    std::complex<double> cave = 0.0;
    std::vector<double> phik(strings);
    std::vector<std::complex<double>> cphik(strings);
    const double weight = 1.0 / strings;
    for (int istring = 0; istring < strings; ++istring)
    {
        phik[istring] = nbands > 0 ? stringPhase(ucell, istring, nbands, npwx, psi_in, rhopw, wfcpw, kv) : 0.0;
        if (nbands_down > 0)
        {
            phik[istring] += stringPhase(ucell, istring + strings, nbands_down, npwx, psi_in, rhopw, wfcpw, kv);
        }
        cphik[istring] = std::complex<double>(cos(phik[istring]), sin(phik[istring]));
        cave += weight * cphik[istring];
    }
    const double theta0 = atan2(cave.imag(), cave.real());
    double phik_ave = 0.0;
    for (int istring = 0; istring < strings; ++istring)
    {
        cphik[istring] = cphik[istring] / cave;
        const double dtheta = atan2(cphik[istring].imag(), cphik[istring].real());
        phik[istring] = (theta0 + dtheta) / (2 * ModuleBase::PI);
        phik_ave += weight * phik[istring];
    }
    pdl_elec_tot = phik_ave - std::round(phik_ave);
    mod_elec_tot = 1;
}

void berryphase::Macroscopic_polarization(const UnitCell& ucell,
                                          const int npwx,
                                          const psi::Psi<std::complex<double>>* psi_in,
                                          const ModulePW::PW_Basis* rhopw,
                                          const ModulePW::PW_Basis_K* wfcpw,
                                          const K_Vectors& kv)
{
    std::ofstream output;
    if (GlobalV::MY_RANK == 0)
    {
        output.open(PARAM.globalv.global_out_dir + "berry_pol.log");
        if (!output)
        {
            ModuleBase::WARNING_QUIT("berryphase", "Cannot open berry_pol.log");
        }
    }
    Macroscopic_polarization(ucell, npwx, psi_in, rhopw, wfcpw, kv, output);
}

std::vector<int> berryphase::polarization_directions(const int gdir)
{
    if (gdir == 0)
    {
        return {1, 2, 3};
    }
    if (gdir < 1 || gdir > 3)
    {
        throw std::invalid_argument("gdir must be 0, 1, 2 or 3");
    }
    return {gdir};
}

ModuleBase::Vector3<double> berryphase::cartesian_sum(
    const UnitCell& ucell, const std::vector<double>& lattice_phases)
{
    if (lattice_phases.size() != 3)
    {
        throw std::invalid_argument("Cartesian polarization needs three lattice phases");
    }
    const auto sum = lattice_phases[0] * ucell.a1
                     + lattice_phases[1] * ucell.a2
                     + lattice_phases[2] * ucell.a3;
    return (ucell.lat0 / ucell.omega) * sum;
}

void berryphase::Macroscopic_polarization(const UnitCell& ucell,
                                          const int npwx,
                                          const psi::Psi<std::complex<double>>* psi_in,
                                          const ModulePW::PW_Basis* rhopw,
                                          const ModulePW::PW_Basis_K* wfcpw,
                                          const K_Vectors& kv,
                                          std::ostream& output)
{
    ModuleBase::timer::start("berryphase", "Macroscopic_polarization");
    get_occupation_bands();

    output << "\n\n\n\n";
    output << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    output << " |                                                                    |" << std::endl;
    output << " | POLARIZATION CALCULATION:                                          |" << std::endl;
    output << " |                  Modern Theory of Polarization                     |" << std::endl;
    output << " | calculate the Macroscopic polarization of a crystalline insulator  |" << std::endl;
    output << " | by using Berry Phase method.                                       |" << std::endl;
    output << " |                                                                    |" << std::endl;
    output << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;
    output << "\n\n\n\n";

    // ion polarization
    double polarization_ion[3]; // means three lattice vector directions R1，R2，R3
    ModuleBase::GlobalFunc::ZEROS(polarization_ion, 3);
    // reciprocal lattice
    ModuleBase::Vector3<double> rcell_1(ucell.G.e11, ucell.G.e12, ucell.G.e13);
    ModuleBase::Vector3<double> rcell_2(ucell.G.e21, ucell.G.e22, ucell.G.e23);
    ModuleBase::Vector3<double> rcell_3(ucell.G.e31, ucell.G.e32, ucell.G.e33);
    // int *mod_ion = new int[ucell.nat];
    std::vector<int> mod_ion(ucell.nat);
    // double *pdl_ion_R1 = new double[ucell.nat];
    std::vector<double> pdl_ion_R1(ucell.nat);
    // double *pdl_ion_R2 = new double[ucell.nat];
    std::vector<double> pdl_ion_R2(ucell.nat);
    // double *pdl_ion_R3 = new double[ucell.nat];
    std::vector<double> pdl_ion_R3(ucell.nat);
    ModuleBase::GlobalFunc::ZEROS(mod_ion.data(), ucell.nat);
    ModuleBase::GlobalFunc::ZEROS(pdl_ion_R1.data(), ucell.nat);
    ModuleBase::GlobalFunc::ZEROS(pdl_ion_R2.data(), ucell.nat);
    ModuleBase::GlobalFunc::ZEROS(pdl_ion_R3.data(), ucell.nat);

    bool lodd = false;
    int atom_index = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            // should consider fractional electron number
            if (int(ucell.atoms[it].ncpp.zv) % 2 == 1)
            {
                mod_ion[atom_index] = 1;
                lodd = true;
                atom_index++;
            }
            else
            {
                mod_ion[atom_index] = 2;
                atom_index++;
            }
        }
    }

    atom_index = 0;
    for (int it = 0; it < ucell.ntype; it++)
    {
        for (int ia = 0; ia < ucell.atoms[it].na; ia++)
        {
            pdl_ion_R1[atom_index] = ucell.atoms[it].ncpp.zv * (ucell.atoms[it].tau[ia] * rcell_1);
            pdl_ion_R2[atom_index] = ucell.atoms[it].ncpp.zv * (ucell.atoms[it].tau[ia] * rcell_2);
            pdl_ion_R3[atom_index] = ucell.atoms[it].ncpp.zv * (ucell.atoms[it].tau[ia] * rcell_3);
            atom_index++;
        }
    }

    for (int i = 0; i < ucell.nat; i++)
    {
        if (mod_ion[i] == 1)
        {
            pdl_ion_R1[i] = pdl_ion_R1[i] - 1.0 * round(pdl_ion_R1[i] / 1.0);
            pdl_ion_R2[i] = pdl_ion_R2[i] - 1.0 * round(pdl_ion_R2[i] / 1.0);
            pdl_ion_R3[i] = pdl_ion_R3[i] - 1.0 * round(pdl_ion_R3[i] / 1.0);
        }
        else if (mod_ion[i] == 2)
        {
            pdl_ion_R1[i] = pdl_ion_R1[i] - 2.0 * round(pdl_ion_R1[i] / 2.0);
            pdl_ion_R2[i] = pdl_ion_R2[i] - 2.0 * round(pdl_ion_R2[i] / 2.0);
            pdl_ion_R3[i] = pdl_ion_R3[i] - 2.0 * round(pdl_ion_R3[i] / 2.0);
        }

        polarization_ion[0] = polarization_ion[0] + pdl_ion_R1[i];
        polarization_ion[1] = polarization_ion[1] + pdl_ion_R2[i];
        polarization_ion[2] = polarization_ion[2] + pdl_ion_R3[i];
    }
    if (lodd)
    {
        polarization_ion[0] = polarization_ion[0] - 1.0 * round(polarization_ion[0] / 1.0);
        polarization_ion[1] = polarization_ion[1] - 1.0 * round(polarization_ion[1] / 1.0);
        polarization_ion[2] = polarization_ion[2] - 1.0 * round(polarization_ion[2] / 1.0);
    }
    else
    {
        polarization_ion[0] = polarization_ion[0] - 2.0 * round(polarization_ion[0] / 2.0);
        polarization_ion[1] = polarization_ion[1] - 2.0 * round(polarization_ion[1] / 2.0);
        polarization_ion[2] = polarization_ion[2] - 2.0 * round(polarization_ion[2] / 2.0);
    }

    // ion polarization	end

    // calculate Macroscopic polarization modulus because berry phase
    int modulus = 0;
    if ((!lodd) && (PARAM.inp.nspin == 1)) 
    {
        modulus = 2;
    } else {
        modulus = 1;
    }

    // test by jingan
    // output << "ion polarization end" << std::endl;
    // test by jingan

    // Each direction builds its own closed k strings; integral tables are shared.
    const auto directions = polarization_directions(GDIR);
    const ModuleBase::Vector3<double> lattice_vectors[3] = {ucell.a1, ucell.a2, ucell.a3};
    std::vector<double> total_phases(3, 0.0);
    for (const int selected_direction : directions)
    {
        direction = selected_direction;
        set_kpoints(kv, direction);
        double pdl_elec_tot = 0.0;
        int mod_elec_tot = 0;
        Berry_Phase(ucell, occ_nbands, pdl_elec_tot, mod_elec_tot, npwx, psi_in, rhopw, wfcpw, kv);

        const int index = direction - 1;
        const auto& lattice_vector = lattice_vectors[index];
        const double rmod = lattice_vector.norm() * ucell.lat0;
        const double unit1 = rmod;
        const double unit2 = rmod / ucell.omega;
        const double unit3 = unit2 * (1.60097e-19 / pow(5.29177e-11, 2));
        const double total_polarization = pdl_elec_tot + polarization_ion[index];
        total_phases[index] = total_polarization;
        auto polarization_xyz = lattice_vector;
        polarization_xyz.normalize();
        polarization_xyz = total_polarization * polarization_xyz;

        output << " VALUES OF POLARIZATION\n"
               << "  The Ionic Phase: " << std::scientific << std::setprecision(15)
               << polarization_ion[index] << "\n Electronic Phase: " << pdl_elec_tot
               << "\n\nThe calculated polarization direction is in R" << direction << " direction\n";
        output << "\n P = "
               << outFormat(unit1 * total_polarization, unit1 * modulus, unit1 * polarization_xyz)
               << "(e/Omega).bohr\n";
        output << "\n P = "
               << outFormat(unit2 * total_polarization, unit2 * modulus, unit2 * polarization_xyz)
               << "e/bohr^2\n";
        output << "\n P = "
               << outFormat(unit3 * total_polarization, unit3 * modulus, unit3 * polarization_xyz)
               << "C/m^2\n\n";
    }
    if (GDIR == 0)
    {
        const auto total_au = cartesian_sum(ucell, total_phases);
        const double conversion = 1.60097e-19 / pow(5.29177e-11, 2);
        const auto total_si = conversion * total_au;
        output << " TOTAL CARTESIAN POLARIZATION (sum of R1/R2/R3 contributions; branch-dependent)\n"
               << std::scientific << std::setprecision(15)
               << " P_xyz = " << total_au.x << " " << total_au.y << " " << total_au.z << " e/bohr^2\n"
               << " P_xyz = " << total_si.x << " " << total_si.y << " " << total_si.z << " C/m^2\n";
    }
    output.flush();

    ModuleBase::timer::end("berryphase", "Macroscopic_polarization");
    return;
}

std::string berryphase::outFormat(const double polarization,
                                  const double modulus,
                                  const ModuleBase::Vector3<double> project) const
{
    std::stringstream outStr;
    constexpr int berry_output_precision = 15;
    constexpr int berry_output_width = 23;
    outStr << std::setw(berry_output_width) << std::scientific << std::setprecision(berry_output_precision)
           << polarization << "  (mod ";
    outStr << std::setw(berry_output_width) << std::scientific << std::setprecision(berry_output_precision)
           << modulus << ")  (";
    outStr << std::setw(berry_output_width) << std::scientific << std::setprecision(berry_output_precision)
           << project.x << ",";
    outStr << std::setw(berry_output_width) << std::scientific << std::setprecision(berry_output_precision)
           << project.y << ",";
    outStr << std::setw(berry_output_width) << std::scientific << std::setprecision(berry_output_precision)
           << project.z << ") ";

    return outStr.str();
}
