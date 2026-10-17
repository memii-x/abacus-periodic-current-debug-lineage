#include "rt_berry_observer.h"
#include "berryphase.h"
#include "rt_berry_math.h"

#include <cmath>
#include <iomanip>
#include <stdexcept>

namespace ModuleIO
{
RTBerryObserver::RTBerryObserver(const std::string& output_dir, const Parallel_Orbitals* pv,
                                 const bool writer, std::ostream& running_log)
    : pv_(pv)
{
    if (writer)
    {
        const std::string path = output_dir + "berry_pol.csv";
        output_.open(path.c_str(), std::ios::out | std::ios::trunc);
        if (!output_)
        {
            throw std::runtime_error("Cannot create " + path);
        }
        running_log << "Created " << path << '\n';
        output_ << "step,time_fs,Ax_ha,Ay_ha,Az_ha,phase_a,phase_b,phase_c,"
                   "Pa_e_bohr,Pb_e_bohr,Pc_e_bohr,Px_C_m2,Py_C_m2,Pz_C_m2\n";
        output_ << std::scientific << std::setprecision(17);
    }
}

RTBerryObserver::~RTBerryObserver() = default;

void RTBerryObserver::observe(const UnitCell& ucell, const Grid_Driver& gd, const K_Vectors& kv,
                              const LCAO_Orbitals& orb, const int step, const double time_fs,
                              const ModuleBase::Vector3<double>& endpoint_a,
                              const psi::Psi<std::complex<double>>* wavefunctions,
                              const ModulePW::PW_Basis* rhopw, const ModulePW::PW_Basis_K* wfcpw)
{
    if (!berry_)
    {
        const int full_grid_size = kv.nmp[0] * kv.nmp[1] * kv.nmp[2];
        if (full_grid_size <= 0 || kv.get_nkstot() != full_grid_size)
        {
            throw std::runtime_error("RT Berry validation requires the complete regular k grid");
        }
        // Geometry and orbital integrals are constant in this fixed-ion validation.
        berry_.reset(new berryphase(pv_));
        berry_->lcao_init(ucell, gd, kv, orb);
        berry_->get_occupation_bands();
    }
    berry_->lcao_method.set_endpoint_vector_potential(endpoint_a);
    const ModuleBase::Vector3<double> lattice[3] = {ucell.a1, ucell.a2, ucell.a3};
    const ModuleBase::Vector3<double> reciprocal[3] = {
        {ucell.G.e11, ucell.G.e12, ucell.G.e13},
        {ucell.G.e21, ucell.G.e22, ucell.G.e23},
        {ucell.G.e31, ucell.G.e32, ucell.G.e33}};
    double phase[3] = {};
    double raw[3] = {};
    for (int axis = 0; axis < 3; ++axis)
    {
        const int direction = axis + 1;
        berry_->direction = direction;
        berry_->set_kpoints(kv, direction);
        double electronic = 0.0;
        int electronic_modulus = 0;
        const int npwx = wfcpw->npwk_max;
        berry_->Berry_Phase(ucell, berry_->occ_nbands, electronic, electronic_modulus,
                            npwx, wavefunctions, rhopw, wfcpw, kv);
        double ionic = 0.0;
        bool odd_ion = false;
        for (int it = 0; it < ucell.ntype; ++it)
        {
            const double charge = ucell.atoms[it].ncpp.zv;
            const bool odd = static_cast<int>(charge) % 2 != 0;
            odd_ion = odd_ion || odd;
            const double modulus = odd ? 1.0 : 2.0;
            for (int ia = 0; ia < ucell.atoms[it].na; ++ia)
            {
                const double ion_phase = charge * (ucell.atoms[it].tau[ia] * reciprocal[axis]);
                ionic += ion_phase - modulus * std::round(ion_phase / modulus);
            }
        }
        const double ionic_modulus = odd_ion ? 1.0 : 2.0;
        ionic -= ionic_modulus * std::round(ionic / ionic_modulus);
        phase[axis] = electronic + ionic;
        raw[axis] = phase[axis] * lattice[axis].norm() * ucell.lat0;
        if (!std::isfinite(phase[axis]))
        {
            throw std::runtime_error("Non-finite RT Berry phase");
        }
    }
    // Match the historical Berry output conversion; no empirical scaling.
    ModuleBase::Vector3<double> polarization = rt_berry_cartesian(phase, lattice, ucell.lat0, ucell.omega);
    const double charge_per_bohr2 = 1.60097e-19 / std::pow(5.29177e-11, 2);
    polarization *= charge_per_bohr2;
    if (output_.is_open())
    {
        output_ << step << ',' << time_fs << ',' << endpoint_a.x << ',' << endpoint_a.y << ','
                << endpoint_a.z << ',' << phase[0] << ',' << phase[1] << ',' << phase[2] << ','
                << raw[0] << ',' << raw[1] << ',' << raw[2] << ',' << polarization.x << ','
                << polarization.y << ',' << polarization.z << '\n';
        output_.flush();
        if (!output_)
        {
            throw std::runtime_error("Failed to write RT Berry sample");
        }
    }
}
}
