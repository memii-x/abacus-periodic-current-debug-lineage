#include "rho_tau_lcao.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_gint/grid_orbitals.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/unitcell.h"
#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

double LCAO_domain::orbitals2rho(const Parallel_Orbitals& layout,
                               psi::Psi<std::complex<double>>& wavefunctions,
                               const ModuleBase::matrix& weights,
                               const std::vector<ModuleBase::Vector3<double>>& kpoints,
                               const UnitCell& cell,
                               const ModuleBase::Vector3<double>& field_phase,
                               std::vector<hamilt::HContainer<double>*>& dmr,
                               Charge* charge, double nelec, bool check_density)
{
    ModuleBase::timer::start("LCAO_domain", "orbitals2rho");
    const int nk = kpoints.size();
    if (nk != weights.nr || nk != wavefunctions.get_nk())
    {
        throw std::invalid_argument("Orbital density k-point layout mismatch");
    }
    ModuleGint::GridOrbitals orbitals;
    orbitals.basis = layout.get_global_row_size();
    std::vector<std::vector<int>> active(nk);
    for (int k = 0; k < nk; ++k)
    {
        for (int band = 0; band < weights.nc; ++band)
        {
            if (!std::isfinite(weights(k, band)))
            {
                throw std::invalid_argument("Orbital density occupation is nonfinite");
            }
            if (weights(k, band) != 0) { active[k].push_back(band); }
        }
        const int count = active[k].size();
        orbitals.bands = std::max(orbitals.bands, count);
    }
    orbitals.phases.resize(nk);
    orbitals.weights.assign(nk * orbitals.bands, 0);
    const size_t size = static_cast<size_t>(nk) * orbitals.bands * orbitals.basis;
    if (size > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        throw std::length_error("Replicated orbital density coefficients exceed the collective count range");
    }
    orbitals.coefficients.assign(size, std::complex<double>(0, 0));
    const int original_k = wavefunctions.get_current_k();
    for (int k = 0; k < nk; ++k)
    {
        orbitals.phases[k] = kpoints[k] * ModuleBase::TWO_PI;
        orbitals.phases[k].x += (field_phase * cell.a1) * cell.lat0;
        orbitals.phases[k].y += (field_phase * cell.a2) * cell.lat0;
        orbitals.phases[k].z += (field_phase * cell.a3) * cell.lat0;
        wavefunctions.fix_k(k);
        const auto* local = wavefunctions.get_pointer();
        for (size_t band = 0; band < active[k].size(); ++band)
        {
            const int global_band = active[k][band];
            orbitals.weights[k * orbitals.bands + band] = weights(k, global_band);
            const int local_band = layout.global2local_col(global_band);
            if (local_band < 0 || local_band >= wavefunctions.get_nbands()) { continue; }
            for (int orbital = 0; orbital < wavefunctions.get_nbasis(); ++orbital)
            {
                const int global_orbital = layout.local2global_row(orbital);
                const size_t offset = (k * orbitals.bands + band) * orbitals.basis + global_orbital;
                orbitals.coefficients[offset] = std::conj(local[local_band * wavefunctions.get_nbasis() + orbital]);
            }
        }
    }
    wavefunctions.fix_k(original_k);
#ifdef __MPI
    const int count = orbitals.coefficients.size();
    Parallel_Reduce::reduce_comm_in_place(orbitals.coefficients.data(), count, MPI_SUM, layout.comm());
#endif
    std::fill_n(charge->rho[0], charge->nrxx, 0);
    if (orbitals.bands > 0) { ModuleGint::cal_gint_rho_orbitals(orbitals, charge->rho[0]); }
    double error = 0;
    if (check_density)
    {
        std::vector<double> reference(charge->nrxx, 0);
        double* pointer = reference.data();
        ModuleGint::cal_gint_rho(dmr, 1, &pointer);
        for (int i = 0; i < charge->nrxx; ++i)
        {
            error = std::max(error, std::abs(reference[i] - charge->rho[0][i]));
        }
        Parallel_Reduce::reduce_max(error);
    }
    charge->renormalize_rho(nelec, cell.omega);
    if (XC_Functional::get_ked_flag()) { dm2tau(dmr, 1, charge); }
    ModuleBase::timer::end("LCAO_domain", "orbitals2rho");
    return error;
}

void LCAO_domain::dm2rho(std::vector<hamilt::HContainer<double>*> &dmr,
    const int nspin,
    Charge* chr,
    const double nelec,
    const double omega,
    const bool skip_normalize)
{
    ModuleBase::TITLE("LCAO_domain", "dm2rho");
    ModuleBase::timer::start("LCAO_domain", "dm2rho");

    for (int is = 0; is < nspin; is++)
    {
        ModuleBase::GlobalFunc::ZEROS(chr->rho[is], chr->nrxx);
    }

    ModuleGint::cal_gint_rho(dmr, nspin, chr->rho);

    // omega must be ucell.omega (current cell volume), NOT rhopw->omega which
    // is stale in variable-cell calculations (pw_rho/pw_rhod are not rebuilt
    // on cell change). See Charge::renormalize_rho for details.
    if(!skip_normalize)chr->renormalize_rho(nelec, omega);

    // should be moved somewhere else, mohan 20251024
    if (XC_Functional::get_ked_flag())
    {
        dm2tau(dmr, nspin, chr);
    }

    // symmetrize of charge density should be here, mohan 20251023

    ModuleBase::timer::end("LCAO_domain", "dm2rho");
    return;
}


void LCAO_domain::dm2tau(std::vector<hamilt::HContainer<double>*> &dmr,
    const int nspin,
    Charge* chr)
{
    ModuleBase::TITLE("LCAO_domain", "dm2tau");
    ModuleBase::timer::start("LCAO_domain", "dm2tau");

    for (int is = 0; is < nspin; is++)
    {
        ModuleBase::GlobalFunc::ZEROS(chr->kin_r[is], chr->nrxx);
    }
    ModuleGint::cal_gint_tau(dmr, nspin, chr->kin_r);

    ModuleBase::timer::end("LCAO_domain", "dm2tau");
}
