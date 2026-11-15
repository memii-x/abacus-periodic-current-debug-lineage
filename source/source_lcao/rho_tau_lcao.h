#ifndef RHO_TAU_LCAO_H
#define RHO_TAU_LCAO_H

#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_estate/module_charge/charge.h"
#include "source_psi/psi.h"

class UnitCell;
class Parallel_Orbitals;

// generate charge density from different basis or methods
namespace LCAO_domain
{
    double orbitals2rho(const Parallel_Orbitals& layout,
                       psi::Psi<std::complex<double>>& wavefunctions,
                       const ModuleBase::matrix& weights,
                       const std::vector<ModuleBase::Vector3<double>>& kpoints,
                       const UnitCell& cell,
                       const ModuleBase::Vector3<double>& field_phase,
                       std::vector<hamilt::HContainer<double>*>& dmr,
                       Charge* charge, double nelec, bool check_density);
    void dm2rho(std::vector<hamilt::HContainer<double>*> &dmr,
            const int nspin,
            Charge* chr,
            const double nelec,
            const double omega,
            const bool skip_normalize);

    void dm2tau(std::vector<hamilt::HContainer<double>*> &dmr,
            const int nspin,
            Charge* chr);
}

#endif
