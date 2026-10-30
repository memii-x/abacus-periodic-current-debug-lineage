#ifndef DENSITY_POTENTIAL_RESPONSE_H
#define DENSITY_POTENTIAL_RESPONSE_H

#include "density_potential_snapshot.h"
#include <vector>

namespace elecstate
{
// Owned directional potentials, in Ry, not an energy or an active Potential.
struct DensityPotentialResponse
{
    ModuleBase::matrix hartree_ry;
    ModuleBase::matrix xc_ry;
    ModuleBase::matrix hxc_ry;
    double direction_electrons = 0.0;
    double finite_difference_epsilon = 0.0;
};

struct DensityPotentialSecondResponse
{
    DensityPotentialResponse first;
    DensityPotentialResponse second;
};

// rho(s)=rho0+s*rho1+s*s*rho2/2, where s is one common real parameter.
// Returns actual first/second derivatives; second=DV[rho2]+D2V[rho1,rho1].
// No factorial is stored, no core derivative or fs conversion is inferred.
// V0 is deliberately omitted: the caller reuses the independent primal
// snapshot. Scope, pool/non-reentrancy, signed-charge and cutoff contracts
// are the same as evaluate_pbe_hxc_response. No Hessian tensor is formed.
DensityPotentialSecondResponse evaluate_pbe_hxc_second_response(
    const Charge& base,
    const std::vector<double>& rho1,
    const std::vector<double>& rho2,
    const UnitCell& cell,
    DensitySnapshotPseudopotential pseudopotential,
    int gga_grad);

// Analytic directional derivative of the same builtin PBE potential graph.
// Scope/ownership/collective conditions are the same as the FD oracle below.
// This uses first-order dual local potentials and the production FFT gradient/
// divergence; it does not call Libxc fxc or evaluate perturbed potentials.
// Exact cutoff-boundary points are rejected collectively. The result's
// finite_difference_epsilon is zero; finite directions are never normalized.
DensityPotentialResponse evaluate_pbe_hxc_response(
    const Charge& base,
    const std::vector<double>& delta_rho,
    const UnitCell& cell,
    DensitySnapshotPseudopotential pseudopotential,
    int gga_grad);

// Development oracle/fallback only: same-builtin-PBE central difference of
// evaluate_pbe_hxc_snapshot. Fixed cell/ions, NCPP, CPU double complex-PW,
// nspin=1 and gga_grad=0 only. All pool ranks call collectively; the configured
// backend and epsilon must be uniform. delta_rho is signed, can have nonzero
// integral, and is never normalized or clipped. rho_core stays FIXED.
// Inputs and active energy/XC state are not published or modified. The borrowed
// PW FFT scratch makes this collective operation non-reentrant/thread-unsafe.
DensityPotentialResponse evaluate_pbe_hxc_response_fd(
    const Charge& base,
    const std::vector<double>& delta_rho,
    const UnitCell& cell,
    DensitySnapshotPseudopotential pseudopotential,
    int gga_grad,
    double epsilon);
}

#endif
