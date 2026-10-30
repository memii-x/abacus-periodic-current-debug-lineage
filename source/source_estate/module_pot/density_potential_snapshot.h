#ifndef DENSITY_POTENTIAL_SNAPSHOT_H
#define DENSITY_POTENTIAL_SNAPSHOT_H

#include "source_base/matrix.h"

class Charge;
class UnitCell;

namespace elecstate
{
enum class DensitySnapshotPseudopotential
{
    NormConserving,
    Ultrasoft,
    Paw
};

// Owned local-grid potentials and pool-reduced scalars, in the production
// Ry conventions. No Charge, Potential, grid, or solver view escapes.
struct DensityPotentialSnapshot
{
    ModuleBase::matrix hartree_ry;
    ModuleBase::matrix xc_ry;
    ModuleBase::matrix hxc_ry;
    double hartree_energy_ry = 0.0;
    double xc_energy_ry = 0.0;
    double xc_potential_integral_ry = 0.0;
    double valence_electron_count = 0.0;
};

// Fixed-cell/ion, CPU double complex-PW, nspin=1, PBE, NCPP experiment.
// Only gga_grad=0 is supported. The already configured PBE/XC backend must
// stay uniform and unchanged on all pool ranks throughout the call.
//
// candidate must own correctly sized allocated Charge buffers on a PW grid
// whose transforms and reciprocal geometry have already been initialized.
// rho and rho_core are copied unchanged into an independent vector-backed
// scratch Charge; in particular PBE's writes to rhog/rhog_core cannot reach
// candidate. No electron-count matching, clipping, mixing or normalization is
// performed, and ELF-only kin_r is neither consumed nor modified.
//
// Every pool rank must call collectively. Shape/value/scope failures are
// agreed before any backend FFT; this is not recovery from allocation/backend
// failure. The borrowed PW object must outlive the call and its mutable FFT
// scratch must not be used concurrently. This is not a deep-const/thread-safe
// evaluator. It does not publish hartree_energy or touch an active Potential,
// vnew, ionic/nonlocal H, Gint, HR, or propagation history.
DensityPotentialSnapshot evaluate_pbe_hxc_snapshot(
    const Charge& candidate,
    const UnitCell& cell,
    DensitySnapshotPseudopotential pseudopotential,
    int gga_grad);
}

#endif
