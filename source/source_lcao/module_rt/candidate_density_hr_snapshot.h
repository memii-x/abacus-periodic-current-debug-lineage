#ifndef MODULE_RT_CANDIDATE_DENSITY_HR_SNAPSHOT_H
#define MODULE_RT_CANDIDATE_DENSITY_HR_SNAPSHOT_H

#include "output_density_h_probe.h"
#include "source_estate/module_pot/density_potential_snapshot.h"

class Charge;

namespace module_rt
{
// Independent Hxc snapshots and their local-potential contribution DeltaHR.
// This is NOT a complete candidate Hamiltonian or a physical acceptance gate.
// All values own storage, except DeltaHR's borrowed Parallel_Orbitals layout,
// which must outlive this result. No density normalization is performed.
struct CandidateDensityDeltaHrSnapshot
{
    elecstate::DensityPotentialSnapshot reference_hxc;
    elecstate::DensityPotentialSnapshot candidate_hxc;
    OutputDensityHResidual delta_hxc_hr;
};

// Reuse the bridge's WORLD support/grid/layout/IJR preflight without any
// density-to-potential FFT or integration. This validates a finite reference
// context, not the physical identity of Href or future candidate values.
template <typename T>
void validate_candidate_pbe_delta_hr_reference(
    const Input_para& input, const UnitCell& cell, bool has_exx,
    const Charge& reference_density, const hamilt::HContainer<T>& full_reference_hr,
    const ModuleGint::GintInfo* grid);

// Exploratory CPU fp64, fixed-ion/cell, nspin=1, NCPP/PBE/gga_grad=0 bridge.
// Both the Gint and reference HR must retain non-gamma (unmerged R) storage.
// All WORLD ranks participate, in the same order, with kpar=bndpar=1 and a
// congruent, rank-ordered PW pool and orbital communicator. Only identical,
// nonempty PW/Gint grid slabs are supported; no grid transfer is inferred.
// The owning solver must already have installed the sole active GintInfo;
// neither its pointer nor BigGrid's shared geometry is changed by this call.
//
// reference/candidate Charge share the same PW owner and unchanged core.
// XC configuration and borrowed FFT/Gint/layout objects must remain stable;
// calls on the same mutable FFT scratch must be sequential. Known invalid
// inputs are rejected WORLD-collectively before FFTs. This is not recovery
// from arbitrary allocation/backend failure or concurrent global reconfiguration.
//
// full_reference_hr supplies topology and the diagnostic norm only. The caller
// supplies an established, valid Parallel_Orbitals owner for this cell; required
// allocated local blocks covering the complete WORLD Gint IJR union are checked.
// The caller must establish that its Hxc came from reference_density in the same
// native, unshifted, unfolded NAO/R frame as Gint. The candidate full H would be the
// EXPLICIT value sum Href + DeltaHR; all common kinetic, ionic, nonlocal and
// field/connection terms are held fixed, not recomputed or compared with Hxc.
// Complex reference storage is allowed in this same frame; this does not enable
// SOC, HSE, or addition to an already phase-folded/centered Hamiltonian.
// Candidates need not be accepted: no solver state, Potential/vnew, active HR,
// Charge caches, or accepted history is published, and no output file is opened.
template <typename T>
CandidateDensityDeltaHrSnapshot evaluate_candidate_pbe_delta_hr(
    const Input_para& input, const UnitCell& cell, bool has_exx,
    const Charge& reference_density, const Charge& candidate_density,
    const hamilt::HContainer<T>& full_reference_hr, const ModuleGint::GintInfo* grid,
    elecstate::DensitySnapshotPseudopotential pseudopotential, int gga_grad,
    int electronic_step, int iteration);
}
#endif
