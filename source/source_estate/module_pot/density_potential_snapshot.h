#ifndef DENSITY_POTENTIAL_SNAPSHOT_H
#define DENSITY_POTENTIAL_SNAPSHOT_H

#include "source_base/matrix.h"
#include <memory>
#include <string>
#include <vector>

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

// Caller labels only: neither a stamp nor a low reconstruction residual
// authenticates a runtime Potential/HR owner or a capture time by itself.
struct InputPotentialStamp
{
    int electronic_step = 0;
    int scf_iteration = 1;
    double time_au = 0.0;
    std::string frame;
    std::string source_version;
};

// Move-only frozen real input values with a separately checked Hxc(rho_in).
// Only rho/core are copied into a new allocated Charge; no arbitrary Charge
// pointer/cache copying occurs. PW/pgrid are BORROWED, initialized owners and
// must outlive this snapshot. Their geometry/layout and XC configuration must
// stay stable. Public Charge pointer members are only shallow const: callers
// must not write through any Charge/matrix observer or use the same PW FFT
// concurrently.
class InputDensityPotentialSnapshot
{
  public:
    InputDensityPotentialSnapshot();
    ~InputDensityPotentialSnapshot();
    InputDensityPotentialSnapshot(InputDensityPotentialSnapshot&& other) noexcept;
    InputDensityPotentialSnapshot& operator=(InputDensityPotentialSnapshot&& other) noexcept;
    InputDensityPotentialSnapshot(const InputDensityPotentialSnapshot&) = delete;
    InputDensityPotentialSnapshot& operator=(const InputDensityPotentialSnapshot&) = delete;

    bool has_value() const;
    const Charge& reference_charge() const;
    const ModuleBase::matrix& effective_potential_ry() const;
    const ModuleBase::matrix& fixed_potential_ry() const;
    const DensityPotentialSnapshot& rebuilt_hxc() const;
    const InputPotentialStamp& stamp() const;
    double normalized_hxc_residual() const;

    // Explicit pool collective, never hidden in a getter. Rejects changed
    // visible borrowed grid/FFT/reciprocal/cell/public-XC configuration before
    // another backend call. It is not an FFT-plan generation or HR identity
    // certificate; unobservable rebuilds/concurrent mutation remain forbidden.
    void validate_context(const UnitCell& cell) const;

  private:
    void require_value() const;
    std::unique_ptr<Charge> charge_;
    ModuleBase::matrix effective_ry_;
    ModuleBase::matrix fixed_ry_;
    DensityPotentialSnapshot hxc_;
    InputPotentialStamp stamp_;
    double residual_ = 0.0;
    std::vector<int> context_integers_;
    std::vector<double> context_reals_;
    std::vector<int> context_mappings_;
    std::vector<double> context_reciprocal_;
    std::vector<const void*> context_addresses_;

    friend InputDensityPotentialSnapshot capture_pbe_input_potential_snapshot(
        const Charge&, const ModuleBase::matrix&, const std::vector<double>&,
        const UnitCell&, DensitySnapshotPseudopotential, int,
        const InputPotentialStamp&, double);
};

// Fixed-ion/cell, builtin PBE, NCPP, nspin1 source-value consistency gate.
// Caller copies fixed_ry from the SAME Potential::get_fixed_v()[0:nrxx], where
// nrxx=Potential::get_rho_basis()->nrxx=get_eff_v().nc. Never construct it by
// subtracting fresh Hxc from Veff. Caller binds all inputs at one synchronous
// entry point; this helper cannot prove the supplied fixed array's provenance.
// Copies input rho/core/Veff/Vfixed, rebuilds Hxc independently, and requires
// ||Veff-Vfixed-Hxc||_pool/max(1,||Hxc||_pool)<=relative_l2_tolerance.
// No normalize/mix/active Potential/vnew/energy/history/HR publication occurs.
// Known shape/value/scope/metadata errors reject collectively before FFT;
// general allocation/backend failure recovery is not guaranteed.
InputDensityPotentialSnapshot capture_pbe_input_potential_snapshot(
    const Charge& rho_in, const ModuleBase::matrix& effective_ry,
    const std::vector<double>& fixed_ry, const UnitCell& cell,
    DensitySnapshotPseudopotential pseudopotential, int gga_grad,
    const InputPotentialStamp& stamp, double relative_l2_tolerance);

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
