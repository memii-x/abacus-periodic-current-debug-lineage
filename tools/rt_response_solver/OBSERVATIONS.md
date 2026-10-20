# Native observations and external response estimation

This package analyzes observations; these functions do not launch SCF or RT.
Synthetic and historical bundles remain visibly distinct from backend output.
Every result retains `scientific_acceptance: unassessed`: a high field-shape
R² is not a linearity, static-response, convergence or same-theory FD test.

## JSON/NPZ interchange

`observations.ObservationBundle(metadata, arrays)` copies the supplied metadata
and numeric arrays. Its arrays are read-only. `validate_bundle`,
`save_bundle(bundle, json_path)` and `load_bundle(json_path)` use schema
`abacus.rt-response.observations.v1`. A new JSON artifact references a sibling
NPZ by SHA-256 and inventories each member's shape, dtype and unit. No pickles
or implicit ABACUS file conversions are used. Existing artifacts are not
overwritten. Additional JSON metadata is preserved.

Required metadata:

```json
{
  "schema": "abacus.rt-response.observations.v1",
  "timestep_fs": 0.05,
  "identity": {
    "source": {"commit": "full-source-commit"},
    "backend": {"name": "backend-name", "api_version": "version"},
    "binary": {"sha256": "binary-sha256"},
    "material": {"fingerprint": "material-fingerprint", "atom_labels": ["X1"]},
    "snapshot": {"id": "mother-snapshot-id"},
    "branch": {"id": "branch-id", "family_id": "same-direction-h-pair", "parent_snapshot_id": "mother-snapshot-id"},
    "field_profile": {
      "id": "same-continuous-profile-id", "kind": "normalized_shifted_erf",
      "rate_fs_inv": 1.2, "t0_fs": 1.8, "amplitude_V_A": [0, 0.00001, 0]
    },
    "layout": {"id": "same-k-AO-layout-for-this-pair"},
    "physics": {"id": "all-matching-physical-settings-and-input-hashes"}
  },
  "conventions": {
    "fixed_ions": true,
    "force": "total_including_ionic_field",
    "polarization": "cartesian_continuous_C_m2"
  },
  "acceptance": {"evidence_kind": "backend_observed", "scientific_acceptance": "unassessed"}
}
```

The identity object must have every listed key. `source`, `backend`, `binary`,
`snapshot`, `layout` and `physics` may alternatively be explicit nonempty
identity strings. Metadata declarations are not independently authenticated by
this format. Producers must record the actual source, binary, same converged
mother, physical settings and layout; the estimator refuses mismatches. Physics
identity must include spatial/solver/force semantics and settings, not merely
repeat the source commit. Distinct timestep branches have distinct branch IDs
and otherwise identical branch metadata. Direction-dependent layouts may differ
between pairs, never silently inside an extrapolation pair.

`evidence_kind` is one of `synthetic`, `historical_offline`, `backend_observed`.
Different kinds cannot be mixed. Backend observations alone do not establish
successful in-memory ground-state reuse; that requires its own backend evidence.

| Array | Shape | Unit and meaning |
| --- | --- | --- |
| `field_time_fs` | N | Native physical field time, fs |
| `field_V_A` | N × 3 | All Cartesian field components, V/Å |
| `force_time_fs` | M | Native physical force time, fs |
| `force_eV_A` | M × atoms × 3 | Total force including ionic field contribution, eV/Å |
| `polarization_time_fs` | K | Native physical polarization time, fs |
| `polarization_C_m2` | K × 3 | Cartesian, continuous polarization branch, C/m² |
| `initial_force_eV_A` | atoms × 3 | Optional explicit accepted initial force |
| `initial_polarization_C_m2` | 3 | Optional explicit accepted initial polarization |
| `polarization_native_C_m2` | K × 3 | Optional native branch-dependent Cartesian P, C/m² |
| `polarization_branch_shift` | K × 3 | Optional integer shifts in native lattice quantum coordinates |
| `polarization_quantum_C_m2` | 3 × 3 | Optional native quantum Cartesian vectors as rows, C/m² |

Field arrays and at least one force/polarization pair are required. Clocks are
separate, finite, strictly increasing and nonnegative. Restarts, duplicate times,
missing axes, lattice-projected polarization and electronic-only forces are not
silently repaired. Only conventions for present observables are required.

The first implementation fixes the continuous ABACUS normalized shifted-erf:

$$c=\tfrac12\operatorname{erfc}(rt_0),\qquad
f(t)=\frac{\tfrac12\operatorname{erfc}[r(t_0-t)]-c}{1-c},\qquad
\mathbf E(t)=\mathbf E_0 f(t).$$

Rate and center are physical fs parameters, independent of timestep. Every raw
field sample is checked against this profile; it is subsequently evaluated on
each observable's own clock only inside the measured field coverage. The fit
does not refit the field width/center to absorb dynamic response.

## Explicit native output adapter

`bundle_from_native(tsv_path, metadata, berry_path=None, output_path=None,
max_polarization_fractional_step=0.25)` accepts only the new response worker's
`abacus.rt-response.endpoints.v1` TSV and the inspected native Berry format.
It returns an `ObservationBundle` and also saves it when `output_path` is given.
The caller supplies all accepted identities and conventions; the parser does
not invent source, binary, snapshot or physics identities.

The exact TSV header is
`electronic_step,time_fs,Ex_V_A,Ey_V_A,Ez_V_A,Ax_ha,Ay_ha,Az_ha,energy_Ry,accepted_source_version`
(tab-separated), followed by `Fx_0_eV_A,Fy_0_eV_A,Fz_0_eV_A,...` in accepted
0-based atom order. There are no preceding comments. Steps must start at zero
and be contiguous; actual times must equal step × propagation timestep.
Accepted source counters must be positive and increase but are not assumed to equal step+1.
Native fields, force values, clocks, initial force, source counters, vector
potential and energy are retained along with the TSV path and SHA-256. This
adapter does not guess the units of historical MD_dump or other log files.

With `berry_path=None`, force-only output is accepted and no dielectric response
is fabricated. An explicit Berry path must contain the actual native
`RT_BERRY_SAMPLE electronic_step=... time_fs=... gdir=0 link_order=...` blocks,
one full `P_xyz = ... C/m^2` per block, and native C/m² `(mod ...)` magnitudes for
R1, R2 and R3. Their clock must be an accepted endpoint subset including t=0.
This is based on `source/source_esolver/esolver_ks_lcao_tddft.cpp` and
`source/source_io/module_unk/berryphase.cpp`, not legacy filename assumptions.

The caller must additionally provide `identity.material.lattice_A`. Each native
modulus magnitude is oriented along the corresponding original lattice vector;
the resulting three Cartesian quantum vectors form the branch basis. Each
branch is separately unwrapped by nearest integer quantum changes, anchored to
its own initial raw P. Raw Cartesian P, quanta, integer shifts and the resulting
continuous P are separate arrays, with the native Berry path/hash and explicit
continuity assumption recorded. Closure `P_continuous=P_native+shift@quanta` is
checked. The source's native C/m² conversion is preserved as written.

This unwrap assumes a true physical increment below half a quantum between
samples. A default guard rejects residual increments at or above 0.25 quantum
and observed jumps above one quantum; it cannot prove that sampling resolves
all physical evolution. Missing/zero-byte logs, gdir≠0, missing XYZ/moduli,
duplicate samples, unsupported clocks, changing quantum or unresolved jumps
fail explicitly. Another run's polarization or cached log is never substituted.

## Extrapolation and optional controls

`estimator.estimate_pair(fine, coarse, baseline='initial', zero_fine=None,
zero_coarse=None, window_fs=None)` returns JSON-compatible numerical evidence.
The default .05/.10 fs pair is supported, as are other sufficiently separated
positive step pairs using their actual squared-step weights. Higher-order and
timestep-independent errors are not certified away by two points.

Each observable uses the intersection of real native timestamps, with a recorded
small matching tolerance. No index join, interpolation or extrapolation in time
is performed. Noncoincident native data remains in the source bundles; retained
and dropped counts and actual fit windows are reported independently for F/P.

The baseline is an explicit choice:

- `initial`: subtract each branch's accepted initial constant, provided explicitly
  or observed at native t=0. Missing initial values are errors.
- `raw`: subtract nothing and retain absolute observables.
- `matched_zero`: subtract explicit same-physical-setting, same-layout,
  same-timestep zero controls on their actual common timestamps. They are optional.

For corrected observations, at every shared physical time:

$$q_0=\frac{h_c^2q_f-h_f^2q_c}{h_c^2-h_f^2},\qquad
c=\frac{q_c-q_f}{h_c^2-h_f^2}.$$

Native raw values, both baselines, corrected curves, unconstrained extrapolated
curves and the finite-h error coefficient are retained separately. No crystal
symmetry is applied to finite-h error. The extrapolated curve is fit to an
intercept plus the continuous scalar field along its declared Cartesian unit
direction. Predictions, residuals, per-component RMS/max, R² and window are
returned. Time-correlated residuals are not turned into independent-sample error
bars or claimed scientific precision.

The force slope in `(eV/Å)/(V/Å)` gives $Z^*\mathbf n$ directly in units of $e$,
with force index first. Polarization slope is divided by $10^{10}\epsilon_0$
to give dimensionless $\chi\mathbf n$. A fixed CODATA 2018 value
$\epsilon_0=8.8541878128\times10^{-12}$ F/m is recorded in each estimate.

## Static tensor reconstruction

`recover_tensors(pair_estimates, orbits, dielectric_basis, targets=None)` directly consumes
`symmetry.tensor_orbits` and `symmetry.invariant_basis`. It requires enough rank
for every requested static basis block. Atom maps rotate equivalent tensors;
same species alone is not an equivalence relation. BEC tensors are not forced
symmetric. No charge-neutrality/acoustic sum rule is imposed.

The raw directional responses and fit curves remain available. Three independent
directions provide an unconstrained full tensor and a separately reconstructed
static-symmetry tensor, correction norm and directional residual. With fewer
directions, the unconstrained full tensor is unavailable; its minimum-norm
measured-subspace object is separately labeled, while full tensor recovery uses
the explicit static-symmetry basis. Do not treat that minimum-norm object as a
unique tensor. Dielectric output is clamped-ion electronic $\epsilon^\infty=I+\chi$.

Optional `targets=['bec']`, `['epsilon']` or `['bec','epsilon']` limits tensor
recovery to requested quantities. Extra force/polarization observations remain
in the pair estimates and are not discarded. An epsilon-only plan therefore
does not trigger an unrequested BEC rank gate; a BEC-only plan does not require
an extra dielectric basis. A missing requested observable is an explicit error.
Omitting targets retains the compatibility default of all observed quantities.

## CLI analysis manifest

`analyze_manifest(path)` is the offline CLI entry point. Paths are relative to
the manifest directory. An example for directional responses is:

```json
{
  "schema": "abacus.rt-response.analysis.v1",
  "targets": ["bec", "epsilon"],
  "baseline": "initial",
  "pairs": [{"fine": "fine.json", "coarse": "coarse.json"}]
}
```

Optional per-pair `zero_fine`/`zero_coarse` select the matched controls only when
`baseline` is `matched_zero`; optional `window_fs` sets a shared physical window.
For tensor reconstruction add
`"geometry": {"material_path": "STRU", "tolerance_A": 0.000001}`. The explicit
geometry's fingerprint and atom order must equal accepted observation identities.
Without it, the report contains directional estimates, not fabricated missing
tensor columns. Historical LiNbO3 observations must be labeled historical; they
cannot be mixed with new-backend branches to form an extrapolation pair.
