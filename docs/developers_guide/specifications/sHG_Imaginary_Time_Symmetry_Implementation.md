# Finite-field magnetic symmetry and energy-noise tail

Status: experimental implementation with bounded NaCl and Si2 engineering validation. General magnetic-material equivalence is not scientifically accepted. The user selected option B for the default Wilson-lift policy on 2026-12-10: retain automatic selection and keep branch-specific reference values. The design is [sHG_Imaginary_Time_Symmetry_Design.md](sHG_Imaginary_Time_Symmetry_Design.md). All material tests below ran on lab with 2 MPI ranks and 6 OpenMP threads, single-thread BLAS, serialized jobs.

## Magnetic representatives

With shg_imag_time, symmetry=-1 selects full-BZ optimization; symmetry=1 retains native full-grid buffers while optimizing representative points and folding material H at their representatives. The planner filters electric field, axial magnetic moments, atom/species maps, integer returns, mobility, FFT and k-grid compatibility, closed strings and subgroup closure. A zero-field SCF seed can become nonmagnetic: a grey group is admitted only after independent full-grid H/S and occupied-projector time-reversal checks, not from zero total magnetization alone.

The native AO visitor uses the inverse affine spatial operation to translate the forward planner convention to M-dagger sewing. Antiunitary maps use J M-transpose followed by source conjugation. Occupied right rotations align validated subspaces; little-group projection permits Kramers pairs. Real adjoints recover representative gradients, while residuals, slopes and BB secants use exact star multiplicities. The placeholder empty k-star table is cleared for the full static grid so onsite +U does not enter an IBZ reconstruction with zero actual points.

Every candidate operation certifies actual Hermitian source-dipole matrices, directed native AO links (reverse edges require the adjoint), and spectral derivatives. A deterministic closed subgroup is selected. Initial H/S/projector checks, accepted physical rho and all four Hubbard Pauli blocks, and a final independent full-grid material energy/residual check guard the constrained solution. Gradient covariance is checked on the Stiefel tangent, since different constraint-normal extensions can change multipliers without changing the constrained functional. These tests do not prove that a stationary magnetic state is the global minimum.

Closed strings support cyclic shifts, reversed direction, unitary and antiunitary sewing. Active-direction atomic return translations are excluded from point constraints because the current spectral functional lacks their AO connection terms. String work is reduced only if the AO map is constant along the active direction and the actual links, derivative, frozen-chart energy and gradient pass covariance. Failed strings remain explicit. Point restoration, real-adjoint pullback and string-gradient restoration use the existing MPI/OpenMP ownership callbacks; communication remains outside OpenMP kernels. Density, potential integration and final geometry derivatives retain the full grid.

The representative solver uses its required independent full-grid energy/residual evaluation as a second physical observation at an already converged accepted state. The numerical convergence thresholds are unchanged. Wall-time comparisons include this confirmation policy and zero-field SCF differences, and therefore are not isolated dense-k-kernel speedups.

## Ionic constraints and native seed IO

Raw assembled forces are checked before certified magnetic-group averaging. The ionic driver skips its additional zero-field crystal displacement projection for this functional, including simultaneous relaxation and legacy CG/BFGS/SD. That crystal projection can rotate E or mix fixed and movable atoms, even when all_mbl is true. The mobility masks remain enforced; the magnetic subgroup is reanalyzed at each geometry. BFGS2/LBFGS do not use that additional projection. Cell relaxation is outside the input contract.

Accepted occupied columns, empty-band completion, multipliers, WFC files and SHG_IMAG_SEED retain full native k order. Final STRU_RE, WFC and seed refer to the same accepted geometry. Native td_stype=2 seed loading requires symmetry=1, td_kpoint_symmetry=False and the restored full grid, with the fixed-sewing-frame IO contract and a constant field present at q=0. Static antiunitary reduction is not applied to forward RT propagation.

## Measured symmetry scope

The symmetry benchmark used a16761c328bd14c9ada810b827539f2195f3e9ed. The ionic correction and 12-target test configuration are in 698540922615e827282a996802e9c34cc533dcbb.

| Case | Certified points | Independent active strings | Actual scope |
|---|---:|---:|---|
| NaCl 5x5x5, E along z | 45/125 | 15/50 | Four operations; real finite-field reduction |
| Si2 3x3x3, PBE+SOC+U, nonzero E | 27/27 | 18/18 | Identity-only fallback |
| Si2, zero E | 14/27 | none | I and Theta certified on the real SOC+U state |
| NaCl, zero E | 10/125 | none | 96 unitary/antiunitary operations certified |

The forward, row-centered second-order AO polynomial is not generally identical to the reversed-link adjoint after changing Taylor center. Hence physical antiunitary symmetry does not guarantee symmetry of this finite-grid functional. No link averaging or modification of the full-BZ functional is used to force a reduction. CoF2 has not been tested here; the conditional I,m_z estimate for [110] is 448/768 points and 112/192 strings, not an observed speedup.

Three alternating-order NaCl negative-field default-threshold runs gave full-BZ times 60.16,60.76,58.57 s and representative times 53.95,56.79,56.50 s: median ratio 1.06478. Si2 nonzero-field timings must not be described as k-reduction acceleration because the implementation fell back. Zero-field Si2 took 7.73 versus 8.41 s in one pair: reduced points did not accelerate that small case.

At matched 1e-9 Ha thresholds, NaCl full/representative differences were at most 1.71e-13 Ha in energy, 1.91e-9 eV/Angstrom in force, and 1.76e-9 e bohr in dipole. The response differences were 2.81e-7 e in Born charge and 6.44e-7 in dielectric constant. Default 1e-7 thresholds did not meet the more stringent response-difference target; precision claims refer to the matched tight inputs.

Si2 full and corrected representative/fallback relaxation each converged in seven configurations, with the first atom fixed and movable-atom force about 5.65335e-5 eV/Angstrom. Canonical g1 and final g7 WFC projectors match exactly. The cold RT q=0 projectors match each seed exactly, density relative errors are 1.51e-12/2.94e-12, and q=0,1,2 are accepted with native exit zero. This is engineering seam validation, not static/RT finite-grid platform equivalence.

## Guarded energy-noise tail

The ordinary preconditioned BB/Armijo path is retained. For tolerances below 1e-7 Ha, a residual below 1e-7 Ha and a predicted decrease below the extensive-energy allowance enable residual-driven tail steps. The allowance is 64 times the existing 2e-15*(1+abs(E)) roundoff estimate. At production tolerance, rescue additionally requires an unresolved orbital residual, three rejected trials, no branch-domain rejection, a residual no larger than min(1e-6,10*tolerance), and small predicted and observed energy changes. This targets the separately reported CoF2 energy-noise failure without interpreting a stationary density or Hubbard matrix as orbital convergence.

Tail trials must reduce the residual, or remain below the requested threshold during physical confirmation, and cannot increase energy beyond the allowance. Frozen Wilson charts and singular-link rejection remain enforced. BB2 uses a relative positive-curvature check rather than an absolute secant floor. Failed trials backtrack; accepted states still pass density and Hubbard gates. No input threshold is loosened or extra input switch added. Output records tail iterations and evaluations. The strategy uses no DIIS history buffers.

The tight-tail implementation ef86ad888a21c7816f16a71fdebd12213d976efe reduced the matched full-BZ NaCl negative-field run from 184.25 to 63.66 s (2.89428x), 64 to 29 accepted steps, 191 to 34 material calls and 211 to 54 Gint calls. Positive field changed from 262.27 to 68.25 s (3.84278x), 69 to 32 steps, 292 to 39 material calls and 312 to 59 Gint calls. Both final residuals are below 1e-9 Ha. Full/representative response differences after the tail change remain below 1e-5.

3d06f5d30669b7bacac86ab1655f8e11018a77da restricts production rescue to an orbital residual still above tolerance; this condition does not alter the ultra-tight branch. Its 12 related CTest targets pass. Default-threshold negative-field median time was 61.22 s versus 60.16 s before, with overlapping ranges; do not claim uniform production speedup. One final positive-field zero-SCF attempt failed in ScaLAPACK before entering imaginary time, and an identical-input retry succeeded; the failed run is excluded from valid-run timing comparisons and retained as evidence. The final Si2 SOC+U full/representative single-point checks pass. CoF2's actual tail convergence remains for its owning run to verify.

## Selected initial-lift policy: option B

Same-host same-input controls isolate an earlier default change: 919097359427f7524089ac7806dfc89bf6e1700e gives NaCl epsilon=2.458337 at default tolerance, whereas automatic initial cross-gap selection in 48967b460306b8368b82d73696b7f36a5bfe4d2c gives 2.457362. Full and representative paths share this change. At finite Fourier resolution, an integer Wilson lift can change the discrete derivative through frequency aliasing; it need not add only a constant polarization quantum. Thus the claim that the current spectral-gap ratio automatically preserves the historical NaCl branch is not supported by material data.

On 2026-12-10 at 11:23 CST the user selected option B (source conversation e781403a-47b6-4d99-849f-fc672d75a0f9, message 1703). Retain the automatic initial-chart policy of 96719b78dba699126f9602d3ebbc6f7eddbef3b8 and register old-lift and automatic-lift baselines separately; do not implement a legacy-first restart policy. This closes the policy decision, not a claim of historical-branch numerical equivalence or universal scientific acceptance. The same-host default-threshold NaCl references remain epsilon=2.458337 for 919097359 and epsilon=2.457362 for automatic selection; tight-threshold and tail results retain their separately labeled references above. This closure changes documentation only and reruns no material cases. Complete identities, failure records, response tables and the decision record are in the project report analysis/rt-code-maintenance/shg-imagtime-parallel/symmetry/REPORT.md.

## Component gradient diagnostics

With shg_imag_debug enabled, the direction audit also reports separate material and field analytic/finite-difference derivatives and a repeated evaluation at identical normalized orbitals. The repeated total/material/field energy changes and residual distinguish reproducibility or cache effects from directional-gradient errors. These extra evaluations are diagnostic only; no convergence threshold or production material evaluation is changed. CoF2 residual-floor isolation is still in progress; the existence of a residual plateau alone does not prove an XC or Hubbard gradient defect.
