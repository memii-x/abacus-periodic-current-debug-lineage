# Si fixed-frame force-component audit (engineering)

Source commit: `f2c956ca7f36808bc9077d408283ebfeff4fc2ef`  
Binary: `/tmp/full-field-subgroup-cmake-20261008/abacus_basic_para`  
Binary SHA-256: `18a3c3cbcfe8d096d82a78336337b8387e9b59bd85d59da4412ea7cc90988308`

The same 2-MPI Si 2x2x2 fixed-frame controls were run locally with `test_force=1`.
The reduced run reports a nonzero overlap-force contribution at the first accepted
endpoint (approximately `+5.66e-5 eV/Ang` on each atom in z), while the full-BZ
control reports zero overlap force at the displayed precision. The reduced local
Pulay term is approximately `+1.4e-5/+1.5e-5 eV/Ang` and the local-potential
term approximately `-1.58e-5` per atom; these are not the dominant discrepancy.

The true-zero-field controls (`td_vext=0`, one step) still give reduced net drift
`1.1088873759e-4 eV/Ang` versus full `3.8221462409e-8 eV/Ang`, so the issue is
not finite-A alone. Both controls exit 0 under 2 MPI ranks. This is diagnostic
evidence only: no force formula or default path was changed.

Evidence hashes:

- reduced component log: `856A63032F7A9C6E612C2D54C1269640CCCB48F9B668F81D6C84F8BB09ABC7FB`
- full component log: `93F0A82742C4E7122AD87D522A37AA4AF05800A8A9ABA26D4E8B9E684EF51ACF`
- true-zero reduced INPUT: `FD46DFD4463576F66533B6166C897BC158A2F4AD4B8B553B7B2E84EE16A49D51`
- true-zero full INPUT: `A1913B88731138A2597CA06615C6C38D4FC7D4B6AD9BFBF86695F89F4EB65F2D`

Next gate: compare the restored full-order DMK against a direct full-BZ DMK in the
overlap-force contraction, then decide whether the mismatch is a restoration
covariance issue or an initial reduced SCF/density path issue.

## Follow-up diagnostic

An uncommitted, temporary branch-only comparison routed fixed-frame force through
the existing ordinary EDM overlap contraction and skipped `cal_foverlap_rt`.
The true-zero 2-MPI reduced drift changed from `1.1089e-4` to `2.2858e-6 eV/Ang`,
while the full control stayed `3.8222e-8 eV/Ang`. The temporary source change was
fully reverted and the production binary was rebuilt; no default behavior changed.

The restored-DMK dump also shows that reduced and direct-full DMK blocks differ by
roughly `5e-6` in representative off-diagonal entries even after tightening the
SCF threshold to `1e-10`; this explains why a force contraction can amplify a small
DMK mismatch, but does not by itself prove the restoration formula is wrong.
The remaining investigation must compare the restored DMK and direct full DMK at
matched k-star members and inspect the finite-A overlap-force covariance term.

## WFC-to-DMK closure check

At the actual `cal_force` entry, a temporary `ABACUS_RT_DMK_RECHECK` path rebuilt
the full DMK from the restored full WFC and the restored full weights. Both the
reduced and full 2-MPI true-zero controls returned
`max_abs(restored_dmk - dm_from_psi(restored_wfc)) = 2.8e-17` (reference max about
`8.56e-2`). The diagnostic was removed immediately afterward and the source tree
is clean. Thus the WFC/DMK restoration and weight mapping are closed at runtime;
the remaining full/reduced force difference is a trajectory/consumer covariance
issue, not an internal WFC-to-DMK reconstruction defect.

## Fixed-BZ density-trajectory alignment

The fixed full-BZ reference previously still applied legacy `symmetrize_rho`
because `td_kpoint_symmetry=0`, while the reduced path used explicit restored
density and skipped that branch. Commit `e00b84daa` gates legacy symmetrization
off whenever `td_fixed_sewing_frame=1`, so both fixed-frame paths use the same
post-hsolver restored-density semantics. The initial `before_scf` preparation
still differs: fixed-full calls the base entry with `&ucell.symm`, whereas reduced
passes `nullptr`. This difference was verified on 2026-10-10; the earlier statement
does not establish equality of the complete initialization path.
In the true-zero 2-MPI control the full reference
drift changed from `3.82e-8` to `5.4e-12 eV/Ang`; reduced remained
`1.1089e-4 eV/Ang`. The change is semantically required but does not close the
reduced force mismatch. The focused 8/8 regression passes after the change.

## Little-group diagnostic (zero-field initial-SCF snapshot check)

The first measurement used static `Ms_` matrices and was therefore not a
general finite-`A` covariance test. It was repeated through the actual
snapshot restore path on the true-zero control (`td_vext=0`, hence `A=0`). In
that case the snapshot is exactly the static sewing frame, and the reduced
representative residual still grows from zero to `5.7446e-5`, while the fixed
full-BZ control remains at machine precision. The largest entries are the
little-group operations `27, 33, 38, 43` at representative points `ik=0,2,3`.
These samples are from the initial SCF of the one-stage control, not a proven
RT propagation interval. They establish a reduced initial-state/SCF covariance
defect, not its cause and not a propagation defect. Moreover the full-BZ
reference uses an identity-only subgroup, so its machine-precision residual is
trivial and is not an independent full-crystal covariance check. A nonzero-`A`
snapshot run and separate initial-accepted/first-propagated endpoint checks
remain open gates.

A temporary environment-gated projection of each representative DMK onto its
little group was tested. It left the force drift at `1.11203e-4 eV/Ang` and
was fully reverted; the projection is not a coupled WFC/DMK solution and must
not be enabled. The next diagnostic target is representative initial-SCF
H/S and occupied-density covariance, separately from the first actual
propagation endpoint; a coupled occupied-subspace constraint is only a
candidate until the source of that defect is established.

## Initial representative H/S covariance

An environment-gated serial diagnostic was run on the same one-step true-zero
Si control. At the first post-hsolver matrix stage, `S` is covariant under the
little-group operations to `~1e-14`, whereas `H` has residuals
`3.59e-5--4.82e-5` for the same operations (`27,33,38,43`). The values track
the DMK residual. This establishes an initial H/Q covariance defect, but does
not uniquely localize its cause. S covariance alone does not certify the actual
AO sewing, inverse routing or wrapping phases. The discrete full Hamiltonian,
potential/grid integrals and the removed diagnostic's time-layer sampling still
need independent checks under the same nontrivial operations.

A temporary k-space H average was also tested, but it only modified the local
k-space view after the SCF solve and did not change the force drift. It was
reverted. SCF density/H(R) source and coupled occupied-subspace consistency are
candidate investigation points, not proven root causes. The diagnostic source
was rebuilt clean afterward (binary SHA-256
`1224c9967810974139da725fef44824e1f1c16b9376c548c9ab26bc59af3ebec`).

## Log units and stationarity gate (2026-10-10)

The component values above are from the standard `#OVERLAP FORCE#` and local
force tables, not a raw Ry/Bohr array. `print_force_parts` calls
`ModuleIO::print_force(..., false)`, which multiplies by `Ry_to_eV/BOHR_TO_A`.
The recorded reduced zero-field component log has z values `0.0000565886` and
`0.0000565859`; their unit is eV/Ang. Earlier Ry/Bohr labels were incorrect.
Displayed zero is also subject to an internal `1e-8 Ry/Bohr` formatting cutoff.
The reported net drift is evaluated before uniform-force removal, whereas
`TOTAL-FORCE` is normally printed afterward. Do not interchange these outputs.

For weighted physical density D=Q^T, Hermitian zero-field H and overlap S, define

$$X=DHS^{-1},\qquad X-X^\dagger=DHS^{-1}-S^{-1}HD.$$

If the production folded single-sided derivative B is anti-Hermitian, the native
kernel's raw net overlap contraction obeys

$$F_{\mathrm{net}}^{\mathrm{overlap}}
=2\operatorname{Re}\operatorname{Tr}(XB)
=\operatorname{Re}\operatorname{Tr}[(X-X^\dagger)B].$$

New native-kernel regressions independently test a rank-one S-normalized stationary
state, a Hermitian-H perturbation that makes the same density nonstationary, and
a derivative with a Hermitian defect. They use complex nonorthogonal S, explicit
weighted Q, zero A/E, reversed BLACS rank ordering and empty columns under MPI4.
These are synthetic engineering checks, not a new Si run or proof of its cause.
The derivative counterexample specifically prevents treating X-X^dagger alone
as sufficient for a physical-gradient/force pass.

## Initial density preparation alignment (2026-10-10)

Local call-site review confirms another fixed-full/reduced difference: `runner`
formerly bypassed full-crystal density averaging only for `td_kpoint_symmetry`,
whereas the post-hsolver site already bypassed it for either that flag or
`td_fixed_sewing_frame`. Both sites now use `uses_restored_rt_density` with the
same four-case policy. Legacy `(false,false)` retains crystal averaging;
conservative reduced `(true,false)` is unchanged. Fixed-full `(false,true)` now
uses the same initial density preparation as reduced. No default or new INPUT
parameter was introduced, and no H/DMK projection was enabled.

The policy regression passes at 1/2/4 MPI. The esolver/tddft targets compile,
and the focused symmetry/DMR/propagation/current/Berry/INPUT CTest suite passes
8/8 (2.69 s). These checks establish source-policy consistency, not material
trajectory equivalence. The older Si force values above have not been rerun
with this change and must not be attributed to the updated source.

Next gate: use a common frozen density/potential and nontrivial full-BZ
operations to compare H/S covariance, occupied-state stationarity and folded
overlap-gradient antisymmetry, then compare the first actual propagation
endpoint. A further scientific/material run requires separate authorization.
