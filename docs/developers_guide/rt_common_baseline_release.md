# Common RT engineering baseline (2026-10-06)

This common baseline follows the fixed official revision documented in
`rt_private_baseline.md`, rather than merging all private development code.
See that document and `rt_berry_migration.md` for algorithms, local evidence and
unverified boundaries. "Baseline complete" means source integration and the
specified local engineering gates, not material precision or universal support.

## Included

- Official HR/Hk architecture and EXX-in-HR, plus explicit sHG common-phase
  midpoint/history and HSE density/phase repairs.
- Arriving endpoint A, separate endpoint H/S, endpoint metric and density-frame
  contracts; coupled periodic image metadata/history/coefficient transport.
- Opt-in occupied orthonormalization with frozen strictly positive occupation
  weights and selected-only propagation, distributed weighted polar/Lowdin,
  cadence and dedicated Gram diagnostics. Zero weights are excluded; no nonzero
  frozen density contribution is left unpropagated. Tiny positive weights are
  retained, not compared to an absolute k-weight-dependent cutoff.
- Physical-time normalized erf with canonical td_erf_rate/t0/amp and legacy
  td_error_k/t0/amp aliases, rejecting mixed aliases.
- Accepted-step Berry wiring and endpoint-A link phase, high-precision output,
  stable distributed determinant phase, safe local/phase/workspace/integral
  reuse and opt-in order-2 moments with matched Fourier meshes/q contractions.

## Deliberately excluded

Exploratory compensation, symmetry acceleration, order-3/exact-link research,
projection/restart extensions and uncommitted changes in other worktrees stay
on their original branches. Berry polarization is an insulator observable, not
a certification of a fractional-occupation metallic polarization formula.
GPU, complete sHG restart and material P/J/F/time-step precision remain outside
the local acceptance evidence. No new material job is launched by publication.

## Non-destructive main adoption

The former main tip is 70f5df450f2ad2620ebc8689d22c1526264de870. Retain it at
`codex/legacy-main-before-official-20261006`. The new main merge has the verified
official-based integration as its code-tree parent and the former main as its
history parent; the merge intentionally keeps the integration tree unchanged.
This is an explicit baseline replacement, not an accidental conflict resolution
or import of every historical experimental implementation. Both histories and
scientific commits remain reachable, and main is pushed as a normal fast-forward
(never force-pushed). Existing dirty worktrees are neither checked out nor reset.

Exact published SHA, remote verification, current worktree status and post-push
binary identities are recorded in the project release report. Prior output
identities remain attached to prior source/binary versions.
