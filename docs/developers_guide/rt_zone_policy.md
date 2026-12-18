# Collective choice of k-point propagation

Set `ABACUS_RT_ZONE=auto` consistently on all ranks to opt in. An unset
option keeps the existing host default. Manual `off`, `check` and `feedback`
remain available. Automatic selection leaves the physical inputs, initial
state, output cadence and motion settings unchanged. Consistent explicit
settings take priority over the automatic defaults.

Ordinary k owners request plane and series reuse when the interval option
is absent. Moving spinor calculations from compatible imaginary-time seeds
can also prepare paired grids and hand accepted columns to current, density
and force consumers. A local capability check runs before the collective
choice to release the host matrices. Every moved geometry gets a fresh
anchor. The sampled trial requires the supported mesh and occupations.
Use `ABACUS_RT_PREDICT=off` with `auto` to retain the exact handoff without
sampled updates. `TD_HANDOFF=off` disables the handoff independently.
Inspect `TD_PROBE`, `RT_ACCEPT` and `RT_ACCEPT_DMK` for actual use.

Each rank examines the current layout before a trial is started. The
existing eligibility checks cover the solver, spin representation, k-point
coverage and field clock. The automatic path also checks occupied
prefixes, wave redistribution descriptors and integer range. One collective
combines the requests and constraints. The decision is identical on every
rank even if only one cannot redistribute its columns.

Ordinary compatible calculations use feedback. Trial density matrix
consumers, fixed frames and conflicting explicit controls keep the host
path. The first step logs `RT_ZONE_AUTO`. The detailed `RT_ZONE` records
show actual k-point owner work. Conflicting rank requests, corrupt state
and failures after a trial has started remain errors.

This policy checks capability. It does not estimate whether a specific
rank count or k mesh will be faster. Use a same-state measurement when
choosing layouts.
