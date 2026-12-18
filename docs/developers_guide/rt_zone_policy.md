# Collective choice of k-point propagation

Set `ABACUS_RT_ZONE=auto` consistently on all ranks to opt in. An unset
option keeps the existing host default. Manual `off`, `check` and `feedback`
remain available. This choice concerns the propagation owner only. It does
not change the physical inputs, initial state, output or motion settings.
It leaves prediction, interval reuse and accelerated observables under
their existing explicit controls.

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
