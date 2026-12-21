# TD10 execution decisions

The launcher only estimates CPU teams. It resolves the LCAO threshold, MD
force reset, substep defaults and Gaussian spelling without modifying INPUT.
It cannot know the frozen weights, owner slices or local grid. The runtime
checks those after setup. A supplied interval rule has one parser for both
sampling and propagation. Variable positive prefixes may use off or fold.
The other explicit interval rules still require uniform occupied columns.

## Ownership during a moving spinor step

The interval vote chooses sampled trials separately from accepted-state
handoff. A disabled current has no position or current-writer dependency.
A requested host current still requires dense operators. Check mode needs
a real current observer. Fast Pauli scattering still needs paired rows and
a prepared grid. The existing vote also makes every rank agree on whether
an observer must return the borrowed data. RT_INTERVAL_POLICY records the
request and any fallback. RT_ACCEPT records completed transfers.

The solver starts the step and Zone exports accepted columns and S. U uses
the accepted density before the solver captures H and publishes the source
version. The optional current reader borrows these banks through its last
snapshot. Only the endpoint owner commits the next left side. It checks
completion collectively and moves storage on an unchanged geometry. A
geometry change discards the generation, preserving only write-only scratch.
The solver owns the accepted buffers. Zone receives a reference, and the
optional current reader receives a synchronous borrow through its probe.
The force reader supplies no borrow. U and grid callbacks use a scoped,
non-owning thread-local binding. Bind before entering parallel work and pass
the resolved data to worker threads. Other TD globals still preclude a
general concurrent-solver guarantee.

## Scalar operators

The wave writer reads coefficients. It cannot by itself require a dense
H(k), S(k) history. The scalar history policy retains the response, replay,
matrix observer and exchange exclusions, plus the generation, layout and
spin checks. Fixed-frame deferral remains limited to interior steps with
summed current mode 1. A force boundary still materializes the endpoint.

An interval with uniform active columns can reuse 2 S_mid C_left. The direct
scalar automatic path keeps the existing large-graph crossover. The H
exchange strategy and its optional allocation can fall back independently.
An explicit planes_series request in auto mode resolves to the same work
as the implicit one. An empty k slice cannot veto a local CN right side.
RT_ZONE records fixed_rhs separately from scalar_interval (tracking enabled)
and changed_h (actual incremental exchange). No accepted physical matrix
is replaced by its factorization.

## SCF plans and trial lifetime

At solver initialization TrialOptions snapshots the SCF environment and
static INPUT capabilities. Keep launch options unchanged during a run.
At the start of each electronic step prepare_trial_input advances the
clock once. configure_trials checks the current motion, frozen occupations,
history and local grid before the usual collective vote. TrialPlan resolves
the mixer and interior budget. TrialSchedule controls only the next map.
An unavailable slab can veto an interior map while preserving the time seed.

A TrialWorkspace lives for one electronic step. A numerically invalid field
or an incomplete sampled proposal releases the pending Zone trial,
restores the saved input and refreshes H before retry. A usable proposal may
update the input. DirectDensity prevents it from authorizing convergence.
Full-map acceptance transfers the complex density and columns. Only after
the physical endpoint and its outputs are complete can the step publish its
response history. No trial data are added to a restart.
