# RT field-preserving spatial symmetry

For the code-aligned staged design, known gaps, and optional performance routes,
see [the implementation plan](rt-field-symmetry-implementation-plan.md).
The plan does not enable the deferred full time-dependent sewing path.

For the current uncommitted candidate and production/diagnostic diff boundaries,
see [the review baseline](rt-field-symmetry-review-baseline.md).

The first implementation stage provides a small, independently tested planner
under `source/source_cell/module_symmetry/field_symmetry.*`. Given the spatial
operations already found for the structure, it first retains unitary operations
whose Cartesian action satisfies

$$
R\mathbf E=\mathbf E.
$$

It then applies the stricter first-stage trajectory-compatibility condition:
every atom mapped by the operation must keep the same coordinate along the
field direction. Equivalently, the hybrid-gauge AO-center sewing must be
independent of $A(t)$. This excludes operations whose time-dependent sewing
would require an explicit cross-time connection in the finite-step propagator.
The planner does not add inversion and does not use antiunitary time reversal.

The current exploratory vertical slice is enabled with
`td_field_symmetry true`. It removes no wave-function phases: the existing
propagator evolves one representative k point per star, then the RT service
restores the full DMK star in the original mesh order, rebuilds DMR, and lets
the existing current consumer use those matrices. EDMK/force restoration is
still guarded and is not part of the validated first-stage path. Berry
polarization remains outside this switch because it needs complete k strings or
an equivalent wave-function reconstruction.

The first implementation is deliberately conservative: the RT driver must use
`calculation = md` and fixed ions (`md_nstep = 1`), one
Cartesian field direction, unitary operations only, no time-reversal pairing,
`kpar = 1`, LibRI-enabled build, and one MPI process. The validated vertical
slice is PBE with `td_stype = 2`; HSE remains outside this validation. It must
still be compared with a full-BZ reference for each new structure/field
direction before being treated as a production speedup.
The current weight-preserving implementation also requires a regular
Monkhorst-Pack mesh; explicit KPT lists with custom weights are rejected.
