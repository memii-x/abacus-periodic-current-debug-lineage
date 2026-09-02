# RT field-preserving spatial symmetry

The first implementation stage provides a small, independently tested planner
under `source/source_cell/module_symmetry/field_symmetry.*`. Given the spatial
operations already found for the structure, it retains only unitary operations
whose Cartesian action satisfies

$$
R\mathbf E=\mathbf E.
$$

For a time-dependent scalar envelope with a fixed direction, this is the
spatial subgroup that preserves the complete field trajectory. The planner does
not add inversion and does not use antiunitary time reversal.

The current exploratory vertical slice is enabled with
`td_field_symmetry true`. It removes no wave-function phases: the existing
propagator evolves one representative k point per star, then the RT service
restores the full DMK/EDMK star in the original mesh order, rebuilds DMR, and
lets the existing force/current consumers use those matrices. Berry
polarization remains outside this switch because it needs complete k strings or
an equivalent wave-function reconstruction.

The first implementation is deliberately conservative: the RT driver must use
`calculation = md` and fixed ions (`md_nstep = 1`), one
Cartesian field direction, unitary operations only, no time-reversal pairing,
`kpar = 1`, LibRI-enabled build, and one MPI process. It must still be compared
with a full-BZ PBE reference before being treated as a production speedup.
The current weight-preserving implementation also requires a regular
Monkhorst-Pack mesh; explicit KPT lists with custom weights are rejected.
