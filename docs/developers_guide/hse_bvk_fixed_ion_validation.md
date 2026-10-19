# Fixed-ion RI-image comparison harness

This private validation branch keeps the MD time driver for paired MoS2
restart propagation, while avoiding unused ionic force calculations. It does
not add force or stress support to the RI-image repair.

For `calculation md`, `esolver_type tddft`, `fixed_atoms true`, `cal_force false`,
`cal_stress false`, and `md_out_force false`, input normalization preserves the
disabled force flag. Other MD input combinations retain the ordinary force
reset. The backing-cell MD adapter skips the force callback only when every
atomic coordinate is frozen and neither stress nor MD force output is requested;
it clears the unused force array. Moving coordinates and either output request
retain the callback. Consequently, this harness must not be used to validate
forces on frozen atoms unless MD force output is explicitly requested.

The same harness commit is applied to both comparison variants. Electronic
propagation, exchange contraction, endpoint normalization, input checkpoint,
field, and current/polarization observers are unchanged. The public phase PR
and the private main branch do not include this harness.

Focused checks cover input force-reset cases and the actual MD force callback:
fully frozen atoms, requested force output, requested stress, and mobile atoms.
