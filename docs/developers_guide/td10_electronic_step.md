# TD electronic step and its readers

The solver lends the physical columns of a converged ordinary scalar
full-zone trial to the commutator current. The transfer takes ownership
of the local vector after the ordinary host export. It leaves the shared
DMK exporter, the host wave including empty bands, and H/S unchanged.

Only a uniform positive prefix qualifies. The consumer binds its source
and electronic step to the accepted history and checks the layout, local
k order, width and arrival field before collective agreement. Any miss
keeps the original gather on every owner, including empty owners.
Only a gathered scratch panel may clear zero-weight tails. The local
contraction receives a const vector. The solver releases it after the
synchronous reader and before the next trial.

In the collinear RT_CURRENT record, wave_gather=0 counts an avoided
wave redistribution. The import timer also includes matrix transfers.
No new INPUT or environment option is required.

## Ordinary SCF readers

The TD schedule reserves complete evaluations from the first required
report through the end of the SCF loop. A projected sequence depends on
its initial reference and is not resumed across a report. A time-density
seed remains a legal initial guess even when every iteration is visible.
Each requested field or panel attempt still counts against scf_nmax.

Band output before mixing, charge backup from rho_save and the energy
breakdown after mixing share ScfOutput. Each uses its own convergence
flag at its original point. Per-rank restart_save reads rho every round.
Even without band or charge files, periodic energy details are due.
An early convergence can only come from a full map. An async backup
permit governs scheduling of the write, never its due date. The electronic
clock for WFC and the committed MD generation remain separate.
