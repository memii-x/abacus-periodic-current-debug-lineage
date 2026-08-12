# Dual-precision RT-TDDFT restart checkpoints

## Purpose

Long RT-TDDFT trajectories can diverge after a restart even when the restart
SCF converges.  The convergence only establishes self-consistency for the
reconstructed state; it does not establish continuity with the uninterrupted
real-time trajectory.  The existing LCAO restart files write wavefunctions
with eight significant decimal digits and vector-potential state with the
default stream precision.

## Interface

`td_restart_high_precision 1` enables a second checkpoint branch.  It is valid
only with `esolver_type tddft`, `out_wfc_lcao 1`, `out_app_flag 0`, and a
positive `out_freq_td`.

At every ordinary checkpoint, ABACUS writes:

- the unchanged legacy branch in `OUT.${suffix}/WFC/` and
  `OUT.${suffix}/Restart_td.txt`;
- a high-precision branch in `OUT.${suffix}/restart_high_precision/WFC/` and
  `OUT.${suffix}/restart_high_precision/Restart_td.txt`.

The high-precision branch uses `std::numeric_limits<double>::max_digits10`
for all LCAO coefficients, band energies, occupations, k coordinates, and
restart vector-potential values.  Both branches are emitted from the same
gathered in-memory wavefunction buffer and the same vector-potential objects.

For continuation, `read_file_dir` remains pointed at the common output
directory.  The default reads the legacy electronic checkpoint.  Setting
`td_restart_read_high_precision 1` redirects only `Restart_td.txt` and `WFC/`
to the high-precision subdirectory; `Restart_md.txt` and the ionic structure
remain shared.  The two continuations therefore differ only in electronic
serialization precision.

## Validation intent

The first long validation should create one uninterrupted 8x8x8 AlP history
through step 9200, then derive legacy- and high-precision continuations from
that common state.  The comparison must distinguish the immediate restart
transient from persistent high-frequency power after 200 fs.  A successful
high-precision continuation is evidence about restart fidelity; a separate
phase-disabled control is still required to isolate the long-time effect of
the midpoint-phase correction itself.
