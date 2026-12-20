# TD10 CPU launch planning

Run `bin/td10-submit --125 --moving --cores 32 --plan` in the input directory.
The runtime package installs the planner in `tools/td10/bin/td10-layout`
as `bin/td10-layout`. It takes a physical core count and a site, returns
two integers on stdout, and explains the decision on stderr. The shell
passes explicit `-n` and `-c` through without calling the planner.

The planner estimates propagation throughput before MPI starts. It never
starts a trial, edits a scientific parameter or claims to know the actual
symmetry reduction, grid work, projection accuracy or SCF iteration count.
The solver retains ownership of those decisions. Specifying a budget does
not alter the force, output, restart or prediction policy.

## Layout preferences

The new preferences apply to ordinary scalar mobile full-zone CPU PBE runs
on site 125 with automatic settings. Four and eight ranks are the measured
candidates at 32 and 64 physical cores. Thresholds are empirical starting
points guided by short paired runs. They are not hardware constants.

- With frozen Gaussian weights and several electronic steps per ionic step,
  keep four ranks for 32 cores. For 64 cores, consider eight ranks from
  64 k points with at least 16 estimated layer groups and four bands.
  Gaussian propagation uses the host mixer regardless of the threshold.
- With fixed occupations and at most 16 bands, a shallow initial z split
  may hide other usable divisors. Read only the local orbital headers.
  For extended widths eligible in `setup_pwrho.cpp`, look for a z divisor
  in the solver's 2 through 6 range allowing two groups per rank.
  This is a capacity estimate. `rt_spatial_tiles.h` scores all three axes
  on the actual mesh. Missing headers preserve the conservative preference.
- With forces every electronic step and fixed occupations, consider eight
  ranks on 64 cores even for 16 to 63 k points if k batches divide evenly,
  there are at least 64 bands and at least 32 estimated layer groups.
  On 32 cores with 64 to 127 k points and at least 48 bands prefer four ranks.
  These are separate hypotheses for grid work and per-rank dense work.
- Keep divisibility, nonempty band blocks, explicit pool and native restart
  constraints. No new preferences apply to spinors, collinear magnetism,
  reduced k grids, sites 235 or WSL. Ordinary full-zone launches can still
  be overridden with a full manual pair.

Run `python3 -B tools/td10/tests/test_td10_layout.py` from the source root.
For timing, pair the same input, state, binary, core budget, placement and
outputs. Measure `Run_MD md_line` minus `Verlet setup`. Check the iteration
history, force and current or dipole in addition to time. A changed MPI count
can change trial eligibility and floating-point reduction order. A layout
advantage within a few percent can be lost in run-to-run variation.
