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
on site 125 with automatic settings. Four, eight and sixteen ranks were
compared on the same node. The thresholds are empirical starting points.
An MPI layout controls work distribution. The solver decides at run time
whether a given trajectory can use a [density extrapolate](td10_time_density.md),
a [host proposal](td10_gaussian_trials.md) or an ordinary SCF sequence.

- With frozen Gaussian weights and multiple electronic steps per ionic step,
  start with four ranks for 32 cores. For 64 cores, consider eight ranks
  from 64 k points with at least 16 estimated layer groups and four bands.
  For 4 to 16 requested bands, try four threads per rank on 32 and 64
  cores if each rank has at least eight k points on average and the
  orbital headers allow extended panels with at least 1.5 z groups per
  rank. A short matrix solve offers little work to a large thread team.
  Explicit tiles, an override of prediction or absent orbital metadata
  leave the ordinary preference intact. Use the actual input directory
  for the preview, including the relative paths to the orbitals.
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
