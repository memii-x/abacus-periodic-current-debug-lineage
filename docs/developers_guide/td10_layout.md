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

## Decisions made after launch

The launcher cannot see the final FFT sticks, the intersections with local
orbitals or the current structure factor. The following decisions use those
data inside the solver. They do not require a new INPUT option.

- **Tiles.** On the eligible extended panels,
  [the tile search](../../source/source_pw/module_pwdft/rt_spatial_tiles.h)
  keeps the current block on a numerical tie. The comparison margin scales
  with the cost. Repairing an empty z slab still takes priority. User block
  dimensions take precedence. The existing 13/27-orbital defaults permit
  specialized kernels and still bypass the general search unless a split is
  required. A score estimates work and cannot rank every contraction shape.
- **Integration boxes.** The automatic [box planner](../../source/source_hamilt/module_gint/grid_boxes.h)
  uses the globally assembled orbital widths for this geometry on the existing
  power-of-two pools, including four ranks. It compares the reduction in peak
  squared-width work with packing, unpacking and transfer over actual box
  intersections. Volumes are in grid blocks. The common point count cancels.
  The full-transfer allowance of 15% scales with the ratio of peak remote
  volume to peak packed volume. A separate copy estimate charges a read and
  a write per word. Both comparisons are heuristics. Explicit supported
  `ABACUS_RT_SLAB` modes retain their own selection. If no rank moves,
  `RT_SLAB` reports the original work and there is no second support scan.
  A proposed cut still needs collective coverage validation. The FFT owns its
  original planes throughout.
- **FFT lines.** [Local batches](../../source/source_base/module_fft/fft_line_batch.h)
  divide complete x or z transforms. Each axis keeps the native plan for a
  single chunk or a small estimated workload. The initial crossover of 8192
  point-stages (lines × length × log₂(length)) comes from short CPU FFTW
  tests. For a short final wave, round the work per thread to a multiple of
  four complex doubles. Large batches retain their previous widths.
  `ABACUS_RT_FFT_BATCH=lines` requests the previous fixed widths. Inspect
  `RT_FFT_LINES` for the chosen widths. A width of zero denotes the native
  plan. This decision does not select the shared transpose or real-field pairs.
- **Reciprocal forces.** The CPU TD force routines can share the same
  [ionic phases](../../source/source_pw/module_pwdft/force_phases.h) across
  spin representations. Automatic mode compares local trigonometric work
  (ions, local G count, NLCC and SCC) with the index and axis scans.
  `ABACUS_RT_CC=phases` bypasses the cost estimate. Both routes check the
  lattice, integer indices, finite tables, unit harmonics and reciprocal
  coordinates. Each Cartesian dot product uses a rounding bound proportional
  to the sum of the absolute products, including cancellation. A failed check
  uses direct trigonometry for this call. Atom parallelism for the core term
  remains available with direct phases. `ABACUS_RT_CC=atoms` requests it
  independently. `RT_PW_PHASE` reports the local result and reason.

Timing decisions never reject a predictor, accept an unfinished SCF iteration
or modify requested readers. To compare compilers, first check the analytic
high-order Gaussian radial transform in `SphericalBesselTransformTest`.
The recurrence boundary fix affects the reference and optimized builds alike.

## What to compare before changing another default

| Path | Work that can dominate | Selection boundary |
| --- | --- | --- |
| k owners and real space | replicated setup, last wave of k points, FFT planes, output | Use the launch estimate only for its supported site and input. Retain explicit process and thread counts. |
| Scalar density and local potential | dense buffers for sparse image lists, row spans inside a block | `scalar_grid.cpp` already compares bank storage with eight dense equivalents and checks available panel shapes. Pair count alone does not describe the rows multiplied. |
| Plane folding and matrix exchange | a matrix per plane residue, or metadata for changed entries | `zone_plane.cpp` compares image storage with plane storage. `zone_step.cpp` compares values plus index bytes against the full message and votes across ranks. The four-point sign transform has its own implementation. |
| Trial work | small sampled sets, interpolation, final full evaluation | `zone_sampling.cpp` and `zone_policy.h` use k coverage, real grid size, band work and solver tolerances. The convergence decision belongs to the full calculation. |
| Radial integrals and spatial gradients | first use and geometry changes, radial stencil and shell multiplicity | Reuse only matching radial inputs. Keep derivative formulas and eligible shell specializations. Compare the force kernel on the actual orbital layout. |
| FFT communication | shared mapping, first-use validation, network topology | Shared exchange is a separate explicit request in `run_md.cpp`. The local line estimate cannot infer node placement or how long initialization will take to amortize. |
| Density matrices, current and restart | extra gathers, persistent state, file traffic | Use the live layout and requested readers. Account for all output through close. A change in the cost of an unrelated public SCF implementation does not establish a crossover in the TD workspace. |

For a short run, report `RT_MD_TIMING advance` and process wall time
separately. Review each geometry's `RT_SLAB` and `RT_SLAB_TIME` records.
The latter count exchanges and include waiting for other ranks. The absence
of redistribution alone does not establish an end-to-end speedup.

## Occupied columns in CPU propagation

A leading occupied block uses the existing local wavefunction buffers when
both BLACS layouts agree, including their leading dimensions. Other masks
redistribute the previous state and return only the propagated columns.
The trial density omits exactly zero trailing occupations. Interior holes
retain their zero weights. The complex density uses the conjugate on the
first AO index, including for spinors. Full checkpoint and image history
still use original band numbers.

The zone route already contracts occupied columns on k owners. Its exchange
map factors each rank's row and occupied column indices. Both axes are
exchanged in rank order and compared on every interval before reusing an
immutable slot map. This cache holds no communicator, coefficient, field
or geometry. The current interval owns its k partition and return limits.
In RT_ZONE, column_map reports index reuse independently of left_columns,
which reports reuse of physical orbitals.

Ordinary hybrid-gauge owners may carry accepted occupied columns over an
ionic boundary. Import requires the immediately preceding step and source,
the same layout, points, occupied widths and matching endpoint field on all
ranks. Image transport invalidates the columns before rephasing. Replay,
changed cells and file-supplied vector potentials retain the host fallback.
The map and column decisions are independent.
