# Scalar and collinear full-zone CPU propagation

The scalar model (nspin 1) and the two collinear spin channels (nspin 2)
use the same CN3 owner kernel as the spinor implementation described in
[zone handoff](zone_handoff.md). They retain the host's atomic or binary
wavefunction initialization. No INPUT keyword, file name, field sampling
time, convergence tolerance or MD schedule changes.

## Selection and scope

* Set `ABACUS_RT_ZONE=check` to compare each trial against the native solve.
  Native columns, energies and densities continue to drive the calculation.
  `ABACUS_RT_ZONE=feedback` lets the owners supply the trial energies and
  real-space density. The default remains off. Use one k pool, a full k list,
  CPU MPI with column-major complex coefficients and real H(R) and S(R),
  mixed gauge, CN3 and frozen occupied columns with Löwdin applied every step.
* `ABACUS_RT_INTERVAL=planes_series` reuses the left endpoint within an
  electronic step, uses the existing plane transform on complete local xy
  planes and the existing orthogonalization fallback. Incomplete planes
  use direct folding. The original k order is never changed.
* `ABACUS_RT_CURRENT=zone_check` compares the column contraction with the
  band-space current. `ABACUS_RT_CURRENT=zone` uses the contraction for
  `out_current 2`. Preserve the individual weights of the columns, including
  zeros. The host still writes the original per-k and total currents.
  Other current modes continue through their existing dispatchers.
* The full-zone sweep requires a contiguous, equally weighted occupied
  prefix per k and a constant prefix length within each spin. The two
  spins can have different lengths. Unsupported scalar propagation layouts
  use the host in feedback mode. Explicit cross-checks require a supported
  layout. In feedback mode the host also handles legacy DFT+U occupation
  updates (`dft_plus_u=2`, `omc!=2`) and self-consistent DeePKS. Those
  consumers read the k-space density matrix before the accepted-state
  handoff. The check path already forms that matrix on every trial.
  The host's existing force and stress restrictions still apply.
  No symmetry restoration, exact exchange, moving-gauge corrections,
  spinor-specific predictor, retained spinor handoff or accelerated force
  path is enabled by these options.

## State and ownership

The host lists all up-spin k points followed by all down-spin points. Each
channel addresses a separate interval of the same wavefunction array. Its
columns and band energies return to the original absolute indices, including
when the active band counts differ. Each occupied block at one k shares a
single factorization and a full Gram matrix. Empty owners still participate
in communication.

Spinor AO pairing remains mandatory for the spinor maps. Ordinary AO blocks
can have odd sizes. Build the two H graphs and the local DMR graphs from the
actual spin wrappers. Gather each endpoint overlap once per step for both
spins. H of the current trial is always refreshed. The real-space history is
copied at the accepted source version after image transport. The previous
and arriving overlaps have separate maps. Neither is reused across an ion
move by this path.

Use the stage phase for propagation and the arriving phase for normalization,
energy, density and current. The real part of the conjugated-first density
sum supplies one DMR per spin. Scalar degeneracy is already in the weights.
Validate all local spin buffers before installing either channel. The host
combines both densities for charge mixing and convergence. On acceptance
the occupied columns return to the host before rebuilding DMK, evaluating
forces and writing ordinary checkpoints. The restart format is unchanged.

The [single-writer option](rhog_single_writer.md) is independent of propagation.

## Checks

The relevant tests are `ZoneMath.ScalarOddBlockUsesTheSuppliedOccupationOnce`,
`ZoneWave.OccupiedOnlyReorderedBlacsAndEmptyKOwner`, `ZoneCurrent`,
`CurrentCommutator.NoncommutingPositionToWeightedCurrent` and
`ReadRhogTest.SingleWriterMatchesRankOrderAndReportsOpenFailure`.
Compare two propagation paths from the same complete binary initial
generation. Independent atomic diagonalizations can select different
degenerate states, particularly with unequal spin occupations. Check
occupied and inactive columns separately, all per-k currents, total current,
real-space forces, magnetization and the field clock. File identity alone
does not test a subsequent restart trajectory.
