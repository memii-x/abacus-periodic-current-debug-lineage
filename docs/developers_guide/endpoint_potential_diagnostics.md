# Accepted endpoint local-potential diagnostic

`td_endpoint_potential_diagnostics` defaults to false. When enabled, it writes
`td_endpoint_potential_diagnostics.tsv` under the configured output directory.
It accepts explicit PBE, norm-conserving pseudopotentials, CPU fp64 LCAO sHG,
nspin=1/2, kpar=bndpar=1, fixed ions (all movement flags zero), and atomic
initialization without restart. Cell-changing NPT/MSST and socket-driven
dynamics are rejected. Altered/additional potential components,
meta-GGA, EXX, GPU, mixed precision and file-based vector potentials are rejected.

Only a truly accepted propagated electronic endpoint is sampled, after ordinary
H/S/WFC storage and accepted chronological history capture. The initial
ground-state endpoint and max-iteration force-save are excluded. The electronic
step and time come from TDFieldManager's current step and Hartree-time increment,
converted to fs; the MD step is not substituted for the electronic clock.

At that endpoint, `ElecState::vnew` contains the output-density effective
potential minus the preceding potential. For each spin separately, the caller
passes its const row to production `ModuleGint::cal_gint_vl` with an independently
allocated zero scalar HContainer. This synchronous call never refreshes live H,
Potential, coefficients, or accepted history, and retains no cross-step pointers.
The installed Gint identity, CPU/fp64 backend and full z-fast grid slab mapping
(dimensions, origin and indices) are checked before projection.

Every participating rank enters the projection, including ranks with zero local
grid points. The output contains `step`, `iter`, `time_fs`, three `A_state_*_ha`
components, zero-based `spin`, `world_max_abs_delta_V_Ry`, and
`world_max_abs_delta_HR_local_Ry`. Both maxima use world reductions. A_state is
metadata only: no phase multiplication or k-space folding is performed.

The measured matrix is the accepted **local scalar potential update**. It is
not a complete freshly rebuilt endpoint H, nonlinear residual estimate, force
error bound, symmetry-covariance test, or established explanation of instability.
Optional earlier matrix-output refreshes can change the cache construction stage;
the reported increment remains vnew's update and must not automatically be called
the difference between cached and rebuilt H.

Precondition, independent scratch allocation, normally returned projection
finiteness, and file I/O failures use synchronized world failure gates. Production
Gint internally allocates buffers before its collective transfer. A rank-local
allocation failure or exception inside that existing kernel is not made MPI
exception-safe by this diagnostic and cannot be repaired by a later reduction.

The focused `MODULE_LCAO_endpoint_potential_diagnostics_test` links the real
diagnostic orchestration and HContainer implementation. Its explicitly supplied
controlled projector checks policy, channel separation, ownership, empty-grid
participation and output/error handling; it is not grid-integration evidence.
The existing geometry stubs do not replace these tested implementations.
Fresh build/CTest, actual PBE material on/off invariance, and world-reduction
checks with MPI are separate required verification records. No pass or physical
validation is implied by the test's existence.
## Header dependencies

The frame owns a Vector3 value, requiring its complete definition. String and
vector are interface value types; iosfwd supplies stream declarations without
pulling in fstream. Input_para, matrix and HContainer use forward declarations.
