# Owned fixed-geometry sHG field connections

`TD_pot_hybrid::copy_field_connection()` returns three independently owned
real-space matrices in bohr,

$$D_{j,R}=\langle\mu0|r_j|\nu R\rangle-R_jS_R.$$

The snapshot has the operator's HR topology and fills only its actual field
neighbor support. It uses the same position integrals, orbital indices and SR
values as the existing field term. Thus the production contribution in Ry is
`2*sum_j E_Ha[j]*D[j]`. Complex SR values are retained; no symmetrization or
projection changes the numerical matrix. The existing field-HR arithmetic and
cache/update path are unchanged.

This first interface requires scalar orbitals (`npol=1`), unfixed real-space
containers (not gamma-folded storage), one borrowed layout owner, valid orbital
and neighbor indices and finite geometry/overlaps/integrals. Empty local
shards are supported. The three containers own their values/topology; their
Parallel_Orbitals owner must outlive them. Position_op's initialized tables must
match the supplied geometry and basis. The interface does not infer or validate
a missing geometry epoch and does not silently cache these snapshots.
This is a rank-local snapshot operation. A distributed provider must collect
local failures before entering later collective folding or propagation work.

`Position_op` supplies a safe const position-integral observer. A query before
initialization throws. Existing valid nonconst calls forward to the same
calculation. No INPUT parameter or runtime compensation caller is enabled.

## Real-operator verification and its limits

The focused fixture uses a real five-orbital H 2s1p basis, a displaced atom in
a 12-bohr periodic box and seven translations. Production TwoCenterBundle
supplies SR, Position_op supplies position integrals, and the actual field
operator supplies HR. Tests compare independent element construction and
`2 E dot D` against that HR, preserve live values/field/cache state, check
independent ownership, empty local blocks and invalid-input rejection.

At `lcao_dr=.01`, `lcao_dk=.04`, the measured paired residual
`Xi_j,R=D_j,-R^dagger-D_j,R-R_j SR` has maximum
`1.6641638730940933e-7 bohr` and total Frobenius norm
`5.653845508850482e-7 bohr`. These tests measure Xi rather than assert that it
vanishes. This numerical mismatch is relevant to physical-generator
compatibility; passing snapshot tests does not certify material compensation.

The first fixture used `lcao_dr=.02` and crashed during old position-table
initialization. PosOpBasis sized the Bessel grid with .02 while Orb11 indexes
with its hard-coded .01 mesh. The fixture was corrected to the production
default .01; the original failure is preserved in the verification logs.
Non-default radial meshes are an existing position-integral limitation, not
validated or repaired by this snapshot interface.

The same real FFT SR was subsequently retained while rebuilding complete
Position_op consumers at dk=.04 and .01. With k_direct=(.13,.17,.09),
A=(.11,-.07,.03), and Ey=.016 V/Angstrom, the folded field-only continuous
compatibility residual `||B^dagger-B-i*Sdot||_F` is respectively
`9.495104945e-11` and `9.315578999e-11 Ha`. Independently folding `E dot Xi`
agrees within `6e-20 Ha`; two-MPI repetition passes. Reducing position dk
alone does not remove this numerical mismatch. Whether a complete-generator
gate accepts it depends on the full H/S scales, conditioning and chosen
tolerance; neither universal rejection nor insignificance follows here.

The final real-connection suite passes 4/4 tests natively and per rank at two
MPI ranks. The full CPU/MPI executable links at f31d58547. Source/header additions
of array/memory provide the declared owned return types; no INPUT metadata
change is required. Full nonlinear SCF/provider/material acceptance remains open.
