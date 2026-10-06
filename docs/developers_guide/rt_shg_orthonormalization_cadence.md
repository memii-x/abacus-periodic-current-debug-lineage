# sHG occupied orthonormalization cadence safety restriction

The MoS2 acceptance run on d9f6fc768 used cadence 2. Accepted skipped
steps had endpoint Gram defects around 1e-4, while repaired steps were near
machine precision. Force and current alternated with this cadence. Converged
charge self-consistency did not enforce the occupied endpoint metric.

With fixed equal occupations, repairing C with G^(-1/2) changes the density
from f C C^dagger to f C G^(-1) C^dagger. Positive repair determinants leave
the Berry-link phase unchanged; smooth Berry polarization therefore cannot
validate the alternating repaired and unrepaired densities.

This narrowly scoped safety repair changes the cadence default to 1 and
rejects larger values when both td_orthonormalize=true and td_stype=2.
Every sHG SCF propagation trial is then endpoint-orthonormalized before
density construction, using the existing distributed occupied implementation.
The propagation formula, endpoint-average stage, field timing, frozen
occupations, OFF path and other-gauge cadence support are unchanged.

This is NOT a proof that the raw CN map satisfies U^dagger S_right U=S_left,
nor a timestep-accuracy or current-polarization closure certification. Larger
cadences must not be re-enabled for sHG without a validated endpoint-metric
contract or separately reviewed guarded scheme. Keep raw and repaired Gram
diagnostics in fresh acceptance runs. No output from d9f6fc768 is reassigned
to this repair.

Verification must cover default/help/generated-documentation consistency,
valid cadence 1, rejection of sHG cadence 2/3, unchanged OFF/other-gauge
input behavior, and endpoint orthonormalization tests on actual MPI layouts.
Matched material F/J/P and zero-field controls remain a separate gate.

Local verification (2026-10-06): complete PBE/HSE executable targets and
freshly relinked focused suites passed (17/17 and 18/18 CTests). Each binary
passed six CLI cases: default/explicit sHG cadence 1, rejection of cadence
2/3, unchanged OFF and velocity-gauge cadence 2. Help and generated YAML/
Markdown agree. Verification uses the existing WSL GNU/OpenMPI builds.

The existing RT matrix test fixture omits MPI_Finalize: all six selected
propagation assertions pass at 2 MPI x 3 OMP, but a strict mpirun reports
abnormal exit. The separately labelled fixture rerun explicitly permits
exit without synchronization; it is not a clean MPI-lifecycle validation.
Production executable lifecycle and material accuracy remain separate gates.
