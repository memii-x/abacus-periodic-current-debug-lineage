# Raw RT force diagnostics

Existing opt-in `td_sewing_diagnostics=1` additionally opens
`td_raw_force_r<BLACS-row>_c<BLACS-col>.tsv`. Each total-force evaluation
observes the actual per-term force matrices and assembled total **before**
crystal averaging, net-force removal, or `test_force` zeroing. Values are
scientific text at 17-digit precision, in native Ry/bohr, with no display
threshold. Labels include overlap, local/nonlocal derivatives, hybrid-gauge
Pulay, ionic TD field and raw_total. Allocated zero terms are retained;
unallocated terms are omitted, not invented.

All rows carry electronic step, SCF iteration, accepted source version,
sewing generation, time/fs and Cartesian A. They must be aligned to the
accepted-state snapshots and actual force invocation, not by line position.
These are reduced/global force terms: rank files are redundant observations,
not contributions to sum. Verify rank agreement rather than summing ranks.
Total-force supported RT inputs already reject unvalidated HSE/stress paths.

The observer is passed explicitly from RT to the common force consumer via
FSCalcConfig. Ordinary callers pass an empty observer; no new default INPUT
flag, mutable workflow switch, global lookup, MPI gather or physical formula
is introduced. A const observer cannot change the matrices through its API.
File failures are accumulated locally and collectively rejected after the
force call; no rank throws early inside the observer while peers are still
computing force reductions.

The output is diagnostic, not compensation, projection or a new restart
interface. Existing production force formatting and correction order are
unchanged. INPUT parser/default/type metadata is unchanged, so generated
parameter artifacts do not need regeneration; this document records the
additional output under the existing diagnostic option.

Validation must compare diagnostic on/off forces, sum active terms against
raw_total, verify rank and source identities, compare full/reduced atomwise
components and keep all initial frames. Reading a clipped old force table is
not a substitute. Compilation alone is not material force acceptance.

## Exploratory engineering checks (2026-10-12)

Dirty candidate application and esolver/hamilt_lcao builds passed at -j2.
Three local MoS2 endpoints (2MPIx1OMP) compared diagnostic full-on/full-off and
reduced-on, identical scientific settings. Full-on/off J, raw printed P,
MD force and final rhoG were bitwise identical. All rank-local observer
values were identical and accepted/EDMK identities matched at source versions
1/2/3. Sum of allocated terms versus raw_total differed by at most
8.013e-15 Ry/bohr, below the explicit two-sum gamma_n roundoff bound computed
from absolute term scale (~4.44e-13 Ry/bohr), not a near-zero force denominator.
Five parser negative/precision tests passed. This tests observer plumbing,
not formal material force accuracy or long-time acceptance; canonical project
evidence is analysis/full-field-subgroup/mos2-force-observer-exploratory-20261012.json.

Governance rationale: functional headers own/declaratively use std::function;
the existing gamma_only_pw global read remains unchanged (net reference0).
The force wrapper's observer receives only const matrices; no new unit test
mock alters the force algorithm. Material on/off is the direct nonmutation
test. Existing symmetry rotation CTest also passes. A post-publication build
and independently recorded run is still required for formal-version evidence.
