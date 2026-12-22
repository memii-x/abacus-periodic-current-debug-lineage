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
contraction receives a const vector. An interior step can transfer the same allocation to the next propagation.
The last substep releases it after synchronous readout.

## Inter-step columns

For an ordinary full grid, each scalar spin channel or spinor owner
retains just its local rectangular panel. The exact positive prefix of
every k must match. Padded weighted columns are never published to the
host. No saved local slice is needed for archive or force. A fast spinor
reader returns the actual buffer, even across changes of geometry. The
operators, DMR grid and image graphs have independent validity.

At the next step admission requires the preceding accepted source,
consecutive time, the same layout, orbital and k order, spin offset,
prefixes and left field. A change of image invalidates local columns
before the host applies sewing. Missing, mismatched and skipped generations
use the host gather collectively. No slice travels across an ionic
boundary or representative expansion. RT_ZONE reports left_columns
on the first sweep. The explicit host and comparison routes remain.

In the collinear RT_CURRENT record, wave_gather=0 counts an avoided
wave redistribution. The import timer also includes matrix transfers.
No new INPUT or environment option is required.

## Operator and density readers

The propagation setup borrows tagged real-space H/S by const reference
only until the fold maps are built. It retains no alias into a later
capture. Mutable observers still take an owning copy. A fast spinor
endpoint can also transfer its distributed full operator banks after the
accepted U refresh. Reuse requires a valid left column source plus an exact
match of ordered images and every local matrix element on all ranks.
RT_BEGIN previous_operators=1 skips two full gathers. The new geometry's
operators and connection are still constructed independently.

For ordinary moving scalar PBE, the next step may overwrite the whole
DMR before use. Skip host DMK construction only for a converged full-zone
owner with no periodic writer, separate matrix reader, explicit export
request, image crossing or force preparation at that next step. Return
the physical columns to the host even in this case. A replay, a response
worker and the final two substeps retain the normal density path.
RT_DENSITY reports an unused host DMK. The decision does not depend on
printing the current.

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

## Accepted endpoints

EndpointReaders is resolved once per step. The same decision reaches the
SCF finish, the observer and the checkpoint writers. Replay of a moving
PBE companion precedes the first trial. A fresh companion needs both the
absolute electronic output clock and the ionic restart clock. The two-spin
path restores both H banks and keeps its synchronous companion. Only a
scalar paired endpoint can overlap the private density write with force.
Host WFC and field output use the same electronic period as MD publication,
but only MD can publish the generation after the second kick.

Mobile SOC+U and native fixed-frame endpoints require a separate operator
history. Preserve the trial input potential for SCC when a force reader
needs native replay or a save. Keep the accepted onsite projection before
history capture and leave the folded operator, real-space history and
dense fallback distinct. Fixed-frame deferral requires an interior step
without native replay or save. Every TD backend waits for convergence after the outer exchange
update. A failed TD solve retains ordinary iteration diagnostics but
cannot replace the left history, call host after_scf, advance the restart
clock or start another electronic step. This applies to TD initialization
and file replay too. Ordinary ground-state SCF outside TD is unchanged. Recomputing an ionic arrival uses adjacent images of the saved
drift. Re-entering a whole electronic step after field output is unsafe.

Exact exchange does not consume the PBE companion. Hybrid-gauge EXX still
reconstructs the accepted density before iter_init and restores the native
exchange operator where applicable. A new process at a nonzero step in
another gauge can lack dm_last_step. Keep the existing explicit failure
in that path until a matching restart format and density source have been
verified. Never substitute the uninitialized density or a PBE snapshot.

## Runtime contract

ExecutionOptions captures solver policy once. An explicit option, including
an empty value, retains its distinct meaning. The launcher estimates work
before k-point and MPI ownership are known. ZoneStep::request selects the
actual representation from the frame and mapping, tests the algorithm and
reader constraints, then votes on local layout and occupied widths before
choosing reuse. A different outcome emits a new route with the step and
reason. Explicit check mode continues to produce the host reference.
Changing the process environment mid-run is unsupported.

Fixed-frame operators never use the physical interval cache. A variable
occupied prefix may use folded operators, never an equal-weight series.
Ordinary scalar FFT ownership and exact endpoint banks are independent
of binary WFC output. Direct replay and generation publication retain the
original file and layout restrictions.

## Owning an arrival

MD supplies an ionic path and force points. The response worker supplies
a prepared geometry. Both issue an ElectronicStep at the next absolute
index. The request validates adjacency and final readers before consuming
the previous step's scratch. ElectronicInterval owns the predictor and
scratch only across compatible samples in this MD interval.

The solver owns the live state. solve_rt_trials may retry a failed map
within the arrival. The LCAO mixer determines convergence and may restart
an EXX outer iteration. Collective agreement precedes the Zone export
and commit_rt_endpoint, which owns the new source, H/S, U and force SCC.
Only success allows deliver_rt_endpoint to dispatch host output, advance
the predictor, arrange the field clock and publish the next response.
A paired archive retains its clock callback until the write completes.
MD still owns the second kick and the final atomic generation index.

The arrival check prevents consuming the same request twice. A failed
arrival is terminal for that solver. Restart from an intact checkpoint.
The check does not roll back an already advanced field or filesystem.
Concurrent trajectories in one process are outside this contract.

## Single-node layout

For ordinary moving scalar runs on site 125, td10-layout reads the same
KPT and standard STRU/NAO headers as the run. The integral of squared AO
support count is a sum of weighted sphere intersections over periodic
atom images. This scalar is independent of the axis used to split the FFT.
Disk areas along the FFT axis estimate the separate communication skew.
An overly expensive image enumeration uses the existing fallback.
Unknown inputs retain
the conservative launcher. Fixed MPI/thread requests take precedence.

For each feasible power-of-two team count the launcher scores k solves,
real-space contractions, FFT slabs, replicated operator and transfer
work, and output. The rates are relative estimates for this CPU class.
A near tie within one percent favors fewer copies. No trajectory,
material name, timing feedback or previous SCF decision selects a case.
The solver checks actual k weights, AO widths, grid hits and communication
coverage. It can still divide the grid differently from the FFT owner.

The grid search exits on the first supported point without allocating a
coordinate vector. It retains the original order, norm and inclusive
cutoff. Moving connection validation partitions disjoint entries before
reducing the finite flag and maximum. Every k owner sees the same scale.

A k owner schedules (operator slot, AO pair) jobs together. This leaves
more independent work when a real-space cell has few atom pairs but many
periodic images. Each job still folds all images into its own output and
uses its own stage or arrival phase. The metric and old-H batch completes
before addition of the midpoint connection. The physical input, FFT grid
and exported columns do not depend on the order of independent jobs.

The launcher counts ordered AO entries for each overlapping periodic
atom pair separately from the integral of its overlap volume. Axis
permutation preserves both estimates. It may change the FFT traffic.
The exchange score models the additional rank copies of each real
matrix, including three position operators for commutator current.
The effective 8 GB/s for packing, collecting and unpacking on this node
is a cost estimate. The model does not change the actual communication
schedule. Rank choice is limited to eligible scalar workloads, and the
explicit layout still overrides the estimate.

The setup term models the local portion of GintInfo::init_atoms_.
Types run sequentially. Within one type each atom owns all its images.
For each type the expected grid visits per rank therefore scale with
the number of atom batches and the support volume divided by the cell
volume. The effective rate for the layout-dependent part is about
100 million point-image visits per second on the development node.
The estimate ignores common work such as walking nonlocal blocks.

### Density on a predicted field

Only a provisional local-field map with a matching FFT input may
interpolate charge. On the FFT owner the initial guess is x. Contract
the new D(R) in double on even x and y mesh indices and every z plane.
After any working-box exchange, continue only the difference F(x) - x
periodically in the plane and add it to x. Do not low-pass x itself.
Native or balanced layouts must agree collectively before this map.
Odd in-plane sizes, missing input and unavailable mesh workspace keep
the full density proposal, with the same predicted local field.
Workers receive an explicit selection owned by that invocation.

The approximation can change the mixer proposal. It never qualifies a
map for acceptance, supplies an endpoint force or becomes the restored
input on its own. The next full evaluation still includes the actual
local potential, density and physical convergence check. RT_LOCAL_FIELD
reports sampled_density independently of whether field prediction ran.
