# RT propagation preparation reuse

Base: `1383d9b6ad68296854f28ead68c64a12f838f741`. This is an
implementation-only optimization of the existing common-phase propagation,
not a new propagator, occupation rule or physics approximation. No INPUT
parameter, stage time, default or scientific cutoff changes.

## Dependency audit and scope

The old `hamilt2rho_single` endpoint pass called `updateHk(k)` for every k,
then `Evolve_elec::solve_psi` repeated it. `updateHk` is not a pure getter: it
refreshes real-space operators when needed, selects the `nspin=2` HR backing
buffer, and folds the current propagation-frame H/S. It must not be skipped
merely because the number of representatives equals the full-BZ count.

Prepare the endpoint **immediately after the propagation loop's one update**
instead. The same refreshed HR/SR values supply the propagation-frame H/S and
the arriving-state endpoint H/S before moving to the next k/spin. The provider
does not update the Hamiltonian or write its H/S buffers. The null-provider
ordinary path still calls `updateHk` exactly once per k.

The CPU fixed-basis fast path's scratch owns only one local H/S pair, not `nks` pairs. Its view is
borrowed until the next `prepare` call; `evolve_psi` consumes it synchronously,
including recursive occupied-column packing. No consumer retains that view.
The live HR/SR **objects** are stable for this invocation; spin switches can
replace their data allocation, which is read afresh for every endpoint fold.
Tensor and moving-gauge paths retain the original all-k precomputation and
second update pass through `StoredEndpointMatrices`; in particular, moving
gauge DR preparation remains after that first real-space operator refresh.
No GPU or moving-ion equivalence is inferred from CPU fixed-ion verification.

## Phase cache contract

One provider belongs to one `hamilt2rho_single` call. Its copied `A_state` and
lattice are fixed for that lifetime. Cache only

$$p_A(R)=\exp(i\,A_{\rm state}\cdot(R_1a_1+R_2a_2+R_3a_3)\,\mathrm{lat0}).$$

The arithmetic ordering, `std::polar`, Fourier folding, row/column ordering,
descriptor and matrix values remain those of the former endpoint pass. Scan
the current HR **and** SR keys on each call and insert any newly encountered
R before parallel folding. This covers EXX-only keys, spin-specific coverage
and even a same-sized topology replacement, without a size-only cache guess.
Existing keys need no new exponential or tree allocation. No phase map is
shared between SCF iterations, accepted-state versions, cell updates or time
steps. The scan remains intentionally conservative and measurable.

Chronological accepted HR/SR history still folds at `A_prop`, independently of
the endpoint at `A_state`. Historical field connection, fixed-frame transforms,
CN solve, all strictly positive frozen weights and weighted SVD are unchanged.

## Diagnostics and verification

The existing optional fixed-length profile gains three local scopes:
`propagation.history_fold`, `propagation.endpoint_phase_table` and
`propagation.endpoint_fold`. They are reduced only at the existing end-of-call
collective; no per-k communication or output is added. Endpoint work now lies
inside coarse `propagate_psi`, so compare `hamilt2rho/total` and SCF wall time,
not the old/new `propagate_psi` label alone. MPI component maxima are not an
additive time partition.

Focused tests compare the new endpoint fold to the former independent map and
fold, for real/complex HR, skew cells, both matrix orders, new A, mutable values,
same-count key replacement, stable scratch pointers and no accumulation. A
tracing Hamiltonian/provider checks one update per k before endpoint access,
plus the ordinary null-provider path. Existing occupied transfer, Löwdin/SVD,
fixed-frame propagation and timing tests remain required at 1/2/4 MPI.

For the authorized AlP/AlAs 16-cubed short pairs, retain the coherent Intel
compiler/MPI/MKL build and 4 MPI x 16 OMP allocation. Compare old/new full and
new full/reduced J, delta-P, atom/net forces, accepted-state clocks, density,
energy and Berry reuse before re-enabling the original long batch. Report
solver and whole-cycle times separately. These short weak-tail tests do not
establish long-ramp, SOC or HSE material acceptance.

## Local engineering evidence (2026-10-18)

Release GCC11.4/OpenMPI/ELPA build with Libxc/LibRI OFF: 7/7 selected
CTest entries and 10 additional 2/4-MPI executions passed; production `tddft`
and `esolver` object targets compiled. New endpoint fixtures passed exact
element equality against the legacy fold, buffer-switch and fallback ownership
checks. This is not the production125 binary or a material benchmark.
The first CTest launch failed in WSL shell parsing of its regex, before any
test ran; direct `wsl --exec` fixed the harness and the complete rerun passed.

Governance check: no errors; six reviewed include warnings. `evolve_psi.h`
retains source compatibility for its existing public `EndpointMatrices` users
by including the new owner header. That header requires complete matrix-block,
vector, complex and map value types for its owning scratch and phase cache;
Hamiltonian, UnitCell, layout and timing objects remain forward declarations.
No additional global controls, default arguments or direct MPI calls.
