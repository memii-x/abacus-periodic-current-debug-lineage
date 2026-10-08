# sHG stage audit for coupled compensation

2026-10-09. Read-only inspection of the main-derived production path. This is
an integration contract, not a claim that current sHG is equivalent to the
independent moving-frame oracle or that a new production propagator is approved.
Audited files are unchanged from main `06e679f01ca1727939663c2da08d580c960c60b4`.

## Observed source map

| Quantity | Actual source | Observed semantics |
|---|---|---|
| Right field | `td_field_manager.cpp:sample_field` | E at arrival q*dt; summed in Hartree field units |
| A interval | `td_field_manager.cpp:advance_interval/select_A_prop` | Simpson integration gives A_left/A_right; A_prop is their arithmetic average |
| File A | `td_field_manager.cpp:select_A_prop/A_state_ha` | Stage-sample file aliases state A; independent endpoints unavailable |
| Propagation phase | `esolver_ks_lcao_tddft.cpp:runner` | prepare_arrival, set right field, set A_prop before electronic SCF |
| Right H/S at common phase | `operator_lcao.cpp`, `overlap.cpp` | Current real-space blocks folded at A_prop |
| Left H/S at common phase | `esolver_ks_lcao_tddft.cpp:prepare_common_phase_history` | Prior accepted real-space H/S refolded at current A_prop, not copied from old endpoint-phase Hk |
| Time stage | `middle_hamilt.cpp:half_Hmatrix` | Supplied common-phase left and right H/S arithmetic average |
| CN units | `solve_propagation.cpp` | S +/- i*dt_atomic*H_Ry/4, hence B_Ha=H_Ry/2 |
| Normalization/energy | `evolve_psi.cpp` | Explicit arrival endpoint S/H supplied by esolver; CN stage S not substituted for endpoint S |
| Occupied selection | `fixed_occupied_set_` passed to `solve_psi` | Band indices and positive density weights are separate caller-owned inputs |
| Accepted history | `iter_finish` | Accepted real-space snapshot only for conv_esolver; one current snapshot, not a multi-point curvature provider |

No material execution or full-program build was performed for this audit.

## Connection is already part of propagation H

`TD_pot_hybrid::update_td` reads `H_TDDFT_pw::efield_ha` and multiplies by two for
Rydberg Hamiltonian units. `cal_HR_IJR` adds the position-matrix field term and
subtracts `(dR*Et)*S*lat0`. The accepted HR copies retain these contributions
and their endpoint field. Thus an unphased/bare real-space HR is **not** a
connection-free physical Hamiltonian. Do not append the same connection twice,
or treat its apparent non-Hermiticity as a physical-H bug by symmetrizing it.

For fixed atoms/cell and unchanged overlap blocks the common stage has

$$A_s=(A_n+A_{n+1})/2,\qquad S_s=S(A_s),$$

$$B_s=\tfrac12[B_n(A_s,E_n)+B_{n+1}(A_s,E_{n+1})],\qquad
L_{C,s}=-iS_s^{-1}B_s.$$

This is not an arithmetic average of instantaneous endpoint generators
$L_C(A_n)$ and $L_C(A_{n+1})$. It is also not automatically an arithmetic
average of orthonormal generators. Therefore a fixed-frame coefficient K
cannot be passed unchanged to the new orthonormal kernel.

## Necessary orthonormal bridge

With $R=S^{1/2}$ and $Q=RC$, the continuous transformed generator is

$$F=R L_C R^{-1}+\dot R R^{-1}.$$

The second term must be included even though the original B already contains
the basis connection: it is the connection from changing coordinates to Q,
not a second copy of the original Hamiltonian connection.

For the positive Hermitian root,

$$R\dot R+\dot R R=\dot S,\qquad
\dot S=-\sum_j E_j S_{A_j}.$$

The Sylvester equation, not $\dot R=\dot S/(2R)$ in general, defines the root
derivative. In the eigenbasis of R its denominator is r_i+r_j. Check
$L_C^\dagger S+SL_C+\dot S=0$ and $F^\dagger+F=0$ independently. A failing
check must not be hidden by projecting F to its anti-Hermitian part.

The raw baseline endpoint map in Q coordinates is

$$U_{Q,raw}=R_{n+1}\operatorname{Cayley}(hL_{C,s})R_n^{-1}.$$

It is generally **not** $\operatorname{Cayley}(hF_s)$. The endpoint Lowdin
retraction is additionally state-dependent. This is the actual map whose
defect must be derived if retaining the existing CN+orthonormalization path.
The new kernel currently validates a different, explicitly orthonormal Cayley
reference. Do not silently swap these maps during integration.

Two possible development directions remain to be compared before a runtime
choice: derive compensation for the actual raw map plus endpoint retraction,
or explicitly introduce a separately identified endpoint-metric-preserving
propagation option. The latter is a new propagator design, not a mere adapter;
it must not supersede the user's previously deferred propagator research
without clarification. Both require physical SCF/history gates.

## History and closure gaps

`store_h_s_psi` can force-save at maximum SCF iteration, while accepted
real-space history records only true conv_esolver. A compensation caller must
fail closed on nonconvergence before advancing the physical state; checking
the snapshot version alone does not prevent the force-save path.

The current chronological provider holds only one previous accepted snapshot.
Curvature and its startup/noise/units contract require a separate owned history;
do not mutate that snapshot to carry correction terms or infer older matrices.
The right physical H is built from a trial density before the propagation that
creates the next output density. A conv_esolver boolean by itself is not an
independent rebuild of H from that output density. Compensation closure and
physical-H closure must remain distinct acceptance diagnostics.

Smooth field derivatives can be evaluated through explicit profile/sample
interfaces; gate discontinuities and stage-only A files must be excluded or
given explicit weaker semantics. No field coefficient change is made here.
The prior -E_dot/12 versus true-midpoint +E_dot/24 dispute is not resolved by
an orthonormal toy test; actual discrete-stage expansion is still required.

## Next bounded implementation

Implement a pure root/connection provider and a synthetic actual-common-phase
map oracle first. Then derive/test its transported and endpoint-retracted
defect against the original CN path. Retain the present orthonormal kernel as
an independent reference rather than treating its passing tests as a runtime
release. No new INPUT or production caller is added by this document.
