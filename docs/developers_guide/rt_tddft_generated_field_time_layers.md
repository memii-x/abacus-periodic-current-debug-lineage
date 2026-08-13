# RT-TDDFT generated-field time layers

This beta7-lineage correction defines the electronic endpoint index `q` by
`t_q = q * td_dt`.

- `q = 0` constructs the initial state and does not integrate a future field
  interval.
- For `q >= 1`, propagation from `C_(q-1)` to `C_q` integrates the generated
  electric field only over `[t_(q-1), t_q]`.
- The vector-potential state for that interval is explicit:
  `A_left = A_(q-1)`, `A_mid = A_left + delta_A / 2`, and
  `A_end = A_left + delta_A`.
- The endpoint electric field used by the existing public output and direct
  field path remains `E(t_q)`.

Every generated velocity/hybrid-gauge waveform uses the same interval planner.
Trapezoid segments are selected from each Simpson-node position, not from the
outer electronic index. At a Heaviside switch, the arrival quadrature uses the
left limit while the public endpoint value keeps the existing right-continuous
definition. This removes the spurious endpoint half-weight from the vector
potential integral. A future change that makes Hamiltonian caches explicitly
left/right-sided at hard events is separate from this vector-potential fix.

The active interval convention remains inclusive:
`td_tstart <= q <= td_tend`. Thus `td_tstart = 1` first integrates `[0, td_dt]`,
and `td_tend` is the final arriving interval. Length-gauge field timing is not
changed by this correction.

Old restart wavefunctions were propagated with the former advanced vector
potential and cannot be converted into the corrected trajectory by rewriting
the saved vector potential alone. Scientific comparisons of this correction
should start from a fresh initial state. Restart equivalence for checkpoints
written by the corrected version remains a separate validation item.
