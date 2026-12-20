# C5 field timing experiment

This diagnostic branch starts from TD10 v0.5.3 (2116a2ecc). Do not package or merge it as a release.
Use a common scalar full-zone sHG initial state, identical raw forces, no predictor and the same electronic and ion time steps.

Two independent process settings give four arms. Leave both unset for the release behaviour.

* `TD10_C5_INTERVAL=next` integrates the analytic field from n to n+1 on arrival at electronic step n. The unmodified branch integrates from n-1 to n. Both keep the n sample of E, activation window, initial zero A and checkpoint index.
* `TD10_C5_FOLD=previous` folds only the left H and S at the preceding propagation phase on the real scalar CPU zone path. By default both sides use the current stage. The geometry, moving connection, endpoint metric and density phase keep their usual producers. This is a controlled proxy for using stored matrices. It does not reproduce a conditional rephasing test in another code.

Start each arm at step zero. If continuing one arm, keep its flags unchanged. The existing checkpoint records the current interval endpoints, so the next advance captures that interval's phase. It does not encode diagnostic flags.

Validate stage and endpoint A against a separate integral of the prescribed pulse. Check the full force series and both frame and component errors at the peak. Agreement with another run identifies a source of differences. Independently check time accuracy against the analytic drive before interpreting agreement as correctness.
