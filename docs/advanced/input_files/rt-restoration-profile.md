# Full-state restoration phase timings

Normal timer output now records whole-function scopes:

- RTRestore::restore_trial_density (all trial-density preparation);
- RTRestore::capture_accepted_state (all accepted-state construction);
- RTFullState::restore_unitary_state_impl (weighted DMK and accepted WFC restoration);
- RTFullState::make_unitary_psi (owning full-grid Psi materialization);
- RTDmrWorkspace::refresh (value replacement and native DMR transform);
- RTEndpoint::fold_unitary_endpoint (full-k H/S folding and provider construction).

These are nested scopes, not additive partitions of total wall time. Compare
individual scopes and calls between identical cases. Existing timer output may
omit sub-0.1-second totals. Instrumentation retains normal source/version and
allocation checks, and balances timers through local scope destructors on
exceptions. Negative-input tests require this balancing: an unclosed timer
would otherwise mask the next expected rejection with a timer::start error.

No INPUT, defaults, restoration values or consumer routes change. These
measurements identify optimization targets; they do not implement a speedup.
