# External RT response solver

Development worktree for an external material/field planner, native-memory
ABACUS backend adapter, and response estimator. This package is not dependent
on Codex or RT Studio at runtime.

The currently implemented commands are offline `inspect` and `plan`. They read
the original cell without replacing it, build nonmagnetic response symmetry,
check BEC and symmetric dielectric identifiability, and count unitary k orbits.

```text
python -m pip install -e .
rt-response inspect /absolute/path/STRU
rt-response plan /absolute/path/STRU --kpt /absolute/path/KPT --output plan.json
```

Selection first enforces requested-target rank and a configurable conditioning
limit, then minimizes trajectory count, then compares an explicit cost seed.
The default seed is the user's observation that halving representative k points
gave a speedup near 1.5. It is not a universal material timing model.

The primitive cell is diagnosed; no input cell is modified. Time reversal is
not included in field-preserving k orbits. A geometry prediction is not a
backend-confirmed mapping or scientific accuracy/speed acceptance.

The native-memory backend and true propagation path are under implementation.
No command falls back to a new SCF per direction, wavefunction readback, or a
mock backend when native-memory support is absent.
