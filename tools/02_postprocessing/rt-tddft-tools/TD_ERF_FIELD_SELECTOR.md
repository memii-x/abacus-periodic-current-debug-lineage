# Normalized shifted-erf field selector

`td_erf_field_selector.py` resolves one continuous shifted-erf field for two
production time steps. It always includes an internal `0.01 fs` anchor during
selection and emits a deterministic JSON field card.

Example:

```text
python td_erf_field_selector.py --gap-ev 2.0 --eta 1e-4 \
  --h1-fs 0.10 --h2-fs 0.15 --amplitude-v-per-angstrom 0.001 \
  --output field-card.json
```

Copy the three values under `abacus_input` into every member of the time-step
family. Only `td_dt` changes between runs:

```text
td_error_amp  <F>
td_error_k    <resolved k>
td_error_c    <resolved c>
```

The selector minimizes the total interval count subject to the shared
midpoint-stage spectrum target. It reports the maximum leakage and maximizing
energy for the anchor, `h1`, and `h2`. A later time step should reuse the frozen
field and be diagnosed separately; exceeding the original `eta` is advisory,
not a runtime prohibition.

The current engineering defaults are `delta=1e-3` and a `1.0 fs` post-ramp
sample interval. They can be overridden for diagnostics, but changing either
one creates a different selection tuple and fingerprint.

The field fingerprint covers the physical field and selection tuple. It does
not include file paths or a runtime `td_dt`, so independently generated cards
with the same inputs have the same identity.

This is an engineering field-shape selector. Passing its spectrum target does
not establish RT propagator convergence or a material-specific excitation
bound.
