# Scientific lineage and reproducibility map

This private repository preserves the Git history used for the periodic-system
RT-TDDFT current investigation. The scientific base is **not** the unmodified
official `2257279b` tree.

## Mother line

```text
f09748a48  server starting point
└─ f086efed7  committed snapshot of f09748a + 16 erf/sHG custom source files
   └─ 8f67f0c83  design: current1 operator-component ledger
      └─ 69251a36b  implementation: current1 operator-component ledger
         └─ 16767e262  design: endpoint-overlap normalization A/B
            └─ f20637dcb  endpoint overlap diagnostics
               └─ 43da3627e  endpoint-S normalization
                  └─ 05f42637a  design: occupation-block diagnostics
                     └─ 04a3a64af  occupation-block overlap diagnostics
                        └─ 5ef17b42c  design: full-band Löwdin test
                           └─ 2cab0f7cf  full 23-band Löwdin orthogonalization
```

## Descendants of the full-band Löwdin point

```text
2cab0f7cf
├─ fcef2d57a  design: coherent-midpoint current
│  └─ 808eee7ed  implementation: coherent-midpoint current
└─ bf89b94e6  design: Endpoint-A + full-band Löwdin
   └─ 7b6a281c6  implementation: Endpoint-A + full-band Löwdin
```

The two descendants are separate experimental branches. Neither should be
presented as a linear successor of the other.

## Preserved branches

- `codex/current1-operator-ledger-f086-20260726`
- `codex/current1-overlap-metric-legacy-f086-20260726`
- `codex/current1-endpoint-normalization-f086-20260726`
- `codex/current1-endpoint-a-lowdin-f086-20260727`

The default `main` branch is based on `7b6a281c6` and adds only provenance and
107 build/run material. Exact scientific source states are identified by tags.

## Data boundary

This Git repository stores source, design documents, provenance records, and
small build/run scripts. It intentionally excludes compiled binaries,
`OUT.ABACUS`, wavefunctions, pseudopotentials, numerical orbitals, and complete
production outputs. Those assets remain in external archives and are referenced
by path and SHA-256 in the provenance documents.
