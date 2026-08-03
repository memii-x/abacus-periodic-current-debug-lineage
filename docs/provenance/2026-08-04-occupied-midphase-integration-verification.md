# Occupied-subspace propagation + exact sHG midpoint phase integration verification

## Version

- Integration branch: `codex/beta7-occupied-propagation-midphase-20260804`
- Occupied-subspace parent: `5a96e82ee1505832898576d1ff0b873c9f4c37be`
- Exact-midpoint-phase parent: `b925a3b369359a8388b2f09a0a621b9e48b817cd`
- Merge commits: `ecd3c0b24` and `8da2fb09a`
- ABACUS reported version: `v3.11.0-beta7`

This integration keeps the two changes logically independent in Git and combines
them without altering the native propagation time layer or the current
observable definition.

## Memory ownership and repeated-step behavior

- The cached bare endpoint `HR/SR` matrices are owned by `std::unique_ptr`.
- A fixed structure reuses the existing allocation through `set_zero()` and
  `add()`; a structure-size change replaces the owner rather than retaining old
  storage.
- Temporary phase-folding and gather buffers use automatic `std::vector`
  storage.
- The previous `force_rt_overlap.cpp` temporary-array leak is closed with the
  corresponding `delete[]` calls.
- The occupied-subspace Löwdin path uses a dedicated active-size BLACS
  descriptor, while inactive columns remain allocated but are neither
  propagated nor transformed.

## Tests

The fully merged source was compiled as the main ABACUS executable and ran the
following RT unit suites successfully:

- middle Hamiltonian: 1/1 passed;
- band energy: 1/1 passed;
- propagators (CN, Taylor, ETRS): 3/3 passed;
- normalization/Löwdin/occupation metrics: 11/11 passed;
- `Upsi`: 3/3 passed;
- explicit two-rank BLACS active-subspace test: passed on a 1x2 MPI grid.

## Actual MoS2 sHG smoke run

- Directory: `/home/zya/abacus-runs/mos2-beta7-occupied-midphase-memory-smoke-20260804`
- Parallel layout: 4 MPI ranks x 3 OpenMP threads
- Electron-evolution steps completed: 121
- Exit status: 0
- Wall time: 107.44 s
- Maximum resident set size: 1,115,252 KiB
- Active-band range over k points: 13--14 of 23 total bands
- `current_tot.txt`, `current_tot_components.txt`, and
  `lowdin_orthonormalization.txt` were produced.

After the midpoint cache was established, resident memory remained at the same
approximately 1.1 GiB level as the standalone midpoint-phase run; this smoke
test showed no stepwise linear memory growth.

## Reproducibility hashes

- Local test binary SHA-256:
  `92ebaae8edd5da2173aeb7ea59582b7887689cde050e21e35e4b46def6e6051c`
- Smoke INPUT SHA-256:
  `9176afae0aed65168e1956c8fdf8b5b496ba08f6002e23d3c84f30d8185fb449`

The local binary is a validation artifact only. A formal server binary and a
formal science run require the integration commit to be pushed and verified in
the project GitHub repository first.
