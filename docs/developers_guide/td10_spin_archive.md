# Binary NAO checkpoints with spin

The optional `--pack-wfc` launcher switch requests one uncompressed archive
per output step on the CPU full grid. Each member is exactly the existing
binary NAO record. There is no change to the set of orbitals, its occupation
weights, k order, precision, cadence, current files or the propagation clock.
The usual loose-file path remains available by omitting the switch.

## Record identity

For a spatial mesh of N k points the file `wfg{q+1}_nao.tar` contains the
following records. Indices below start at 1. The spin-free filename suffix
is `g{q+1}_nao.dat`.

| nspin | Record number in header | Filename prefix |
|---|---|---|
| 1 | k | wfk{k} |
| 2, first channel | k | wfk{k}s1 |
| 2, second channel | N+k | wfk{k}s2 |
| 4 | k | wfk{k}s4 |

The archive path requires the complete, ordered local k mapping and a
single pool with all diagonalization ranks participating. Collinear order has
two channels of equal length. Existing fixed-frame, reduced and specialized
export calls keep their original storage path. A binary restart can detect
either the archive or the original record files without a writer setting.
Reject mixed complete layouts at one output index and unfinished archives.
The solver checks record names, k indices, the k coordinates provided by
the caller, headers, member lengths, padding and the archive trailer.
The current overlapped release requires the paired scalar state.
Spin checkpoints use synchronous publication. H/S and charge generation
are still separate files.

## Resuming

`tools/td10/bin/td10-restart` extends the preview launcher previously
distributed with SHA-256
`09d94fd740242c5dd61a700cd3e28f178c90dcd66800212b9517e034624462e6`.
Run the inspector at the parent case with `--check ../next N`, where N
is the new total number of MD frames including the initial frame. Then
repeat without `--check` to stage a separate case. No submission occurs.
The original force policy and resource references are carried forward.

The mobile imaginary-time spinor PBE+U case requires the original
`init_chg atomic`, explicit MPI grid and all RTHSEND4 shards. The inspector
checks each file envelope, field clock, record counts, matrix grid and
FFT coverage. The actual solver validates the distributed matrix topology,
Hubbard state and occupations. The helper does not redistribute matrices.
Collinear or ordinary SOC checkpoints without an RTD companion retain
their previous initial replay behavior. Compare a continued trajectory
against an uninterrupted control when checking restart accuracy.

If a downstream tool expects separate files, omit packing or unpack a
verified archive in a separate directory before processing. Old versions
that only recognize spin-free archives require the original loose layout.
Do not leave the archive and extracted members together in the WFC directory.

## Regression tests

Run the `ReadWfcNaoTest.ReadPacked*` cases with MPI and the Python
`tools/td10/tests/test_td10_restart.py` suite. The C++ case compares
the archive payload to loose output on identical arrays in the same
processes. It also checks all ranks' restored coefficients, including
complex components, states with arbitrary weights, changed coordinates,
mixed generations, temporary-file and trailer failures. The staging tests
exercise spin-local names alongside global headers and truncated or
misassigned native endpoints. Test the actual installer and replay separately.
