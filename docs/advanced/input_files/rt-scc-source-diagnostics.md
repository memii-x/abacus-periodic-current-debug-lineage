# Natural SCC force source diagnostics

`td_sewing_diagnostics=1` additionally writes `td_scc_vnew_r<row>_c<col>.bin`
on each AO rank. The existing diagnostic default is off. No new INPUT,
potential update, force formula, or restart behavior is introduced.

The diagnostic captures the potential immediately before the normal RT
`iter_finish` and, on acceptance, immediately after that path and accepted-state
capture. It records the naturally produced `vnew`, checks `vnew == V_after -
V_before` exactly, and saves the charge on each side. It does **not** call
`get_vnew` again. At `cal_force`, another record saves the actual `vnew` about
to enter the force consumer. The independent replay requires this to equal
the natural increment byte-for-byte. These records carry the same accepted
step/iteration/source/generation/time/A identity as the raw force observer.

`charge_before` is the current hamilt2rho output entering iter_finish, not the
previous/mixed density that originally constructed V_before. `charge_after`
is the density after the normal convergence/mixing decision. Their equality
checks no extra density mutation at acceptance; it does not reconstruct the
entire potential history or independently validate the potential functional.

The supported diagnostic requires the potential and force grid pointers to be
the same initialized `pw_rho` mesh and non-gamma-half reciprocal storage. It
does not infer dense/smooth-grid equivalence. The complete-subgroup consumer
already restricts k-pool, moving-ion and unvalidated HSE force paths; this
diagnostic does not broaden those policies.

## Binary contract: RTSCC001

All numbers have native endianness, identified by uint64 `0x0102030405060708`.
Integers below are signed int64 except source/generation (uint64); reals are
IEEE float64. Arrays have no padding. Files are named by BLACS coordinates,
but real-space ownership is taken only from the explicitly stored pool rank,
`startz` and `nplane`, never inferred from filenames or MPI rank ordering.

Header:

- 8 bytes `RTSCC001`, endian marker.
- nx, ny, nz, startz, nplane, poolrank, poolsize, nspin, total_G, local_ig0.
- tpiba (real), local_G_count, then rows of 7 reals:
  G_direct[3], G_cart[3], actual `gg_uniq[ig2igg]`.
- atom count; for each atom: species index, tau[3] (Cartesian / lat0).
- species count; for each species: `msh`, then `r`, `rab`, `rho_at` arrays
  of exactly that length, taken from the loaded pseudopotential.

Repeated endpoint records:

- 8 bytes `SCCNAT01` or `SCCUSE01`.
- step, SCF iteration, accepted H/S source version, sewing generation;
  time/fs and A[3]; nspin and local real-grid length.
- `SCCNAT01`: V_before, V_after, vnew, charge_before, charge_after.
- `SCCUSE01`: consumer vnew only.

Each array is spin-major with local index
`((ix * ny + iy) * nplane + iz_local)`; global z is `startz + iz_local`.
An accepted substep without a force evaluation may have no consumer record.

## Independent replay

```
python tools/rt_diagnostics/scc_force_oracle.py OUT.ABACUS report.json
```

The reader checks unique rank/slab/G coverage, accepted identities, exact
natural increments, consumer equality and redundant raw-force rank equality.
It constructs the global real-grid potential, applies an independent normalized
forward NumPy FFT, takes only the recorded reciprocal members, and independently
integrates the pseudo-atomic radial charge with Simpson weights. It then
contracts the SCC force for each atom, preserving native Ry/bohr units. The
radial integrand is `rho_at * sin(q*r)/(q*r)` with its small-r limit: no extra
r-squared, volume, gamma factor or 4pi is introduced. The native fixed factor
2 is included once. nspin=2 averages the two vnew channels; 1/4 uses channel0.

Reports contain source-file SHA256, per-atom signed residuals and original
forces. Numerical consumer closure is distinct from SCF/grid convergence or
a physical response error budget. New snapshots have nontrivial diagnostic
I/O/memory costs and must be disabled for performance comparisons.

Engineering tests: `MODULE_LCAO_scc_snapshot_test` covers serialization,
nonmutation and malformed identities/increments/layouts. Python unit tests
cover an analytically known sine-potential force, spin averaging, reverse slab
ownership, endian conversion, missing ranks, truncated input and stale force
input. A material on/off check and full/reduced replay remain necessary after
compilation; test fixtures alone do not establish material acceptance.

## Actual overlap-force input snapshots: RTOVL001

With the same diagnostic switch, the finite-field overlap consumer writes
`td_overlap_kernel_r<BLACS-row>_c<BLACS-col>.bin`. Only the actual `direction=2`
kernel inputs are captured, for every k point and accepted force endpoint. The
callback is synchronous and borrows the matrices only while the kernel is
paused; when the switch is off it is an empty callback and adds no copy or
collective operation.

Each record carries the accepted state identity, the actual A/E/k vector and
spin index, global and local matrix dimensions, BLACS coordinates, local-to-
global row/column maps, atom orbital starts, and the five matrices consumed by
the kernel: stored DMK, H, the original S before inversion, folded overlap
gradient B, and folded partial-dot matrix Y. The record is local and must be
reconstructed with the stored maps; neither MPI rank nor BLACS coordinates are
assumed to identify ScaLAPACK ownership. A callback exception is reduced over
the force communicator before any rank proceeds, so a rank-local writer error
cannot leave other ranks entering the next GEMM.

The relevant native contraction is

$$
F_{I,z}=\operatorname{Re}\operatorname{Tr}_{I}
\left[D^T\left(2H^\dagger S^{-1}B_z-Y_z\right)\right].
$$

The snapshot stores `D` as the actual DMK; it does not store an EDMK substitute
or an already inverted overlap. The writer checks that the accepted A agrees
with the A supplied to the kernel and that all stored values are finite.
Offline four-way cross-contractions (full state/full operator, reduced state/
reduced operator, and the two cross combinations) are the next finite-field
force diagnostic. These records are engineering evidence only and are not a
force-convergence or physical-accuracy guarantee.

Header dependencies are std::array/std::vector for owned metadata and iosfwd
for stream declarations. Matrix, cell and reciprocal-basis implementation
headers are kept out of the diagnostic header; there is no global control.
