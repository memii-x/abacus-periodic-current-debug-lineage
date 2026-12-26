# Silicon under bias with a PBE0 exchange update at each RT trial

This engineering example uses a Gamma-centered 4 × 4 × 4 mesh, frozen ions, and the same complex RI settings in both stages. The short trajectory and loose integral screening are for a paired regression. Converge the basis, mesh, RI thresholds and time step for a material study.

Run from this directory in a single-node CPU allocation with MPI, MKL, Libxc and LibRI enabled. The two input directories refer to the repository's `tests/PP_ORB` directory. Use an absolute executable path in place of `abacus` if needed.

```sh
export OMP_NUM_THREADS=3 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
(cd static && mpirun -np 4 abacus > stdout.log) &&
(cd rt && mpirun -np 4 abacus > stdout.log)
```

1. In `static/OUT.ABACUS/running_scf.log`, check `HG_SYMMETRY`, `HG_SCF_ACCEPT`, `HG_SCF_CONVERGED` and `HG_FIXED_FIELD`. Keep the complete binary orbital set in that directory. The Wilson initial state includes a 0.05 V/Å bias along z.
2. In `rt/OUT.ABACUS/running_md.log`, require a stationary seed with `HG_HANDOFF_ACCEPT orbital_updates 0`. The three accepted frames are q = 0, 1, 2. The extra field turns on at step 1 and switches off at 2. Check the total field in `HG_RT_ACCEPT` separately from the extra field in `efield_1.txt` and the propagation potential in `vector_pot.txt`.
3. Compare all three components of `current_tot_comm.txt` and the electronic phase in `berry_pol.log` at each frame. Row 1 is q = 0. For q > 0 check convergence and the final `E_KohnSham` and `E_exx` of each electronic step. The first trial can reuse exchange at exactly the initial density. Further trials recompute exchange.

For a full-zone RT control, copy only INPUT, STRU and KPT into a sibling directory and set `td_kpoint_symmetry 0`. Keep `td_fixed_sewing_frame 1`, `symmetry 1` and the same static directory. To check the exchange traversal separately, repeat the same RT input with `ABACUS_RT_EXX_LISTS=0`. To test HSE, change both stages to `dft_functional hse`, remove `exx_singularity_correction spencer` in both and prepare a new seed in a fresh directory.

This handoff requires a fresh start. Keep `cal_force 0`, `dump_force 0`, `cal_stress 0` and all atom mobility flags zero. RT hybrid forces and moving ions are unsupported. See [the method and limits](../../../docs/developers_guide/hg-td10.md).
