# Silicon spinor fixed-frame checks

Run ABACUS in `pbe` or `hse` with two MPI ranks and one OpenMP thread per rank. These fixed-ion engineering cases read their fully relativistic Si pseudopotential and numerical orbitals from the repository. Copy the case to a sibling directory for each control so that output files are separate. If running outside the example tree, set both basis-data directories to the absolute path of `tests/PP_ORB`.

Both inputs use the same fixed-frame propagator for full and reduced controls. Set `td_kpoint_symmetry 0` for full k and `1` for the unitary reduction. Each case produces four accepted electronic endpoints on a 2×2×2 mesh. PBE uses a weak erf x field, an explicit 48³ integration grid, both atomic forces and Berry links of order two. Compare the total current separately at `out_current 1` and `2`. Set `out_dmr 1 16` to print the four Pauli components packed into each real-space density matrix.

HSE uses a 32³ integration grid, a nonzero step field along z, complex RI exchange, `out_current 2` and disabled forces. With k reduction active, setting `exx_symmetry_realspace 0` gives a third control that retains the full RI contraction. All three HSE runs should print the same field values and endpoint times. Compare changes in unwrapped polarization, the occupied metric projector, and the four exchange blocks. The tiny meshes and short propagation target implementation checks.

For the matched PBE 64-k timing case set the k grid to 4×4×4, all three real-space dimensions to 32, `md_nstep 8`, `out_current 2`, and `out_chg`, `td_sewing_diagnostics`, `berry_phase`, `cal_force` and `dump_force` to 0 in both controls. Retain the timing switch. The MD driver still requests a force buffer and evaluates the semilocal force in this configuration. Measured totals include that work.

## Native continuation

Use the same geometry, basis, k grid, spin representation, field, propagation step, charge predictor and MPI layout in both processes. This example writes a checkpoint at electronic step 2.

1. In a fresh copy of the input, set `md_nstep 3`, `estep_per_md 1`, `md_restartfreq 1`, `md_dumpfreq 1`, `out_wfc_lcao 2` and `out_freq_td 2`. Run to normal completion.
2. Prepare a new run directory with the same INPUT, STRU and KPT. Create a checkpoint directory containing `Restart_md.txt`, `Restart_td.txt`, the `WFC` directory, `STRU_MD_2` from the saved `STRU` directory, and **all ranks** of `RT_HS_ENDPOINT_2_*.bin`. HSE also needs all `RT_EXX_ENDPOINT_2_*.bin` files. Keep these files together from the same completed prefix.
3. In the new INPUT set `md_restart 1`, `init_wfc file binary`, `read_file_dir` to that checkpoint directory, and `md_nstep 5`. Observables begin at the saved electronic step 2 and continue through step 4. Compare with a continuous five-endpoint run at the same settings. Full-k and reduced-k each use their own prefix.

The spinor checkpoint restores the charge predictor at the original position in the SCF cycle and preserves the SCC increment used for semilocal forces. New scalar complex-HSE checkpoints also save the predictor. Existing scalar HSE checkpoints remain readable with the earlier predictor warm-up behavior. HSE force output stays disabled in these controls.
