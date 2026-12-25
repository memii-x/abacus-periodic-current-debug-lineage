# Static finite field and TD10

This integration provides a unified imaginary-time electronic-structure solver and static-field handoff on top of TD10. The retired `shg_imag_time` solver has been removed; ordinary diagonalization remains the default (`scf_algorithm diagonalization`).

## Input parameters

- `scf_algorithm`: `diagonalization` (default) or `imag_time`. Works with both zero and finite `static_efield`, allowing direct switching between ordinary SCF and the imaginary-time solver. With `esolver_type ksdft`, it runs static SCF or fixed-cell relaxation; with `esolver_type tddft`, it verifies the step-0 stationary binary seed and hands off to TD10 real-time propagation from step 1 onward.
- `imag_time_method`: `wilson` (default, discrete variational Wilson/Berry links with preconditioned Riemannian L-BFGS) or `fft` (spectral `StringFFT` derivative with adaptive imaginary-time step; finite-field forces and `calculation relax` require `wilson`).
- `static_efield`: three Cartesian components of the periodic bulk electric field in V/Angstrom (default `0 0 0`). A nonzero `static_efield` requires `scf_algorithm imag_time` and cannot be combined with `efield_flag` or `gate_flag`.
- `imag_time_step` (default `0.5`) and `imag_time_thr` (default `1e-7` Ry): optional starting trial step and per-k-point occupied-subspace residual threshold.

## Static calculation and relaxation

Use CPU LCAO, one k pool (`kpar 1`, `bndpar 1`), a column-major BLACS `ks_solver` (`scalapack_gvx`, `genelpa`, or `elpa`), full complex k mesh, fixed integer populations, double grid precision and `symmetry -1`. Use `scf_algorithm imag_time` with `esolver_type ksdft`, `calculation scf` or `relax`, and `static_efield` in Cartesian V/Angstrom (zero or nonzero). The density check uses `scf_thr`. `scf_algorithm imag_time` enables `Numerical_Orbital_Lm::use_spline_grid()` so grid energies and analytic forces differentiate the same radial Hermite spline; `calculation relax` uses the finite-field BFGS path (`relax_method bfgs 2`) with rejected-trial rollback (`finish_ionic_trial`) and per-string Berry phase unwrapping. Under `imag_time_method wilson`, the static electronic gradient and field force use the exact same occupied Wilson links (and at `static_efield = 0` the occupied subspace is canonicalized so overlap forces match `CalEDM::cal_edm`). Use only a converged final geometry with its corresponding binary orbitals.

## Real-time TD10 handoff

For a fresh fixed-ion or moving-ion run (`fixed_atoms 1` or `0`) use `scf_algorithm imag_time`, `esolver_type tddft`, `calculation md`, `td_stype 2` and the same geometry, k mesh, model, `imag_time_method`, and `static_efield`. Keep the original lattice scale. Use `init_wfc file binary` and a clean `read_file_dir` containing the final, unindexed wavefunctions. An additional applied field (`td_vext 1`) must vanish at the origin. The initial state is checked for stationarity without a virtual propagation step. From the next step the regular TD10 propagator selects the backend. Check the `HG_HANDOFF_ACCEPT`, `HG_RT_ACCEPT` and `RT_ZONE_AUTO` records independently.

HG spinor onsite U (`nspin 4`, `dft_plus_u 1`) carries the full complex trial density with its current Peierls phase across both static forces and RT evolution. Under `ABACUS_RT_ZONE=auto`, semilocal HG spinor onsite U (`pbe`, `pbesol`, `lda`, `gga_grad 0/2`) runs on the TD10 Zone fast path (`ZoneStep::spinor_density`, `Handoff::Fast`, and `ZoneCurrent` for `out_current 2`) and falls back to the host path when unsupported operators or mixing modes are requested (such as `mixing_dftu 1` or `mixing_restart > 0` with `mixing_dmr 1`). Finite-field stress, arbitrary fractional populations, `occ_mat_ctrl != 0`, `dft_plus_u 2`, Yukawa U, and `md_restart 1` HG handoff remain outside this interface.

The port retains the solver log, root rank, read directory and two-Fermi status from the existing runtime context. Other changes reuse local input references to keep the dependency count down. The Kohn-Sham solver owns the static geometry and the RT solver owns the propagated state.
