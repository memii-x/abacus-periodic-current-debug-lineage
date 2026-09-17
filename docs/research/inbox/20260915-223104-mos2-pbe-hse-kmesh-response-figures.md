---
id: 20260915-223104-mos2-pbe-hse-kmesh-response-figures
project: abacus-periodic-current-debug
created_at: '2026-09-15T22:31:04+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: unrecorded
title: MoS2 PBE-HSE kmesh response figures
---
- [evidence] Historical PBE MoS2 k-mesh artifacts for Jobs 48338--48341 were reloaded from `results/mos2_k_convergence/{k12121,k16161,k20201,k24241}`. Shared field/log records show the driven vector potential in Ay; the 0--25 fs curves therefore use y as longitudinal and x as transverse.
- [repro] Added `results/mos2_k_convergence/render_mos2_kmesh_xy.py`; it preserves the legacy R1/R2-to-Cartesian projection and calls the bundled `tddft-polarization` `plotter.py`. It generated `figures/pbe_kmesh_{current,polarization}_{x,y}_0_25fs.png` and `mos2_kmesh_xy_summary.csv`.
- [decision] Use the 0--25 fs window for the historical PBE k comparison. The same jobs have `td_tend=500` but the finite field is hard-cut at 25 fs; the 25--125 fs tail is a hard-quench response and is not treated as a smooth platform or k-convergence result.
- [evidence] Existing HSE k12/k16 figures and raw outputs are in `E:/cc projects/abacus-preprocess-project/results/MoS2_HSE_kpoint_12_16_20260909`; the x-directed longitudinal curves use `current_tot_comm.txt` and show near-overlap for k12 and k16.
- [evidence] The archived INPUT files for PBE Jobs 48338--48341 are identical apart from KPT and explicitly set `td_vext_dire=2`, `td_error_amp=0.016`, `td_ttype=5`, `td_error_k=0.4`, and `td_dt=0.05 fs`; ABACUS defines `td_error_amp` and `efield_0.txt` in V/Angstrom, so the plateau is `0.016 V/Angstrom = 1.6e8 V/m`.
- [conflict] Do not use `figures/pbe_kmesh_polarization_x_0_25fs.png` as a physical transverse-polarization result. The adapter reconstructs `Px=(-P_R2 sin(theta)+P_R1)` by cancelling two lattice-direction Berry contributions; finite-k directional Berry errors and seven-decimal log output are amplified in the small residual. The trace fails the independent `Jx=dPx/dt` check by about `2.76e5` in RMS amplitude with correlation `0.0072` for k24. The raw `current_tot.txt` `Jx` remains the supported transverse observable; a trustworthy Berry `Px` requires a converged, higher-precision Cartesian Berry route.
- [learning] In the crystallographic axes used by these MoS2 runs, D3h gives `chi_yyy=-chi_yxx=-chi_xyx=-chi_xxy`, while `chi_xyy=0`. Thus the allowed x-field transverse channel `P_y(E_x^2)` is not symmetry-equivalent to the forbidden y-field transverse channel `P_x(E_y^2)`; their current magnitudes must not be compared as estimates of the same tensor coefficient.
