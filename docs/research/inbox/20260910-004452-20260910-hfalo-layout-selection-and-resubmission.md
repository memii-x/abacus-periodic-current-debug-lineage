---
id: 20260910-004452-20260910-hfalo-layout-selection-and-resubmission
project: abacus-periodic-current-debug
created_at: '2026-09-10T00:44:52+08:00'
base_ledger_commit: a740d2a7c651ae98b313bb70947f026179fdf79c
status: merged
source_session: unrecorded
title: 20260910-hfalo-layout-selection-and-resubmission
---
## 2026-09-10

- [evidence] The originally queued batch `49708`–`49720` was cancelled before execution after its submission order was found to be wrong.  No scientific output was lost; the 64-core reservation `49694` on `cu06` was retained for layout selection and later released. Evidence: `squeue` showed all target jobs PENDING before cancellation; `sacct -j 49694` records the reservation and its completed/cancelled steps.
- [repro] Valid current-binary 47-atom HfAlO performance microbenchmark ran on `cu06` under source `e7deb90d789d58c72a920ff0628deba1e56be7b0`, binary SHA-256 `2355e96c449a62bc85f1e2a7d4eb4d3860da00c7f486cf4d4232de9529c86aee`.  It used the formal direction-1 `.10 fs` PBEsol/LCAO input, `243` k points and `1171` NAO, with only `scf_thr=1.5e-1`, `md_nstep=1`, and `td_tend=2` shortened for selection.  The reusable launcher is `submissions/hfoal_bec_pbesol_single_step_20260909/performance_layout_20260909/run_current_e7_layout.sh`; remote evidence is under `/public/home/hlx/zya/work/hfoal_layout_perf_e7deb90d_20260909/`.
- [evidence] Valid totals from one identical microbenchmark each were `64 MPI x 1 OMP: 747.67 s`, `16 x 4: 756.77 s`, and `32 x 2: 735.79 s`.  Corresponding total `td_propagation` times were `266.56`, `255.55`, and `283.50 s`; the calculated later-step averages were `46.24`, `23.63`, and `36.00 s`.  Berry output was `117.98`, `355.04`, and `190.59 s`, respectively.  Thus `32 x 2` is the fastest full microbenchmark by only about 1.5% over `64 x 1`; this is a layout-selection result, not a production-speed certificate.  The first direct-`srun` 64-rank attempt is excluded because its logs showed 64 separate one-rank MPI worlds; all quoted runs used one 64-CPU Slurm launcher plus `mpirun -np N`.
- [decision] Use `32 MPI x 2 OMP` for the 47-atom formal HfAlO matrix.  Do not run `8 x 8` now: `16 x 4` was not better in total time, although its propagation-only time was lower, and the requested conditional escalation was therefore not met.
- [evidence] Resubmission order is now HfAlO first, then MoS2.  HfAlO PBEsol six-case runs are `49721`–`49726` at `/public/home/hlx/zya/work/hfoal_bec_pbesol_single_step_e7deb90d_20260909/`; MoS2 five-case chi_yxx runs are `49730`–`49734` at `/public/home/hlx/zya/work/MoS2_chiyxx_multistep_20x20_e7deb90d_20260909/`.  HfAlO `49721` was RUNNING on `cu06` and logged `32 MPI x 2 OMP`, `243` k points, `1171` NAO and completed its initial SCF at the time of check.  Scheduler submission/queue state is not a scientific result.
