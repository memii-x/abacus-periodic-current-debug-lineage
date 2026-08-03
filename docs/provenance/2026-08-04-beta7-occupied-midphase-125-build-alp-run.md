# beta7 occupied-midphase: 125 build and AlP 0.02 fs Run

## Formal source identity

- Repository: `memii-x/abacus-periodic-current-debug-lineage`
- Branch: `codex/beta7-occupied-propagation-midphase-20260804`
- Compiled source commit:
  `d10ab1b708e649858fde2a345eccbee63783e025`
- The GitHub remote branch was verified to contain that exact commit before
  compilation.
- 125 source directory:
  `/public/home/hlx/zya/opt/abacus-patched/beta7-occupied-midphase-d10ab1b-20260804/source`
- The source directory reported the expected commit and a clean worktree.

This provenance-only commit was created after compilation. It does not change
the source files used by the binary below.

## 125 compilation

The first scheduler build attempt was Slurm Job `47954`. It remained
`PENDING (Priority)` and was cancelled. In accordance with the project's
documented 125/235 compilation exception, the same build script was then run
on the 125 login node. No scientific calculation was run outside Slurm.

Relevant configuration:

- Release build;
- CMake 3.29.2;
- IntelLLVM 2022.1.0;
- Intel MPI 2021.6.0;
- Intel MKL 2022.1.0;
- ELPA 2021.11.002;
- Libxc 6.2.2;
- LibRI enabled;
- OpenMP enabled;
- cereal 1.3.2 headers exposed through a build-local CMake interface target.

Formal binary:

`/public/home/hlx/zya/opt/abacus-patched/beta7-occupied-midphase-d10ab1b-20260804/bin/abacus_beta7_occupied_midphase_d10ab1b_125`

- Reported version: `v3.11.0-beta7`
- SHA-256:
  `a2acb4d4b19235ac91f3fd98b844057a5c408f6a2919248f63221a9b65590783`
- `ldd` reported no missing dynamic libraries.

RT Studio Runtime ID:

`slurm_125_abacus_beta7_occupied_midphase_d10ab1b_20260804`

## AlP single-step 0.02 fs Job

- Scientific Project: `AlP_single_step_Lowdin_dt`
- Job: `alp_occMid_d10_dt0020_50fs`
- Source Job cloned without changing its scientific files:
  `alp_single_distFullL_n32_fixedocc_dt0020_50fs_v2`
- Profile: `slurm_125`
- Parallel layout: 32 MPI ranks x 2 OpenMP threads
- `td_dt`: 0.02 fs
- Electronic steps: 2500
- Physical horizon: 50 fs
- Field schedule: one error-function step
- k mesh: 8 x 8 x 8
- `scf_thr`: `1e-8`

Formal file SHA-256 values:

- INPUT: `c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb`
- STRU: `10b445a33d9be4b18155fb179a6d587a9dd6fe6e217e2e968946141025446a57`
- KPT: `109809520b985be1c11ea431401f5420916fbd8dc4ca81bdd6cad1215336f659`
- submit script:
  `447cbb93c9c6c9acec093dd62d49033aae58f0f49cb7f42cb04e83ad0fdf8592`

Submission evidence:

- Slurm Job ID: `47955`
- Run ID:
  `alp_occMid_d10_dt0020_50fs-47955-2026-08-03T174639Z`
- Remote directory:
  `/public/home/hlx/zya/work/AlP_single_step_Lowdin_dt/alp_occMid_d10_dt0020_50fs`
- First post-submit RT Studio queue query: `PD (Priority)`.
