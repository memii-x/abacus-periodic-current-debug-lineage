---
id: 20260905-222617-multi-computer-git-workflow
project: abacus-periodic-current-debug
created_at: '2026-09-05T22:26:17+08:00'
base_ledger_commit: f6746c22cbfcfaa9a6b6d255c585963d911ba1c6
status: merged
source_session: unrecorded
title: multi computer git workflow
---
# Multi-computer Git workflow

- [repro] Created private `https://github.com/memii-x/abacus-research-workspace` and initialized the project root as its Git working tree. Initial scope is seven entry/configuration files; `workspace-lock.json` pins existing source and ledger separately. Bootstrap existing-checkout verification and staged whitespace checks passed; fresh download path and secondary-PC installation remain untested.
- [decision] Secondary PC reported as i5-14600K / 16 GB, WSL unconfirmed, ABACUS absent. Proposed (not applied) WSL2 cap: 6 logical CPUs, 8 GB RAM, 2 GB swap; build parallelism 2, initial authorized small workload one MPI rank with threaded libraries at 1. Evidence: `studies/multi-computer/README.md`.
- [handoff] Historical studies/analysis/inputs/results and external pending memory are not imported. New-PC ledger memory configuration still requires a local state path. No scientific runs or remote machine configuration performed.

- [decision] Cross-computer development uses GitHub HTTPS; calculation outputs and restart files remain outside Git, with hashes and provenance recorded in submission notes. Basis: `work/abacus-periodic-current-debug-lineage/docs/developers_guide/multi-computer-workflow.md`.
- [repro] Current source and workflow documentation were committed and pushed as `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e` on `feature/rt-field-symmetry-response-pbe`. Evidence: GitHub remote push output and clean worktree.
- [handoff] SSH is unavailable in the current environment; use HTTPS authentication with a personal access token. Blocker: no SSH transport configured.
