# 2026-09-24 unified project-memory audit

Status: partially merged; external queues retained fail-closed. Fixed ledger: `work/research-ledger`, branch `docs/research-dialogue-ledger-20260805`, starting HEAD `3b3bea5a465e39f5593e59825dd35c70d61ed9d7`. Root `.project-memory.yaml` includes the ledger configuration. No scientific job was submitted, resubmitted, cancelled, or rerun.

## Frozen input manifest

Inputs were frozen from `E:/CodexData/project-memory-state/pending/abacus-periodic-current-debug`. Fourteen Markdown deltas contain 252 typed items; three Berry identity JSON files add three records, for 255 classified inputs. Hashes below are the final read-only check before report assembly.

| Input | Bytes | Items | SHA-256 | Disposition |
|---|---:|---:|---|---|
| `20260918-010454-berry-precision-stable-phase-20260918.md` | 22298 | 57 | `6ec47be7b5bb7e39bbc667decae20d4ee268569a1fd202683ca3ebdd0430d4e7` | retain pending; old Berry artifacts/identity not independently reproducible |
| `20260918-181217-berry-phase-current-hse-smoke-boundary.md` | 19929 | 47 | `95fc550f45f5c945986a69e2570977502b1d9adffe25d28bbdfbb3d2fa44476d` | retain pending; evidence/identity gaps |
| `20260920-001205-berry-current-source-hse-third-order-validation.md` | 5430 | 13 | `202dc10bf44043bca5cda5e52da56979b6d87903df279b38b7a60eb10ab21cc9` | retain pending; source and temporary-output lineage gaps |
| `20260921-124652-occupation-threshold-and-hfo2-k1-validation-2026.md` | 18816 | 40 | `43d50adadf9e5c97992a5fb5f77c81739e31c3bdaf729619970f8d76001fe781` | first 12 carried forward, 28 classified here; queue retained for lifecycle/output verification |
| `20260921-201654-linbo3-active-mask-rerun-package.md` | 1585 | 5 | `404d989a46e2f0efd091bf6cdb8251ed18bb8e3360fb6c9d2cd2d7ab64ad81c6` | retain; scheduler terminal states not refreshed |
| `20260922-164034-prepare-dojo-input-bundle-for-systematic-rt-exam.md` | 10415 | 24 | `66bb93297a2cead1aad76a602424b1cb24982e16d09b2f40e8e9bd244617b67f` | retain; dependent RT lifecycle and source refresh remain open |
| `20260922-225434-alas-linear-tensor-raw-plots-and-preliminary-fit.md` | 2426 | 7 | `179fe854e35202e6949b7d7a462d0a9a4d177b1ade69763f4ebeefcf57b5ad82` | retain; one-sided preliminary result, no matched zero |
| `20260923-002702-submit-linbo3-pbesol-dojo-relax-scf-pyatb-workfl.md` | 1649 | 4 | `eefbbdf14a7a91a2ba77c90657c50c53b6b7d5aac99407485a2614bf98fc7f2d` | retain; workflow stage terminal states unverified |
| `20260923-010354-prepare-alp-cross-second-order-multi-field-revie.md` | 2744 | 7 | `971235280f9b7ae6e97077cdbf38b3df29cc2f035da19cfc8551e7a3b1e1415f` | retain; submitted jobs terminal states unverified |
| `20260923-124500-hfo2-final-dojo-direction-follow-up.md` | 2589 | 6 | `3672eae0cc542bd4d9d67ac90281c70542be642b39ad05caaab31e23b98d16ef` | retain; terminal states not refreshed in this audit |
| `20260923-162818-consolidate-rt-system-test-analysis-catalog.md` | 13745 | 23 | `f3dd06e5a52a46d4b860e4bd6f6302d15e7a956bd5117c4de421fd6180b6a535` | retain; mixes verified local analysis, pending scheduler state and presentation-only outputs |
| `20260923-191512-berry-phase2-matched-build-and-r3-reference.md` | 4329 | 7 | `d9f54b071b9e976995c903b8b2c939d1bdcb391e244cf83b6e7c2dbdfafd4749` | retain; local engineering facts merged, direct-reference and remote-refresh gates remain open |
| `20260924-000555-linbo3-k12-xyz-submission.md` | 1294 | 1 | `2a0407a647cfdb704b0ecf45b6d8bc676bc455620b938429c4ad26ff999ad974` | retain; current terminal state and raw provenance unverified |
| `20260924-002817-quasistatic-compensation-validation-20260924.md` | 5464 | 11 | `71efb127fdfa963d1ecd6413e0a6a36adf5ada37d45b1f7bfbbf9f7a9bf1ff80` | retain; explicit coefficient conflict requires scientific review |
| `berry-precision-order2-ao-reference-source-identity-20260918.json` | 5008 | identity | `59a05de0389880b3ed41c64907ac5297098c2f642906608c43fe1f2133eb7fe3` | retain; old dirty-tree identity conflicts with later clean source lineage |
| `berry-precision-order2-source-identity-20260918.json` | 3164 | identity | `96f698bf6e83ca028dccd20354279cf1d9e6f0aaa0f74a4071ab24a2d9187385` | retain; identity conflict |
| `berry-precision-stable-phase-source-identity-20260918.json` | 2222 | identity | `7871be96e6bc30279cd25bd91d9377f6e9abe102ce5883d030275bc1e76dd0d9` | retain; identity conflict |

All 14 Markdown deltas passed `project_memory.py validate`. The preceding 132 item classifications are unchanged from the linked prior audit table; the 123-item supplement is in [this run's item classification](2026-09-24-item-classification.md). Total 255 classifications: `new=134`, `refinement=64`, `duplicate=4`, `conflict=14`, `supersession=39`.

## SessionEnd audit queue

There are 39 marker JSON files and all remain `pending-review`. The prior 35 remain as itemized in the [2026-09-21 input manifest](2026-09-21-followup-input-manifest.json). The four new/changed records were checked:

| Marker | Marker SHA-256 | Transcript | Classification / disposition |
|---|---|---|---|
| `01a0c225-264c-7951-8844-f014a2dfa690` | `8ccb1632331db5656e3e599c1ef9b1c6dc710d798191c99052603e9e991ccf61` | readable; SHA-256 `c5a063f4d614897096d1dd558ac749582c56fb25bab5268192a970fac0612f26` | refinement; corrected mirror detail represented, but marker retained pending whole-session coverage and final hash check |
| `01a0c825-2d3a-7e52-ac77-e1bb4f83b171` | `09dffbac27b8cc0be1ab4ad3e3a33c8c38d523ac78e08e25291964038fcd5e46` | null | conflict; retain |
| `01a0c837-5a57-7823-901d-d453fdfb587f` | `7e9c9e44e296b3009105ba191e347dd0d1aca9eff5f8d9d399e4ffaf4931a022` | readable; SHA-256 `71a95a196f4f7dc876ba885b868868156c69a9083fcdd20a3bb041c64465c070` | refinement; eta/workflow learning represented, but marker retained pending whole-session coverage |
| `01a0cd4f-401e-7400-b151-f85612ebe260` | `fd02e3f96de3661fa3da426d7698ceaf6b812458a4bacb1f2625e5df0ae47d8b` | null | conflict; retain |

No marker was deleted or cleared.

## Evidence checked and durable merges

- The current berry source worktree is clean at branch `codex/berry-phase-diagnostics-phase2`, local full SHA `e261e83d10df323278b5bba1167af891e638f3c1`. The remote had returned the same full SHA earlier in this audit; a later `git ls-remote` refresh failed with `Recv failure: Connection was reset`. Runs in the exact-link note used source checkpoint `f8c788382dc35a4ffdb3c60bf22abf4948165853`; their binaries are not attributed to later commits.
- Local WSL exact-link output directories for x/y order-2/order-3 probes exist with INPUT/KPT/STRU, run logs and ABACUS outputs. The tracked source design note records the numerical phase and log-determinant results. This supports a bounded algorithmic counterexample, not production precision.
- The read-only coefficient re-audit is `analysis/quasistatic-defect-theory/shg-coefficient-reaudit-20260924.md` (4068 bytes, SHA-256 `e608aba7018a07776b0062393d1ec4b59c7800f34c4474b1c79583e5a36646ad`). It identifies a conflict with the earlier endpoint-average coefficient note and its matching unit-test expectation. The file is in the dirty project worktree; no source correction, rebuild, or material run was made. The ledger records the conflict as open, not as a settled replacement formula.
- Corrected off-grid mirror figures exist under `tmp/symmetry-platform-check-20260921/`: `force_mirror_residual_corrected.png` (771593 bytes, SHA-256 `0e86b048f045f0a01ff0507a805a4e537a13f0a7f5b78d6c4a5c0330b2801aed`) and `force_platform_overlay_corrected.png` (432750 bytes, SHA-256 `54fcf9a39241b0fd78df73a11b420ad0a32d098a9522511fa6f728b7ca0149d`). Visual inspection confirms the corrected plotting output; it adds no new material acceptance metric.
- `tools/rt_field_builder.py` confirms `warm_k = gap/(2*hbar*sqrt(log(1/eta)))`, scans candidate `k,c`, and enforces `lambda_max <= eta`. This is the basis for the new stable learning note; no universal physical guarantee is inferred.
- The systematic catalog JSON is 30058 bytes, SHA-256 `f97142f8c6015f4ce6477ad818e16b59528958e4d6b551971e71934fabd13307`; its consolidation validation is 994 bytes, SHA-256 `c3a13481d9630b6b313af6090d2f3b5489adcea35e0fbf643b8c6768a7f19ca4`. The duplicate-removal receipt is 72994 bytes, SHA-256 `15db1c059f1de3359db28bdd69d00a0bb6a22c9e8871636910f548d65d57db1b`; it records 184 source copies still present. No deletion was attempted.
- Read-only SSH to host 125 on port 22 timed out (exit 255) during the bounded scheduler query. Local receipts and prior queue snapshots do not establish current terminal state; no scheduler-dependent `RUNS.tsv` rows were added.

Canonical updates: `CURRENT.md`, `CLAIMS.md` (C-078), `IDEAS.md` (I-050), `AUDIT_GAPS.md` (48 refined; 49–51 added), `KNOWLEDGE.md`, `VERSION_LINEAGE.md`, `TEST_FAMILIES.md` (TF-BERRY-LINK-ORDER), and `docs/learning/2026-09-24-field-selection-and-mirror-interpolation.md`. `RUNS.tsv` remains unchanged because this audit could not refresh scheduler terminal states.

## Classification and cleanup decision

All items were classified, and independently reproducible/scoped knowledge was merged. No whole delta met the archive/`merged` threshold: the files retain at least one current lifecycle, output identity, dirty-source, missing-transcript, or unresolved-science gate. Therefore no delta original was moved to `docs/research/inbox`, no external status was changed, and all 14 Markdown plus 3 JSON inputs remain pending. This is intentional fail-closed retention, not a claim that no content was merged.

Berry's three September 18 identity records remain in conflict: they describe the old `203b229b...` dirty source snapshot, while the later clean branch lineage is at `e261e83...`; several old `/tmp` artifacts are absent. The quasistatic coefficient disagreement requires human scientific judgment. These conflicts, null-transcript markers and unverified scheduler states are the current blockers to queue cleanup.

## Validation and Git handoff

The ledger check found a 14-column header and 14 fields in all 163 `RUNS.tsv` data rows; there are no duplicate run keys. `CLAIMS.md` (78 IDs), `IDEAS.md` (50 IDs) and `TEST_FAMILIES.md` (43 IDs) have no duplicate IDs. The item supplement has 123 rows and category counts `new=61`, `refinement=33`, `duplicate=4`, `conflict=6`, `supersession=19`; combined with the prior 132, counts equal all 255 frozen items. Local Markdown-link check found zero broken links, all 14 deltas validated, and `git diff --check` passed. The project source worktree was not modified by this audit; only the fixed ledger was edited.

The fixed ledger's commit, push result, exact remote SHA, and clean post-push worktree are reported in the automation handoff. If the GitHub push or full-SHA comparison fails, queues remain untouched.
