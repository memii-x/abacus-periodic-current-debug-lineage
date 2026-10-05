# 2026-10-05 逐条审计分类

冻结 delta 的序号为本轮位置；前插4条使旧条目1–77成为本轮5–81。旧正文哈希逐一相等，分类/证据/去向沿用 [9/28分类](2026-09-28-item-classification.md) 的该delta #1–77；对应映射为 current#n → prior#(n−4)。其余25份Markdown和3份Berry JSON沿用 [10/1报告](2026-10-01-unified-project-memory-audit.md) 所指的既有逐条分类链，未决项不因此变为接受。

新增64条分类：new=33, refinement=15, duplicate=0, conflict=1, supersession=15。证据等级独立于分类；supported-local仅接受所述代码/输出/局部测试事实。

| 当前条目 | 分类 | 证据处置 | 去向/ID | 核对与边界 |
|---|---|---|---|---|
| `20260924-213354-multi-occupied-static-cn-test.md#1` | supersession | supported-local | C-088 / I-053 / AG-58 | MPI Gram/root decomposition replaced by block-cyclic PZHEEVD/PZGESVD; latest source and binary hashes and retained 4/4 CTest logs match. Multi-rank launch counts recorded in source guide; no material/speed acceptance. |
| `20260924-213354-multi-occupied-static-cn-test.md#2` | supersession | supported-history | VERSION_LINEAGE | Intermediate help-only binary hashes superseded by #1; do not bind them to current binary or old material outputs. |
| `20260924-213354-multi-occupied-static-cn-test.md#3` | supersession | supported-local | C-088 / KNOWLEDGE | TSV writer and BLAS dense kernel exist; earlier root decomposition superseded by #1. Actual material-created diagnostics remain open. |
| `20260924-213354-multi-occupied-static-cn-test.md#4` | new | supported-local | C-088 / I-053 / AG-58 | Weighted polar, cadence=2 and default-off diagnostics exist; latest focused log supports kernels. Historical 5/5 counts not re-established by latest 4/4 log; no material cadence validation. |
| `20260924-213354-multi-occupied-static-cn-test.md#82` | supersession | supported-history | AG-54 / C-089 | Rebuild removes old unbuilt boundary. Baseline b19 binary was subsequently replaced; fresh-driver schema still open. |
| `20260924-213354-multi-occupied-static-cn-test.md#83` | new | supported-local | C-089 / KNOWLEDGE | Maintenance guide and bounded refactor exist; no remote-science authorization. |
| `20260924-213354-multi-occupied-static-cn-test.md#84` | new | supported-local | C-089 / AG-54 | Curvature helper extraction, four test-source hashes, 50c9 binary and retained 2/2 CTest log match. |
| `20260924-213354-multi-occupied-static-cn-test.md#85` | refinement | supported-local | VERSION_LINEAGE | Repair guide distinguishes local ancestry from behavior and remote identity; historical 747 baseline retained. |
| `20260924-213354-multi-occupied-static-cn-test.md#86` | refinement | supported-local | C-089 / AG-54 | Final source hashes and six GTests match retained log; reviewer finding is recorded testimony, not independent material proof. |
| `20260924-213354-multi-occupied-static-cn-test.md#87` | new | provisional-history | VERSION_LINEAGE | 10/1 branch/worktree/root-dirty counts are dated inventory; new candidate now exists so counts are not current. No cleanup justified. |
| `20260924-213354-multi-occupied-static-cn-test.md#88` | refinement | provisional-history | VERSION_LINEAGE | Successful old remote snapshot and failed empty-map refresh distinguished. This audit verifies only current candidate absence, main and ledger refs. |
| `20260924-213354-multi-occupied-static-cn-test.md#89` | refinement | supported-method | KNOWLEDGE / VERSION_LINEAGE | Patch equivalence differs from ancestry; ledger/source branch roles and preservation rule retained. Old 17-commit distance is dated. |
| `20260924-213354-multi-occupied-static-cn-test.md#90` | new | supported-history | I-052 / VERSION_LINEAGE | Discussion-stage minimal baseline goal precedes approved implementation; subsequent decisions supersede design-only scope. |
| `20260924-213354-multi-occupied-static-cn-test.md#91` | refinement | supported-source | KNOWLEDGE / AG-58 | wg=wk*f threshold proposal is deferred; current FixedOccupiedSet retains every positive wg and unchanged density weights. |
| `20260924-213354-multi-occupied-static-cn-test.md#92` | supersession | supported-decision | I-052 | Threshold/smearing repair explicitly deferred; no implicit inclusion in candidate. |
| `20260924-213354-multi-occupied-static-cn-test.md#93` | supersession | supported-history | VERSION_LINEAGE / I-052 | Stable-first plan not executed; official-first #95/#96 supersedes it. Preserve old main/history. |
| `20260924-213354-multi-occupied-static-cn-test.md#94` | new | provisional-history | VERSION_LINEAGE | Pinned official Git object establishes HR/EXX assembly; PR merge/date/release and online then-tip remain historical report, not refreshed upstream facts. |
| `20260924-213354-multi-occupied-static-cn-test.md#95` | supersession | supported-decision | I-052 | Official-first design replaces stable-first plan; subsequent candidate commits establish implementation. |
| `20260924-213354-multi-occupied-static-cn-test.md#96` | new | supported-local | I-052 / VERSION_LINEAGE | Official ebc799 ancestor and isolated branch/worktree verified. Candidate absent from current GitHub refs, main untouched. |
| `20260924-213354-multi-occupied-static-cn-test.md#97` | new | supported-local | C-087 / VERSION_LINEAGE | 592ed Berry serialization port is in candidate ancestry; narrow formatter claim only. |
| `20260924-213354-multi-occupied-static-cn-test.md#98` | refinement | supported-history | I-052 | Recorded scope/authorization of local integration; old active-goal wording superseded by bounded local-completion #137 and new dirty slice. |
| `20260924-213354-multi-occupied-static-cn-test.md#99` | new | supported-local | C-087 / VERSION_LINEAGE | 70e924 accepted density-frame/snapshot code retained. Historical build identities kept separate from latest binary. |
| `20260924-213354-multi-occupied-static-cn-test.md#100` | supersession | supported-history | VERSION_LINEAGE / C-087 | Missing common-frame mixer became implemented at cc346 (#107); remaining accepted-frame limits preserved. |
| `20260924-213354-multi-occupied-static-cn-test.md#101` | new | supported-history | VERSION_LINEAGE / AG-57 | 3a661 mixer regressions in ancestry; OpenMP-off libgomp link failure retained; later builds supersede live handle. |
| `20260924-213354-multi-occupied-static-cn-test.md#102` | new | supported-history | VERSION_LINEAGE | Independent build/dependency receipt retained in source guide; overwritten historical executable cannot be rehashed now. |
| `20260924-213354-multi-occupied-static-cn-test.md#103` | new | supported-local | C-087 / VERSION_LINEAGE | a13bc phase helper exists in ancestry; no-caller state superseded by #107. |
| `20260924-213354-multi-occupied-static-cn-test.md#104` | new | supported-history | VERSION_LINEAGE | Initial non-HSE build receipt is historical; current tests do not re-prove old three-target invocation or embedded Git. |
| `20260924-213354-multi-occupied-static-cn-test.md#105` | refinement | supported-source | KNOWLEDGE / C-087 | Pinned official uses endpoint-average A_prop and cached already-folded H/S; operator HR assembly alone does not align old chronological phase. |
| `20260924-213354-multi-occupied-static-cn-test.md#106` | refinement | supported-source | KNOWLEDGE / C-087 | Official diagonal normalization/all-band path contrasted with explicitly implemented opt-in candidate; no material-error inference. |
| `20260924-213354-multi-occupied-static-cn-test.md#107` | new | supported-local | C-087 / VERSION_LINEAGE | cc346 production common-frame mixing exists; retained HSE smokes support local CPU call path. |
| `20260924-213354-multi-occupied-static-cn-test.md#108` | supersession | supported-history | VERSION_LINEAGE / AG-57 | Reader/endpoints/packing/sewing subsequently implemented; restart/GPU/physical accuracy limits remain open. |
| `20260924-213354-multi-occupied-static-cn-test.md#109` | new | supported-local | C-087 / VERSION_LINEAGE | 04ffe deep per-spin chronological HR/SR capture exists; true acceptance distinguished from force-save. |
| `20260924-213354-multi-occupied-static-cn-test.md#110` | supersession | supported-history | VERSION_LINEAGE | 50a720 provides reader/storage adapter; stage-versus-physical-endpoint warning retained. |
| `20260924-213354-multi-occupied-static-cn-test.md#111` | new | supported-local | C-087 / VERSION_LINEAGE | 50a720 common-phase reader is in ancestry; complete helper interface is code evidence, no all-backend material acceptance. |
| `20260924-213354-multi-occupied-static-cn-test.md#112` | supersession | supported-history | VERSION_LINEAGE / AG-57 | Temporary crossing guard superseded by coupled sewing #134, while unsupported-path guards and physical limits remain. |
| `20260924-213354-multi-occupied-static-cn-test.md#113` | new | supported-local | C-087 / VERSION_LINEAGE | d034 gathered-array lifetime fix retained; single-rank BLACS does not establish every MPI grid. |
| `20260924-213354-multi-occupied-static-cn-test.md#114` | refinement | supported-method | KNOWLEDGE / AG-57 | k-only sewing insufficiency resolved by source-q/ket connection contract and #130-135; complete time-discrete gauge invariance still missing. |
| `20260924-213354-multi-occupied-static-cn-test.md#115` | new | supported-local | RUNS / C-087 | Four retained local runs checked; failed np2 LAPACK followed by fresh scalapack_gvx retry. np1 has FINISH logs but no explicit exit marker. |
| `20260924-213354-multi-occupied-static-cn-test.md#116` | refinement | supported-local | AG-57 | Short HSE runtime supports only inspected call path; many implementation gates later superseded, science/GPU/restart still open. |
| `20260924-213354-multi-occupied-static-cn-test.md#117` | supersession | supported-history | VERSION_LINEAGE / C-088 | Dense helper staged/no-caller status superseded by 267f/71f/f466 and latest weighted code. |
| `20260924-213354-multi-occupied-static-cn-test.md#118` | new | supported-local | VERSION_LINEAGE / C-088 | 267f/2c171 kernels in ancestry. Fixture mistakes and test-only MPI exit option preserved; old root gather superseded by #1. |
| `20260924-213354-multi-occupied-static-cn-test.md#119` | new | supported-local | C-087 / VERSION_LINEAGE | 71f option/fixed weights present; all-band-enabled stage is historical, later f466 packs RHS. No threshold change. |
| `20260924-213354-multi-occupied-static-cn-test.md#120` | new | supported-local | RUNS / C-087 | Four 71f on/off logs, inputs, current and exit markers verified; engineering-only, no timestep/science acceptance. |
| `20260924-213354-multi-occupied-static-cn-test.md#121` | supersession | supported-history | VERSION_LINEAGE | Uncommitted selected propagation stage resolved by f466 #122. |
| `20260924-213354-multi-occupied-static-cn-test.md#122` | new | supported-local | C-087 / VERSION_LINEAGE | f466 selected propagation code retained; latest six entrance GTests support exclusion/endpoint contracts. |
| `20260924-213354-multi-occupied-static-cn-test.md#123` | refinement | supported-local | RUNS / C-087 | Four f466 runs verified; four current hashes equal paired 71f output hashes only for these short cases. |
| `20260924-213354-multi-occupied-static-cn-test.md#124` | refinement | supported-history | KNOWLEDGE / AG-57 | Endpoint consumer/provider distinction drives #125-128; old double-only endpoint bridge not generalized. |
| `20260924-213354-multi-occupied-static-cn-test.md#125` | new | supported-local | C-087 / VERSION_LINEAGE | 51c6 explicit endpoint interface retained and latest entrance tests pass; nullptr provider stage superseded later. |
| `20260924-213354-multi-occupied-static-cn-test.md#126` | new | supported-local | C-087 / VERSION_LINEAGE | 8b54 arrival provider retained; ground/arrival/file alias contract explicit; old solver remains description superseded by d892. |
| `20260924-213354-multi-occupied-static-cn-test.md#127` | supersession | supported-history | VERSION_LINEAGE | Uncommitted wiring state replaced by d892 #128; no live build obligation remains. |
| `20260924-213354-multi-occupied-static-cn-test.md#128` | new | supported-local | RUNS / C-087 | d892 wiring in ancestry; four endpoint-working runs verified by inputs, hashes, SCF/current counts and exits. |
| `20260924-213354-multi-occupied-static-cn-test.md#129` | new | supported-local | C-087 / VERSION_LINEAGE | 937 owned-topology phase coverage retained; temporary crossing guard superseded only for supported path. |
| `20260924-213354-multi-occupied-static-cn-test.md#130` | new | supported-method | KNOWLEDGE / VERSION_LINEAGE | 61ed image/connection algebra tests retained; explicit source A and old E conditions preserve time layers. |
| `20260924-213354-multi-occupied-static-cn-test.md#131` | new | supported-local | C-087 / VERSION_LINEAGE | 9784 owned history image transport retained; bad overflow fixture corrected, production caller followed in 36bb. |
| `20260924-213354-multi-occupied-static-cn-test.md#132` | new | supported-local | C-087 / VERSION_LINEAGE | 87fde explicit C/conj-first DMK transforms retained; source-q and no-writeback contracts inspected. |
| `20260924-213354-multi-occupied-static-cn-test.md#133` | conflict | supported-negative-result | RUNS / C-087 / AG-57 | Two crossing-001 runs exit0 with no sewing marker; do not accept coordinate wrapping as integration coverage. Later 002 fixes metadata. |
| `20260924-213354-multi-occupied-static-cn-test.md#134` | supersession | supported-local | RUNS / C-087 | 36bb metadata/transaction fix and both 002 runs verified; accepted_step4 marker is in console. Physical invariance remains open. |
| `20260924-213354-multi-occupied-static-cn-test.md#135` | refinement | supported-local | RUNS / KNOWLEDGE / AG-57 | e08ea/157d tests and two-k HSE run retained; console accepted_step4/nks2 and finite current checked, no full F/P proof. |
| `20260924-213354-multi-occupied-static-cn-test.md#136` | refinement | supported-source | AG-57 / I-052 | Restart remains unsupported for missing accepted HR/SR/E/FixedOccupiedSet; implementation expansion was excluded. |
| `20260924-213354-multi-occupied-static-cn-test.md#137` | refinement | supported-local | C-087 / I-052 / VERSION_LINEAGE | 2cf local original-scope completion not scientific release; candidate now dirty and binary hashes newer. Generic IO failure retained. |
| `20260924-213354-multi-occupied-static-cn-test.md#138` | new | supported-local | KNOWLEDGE / VERSION_LINEAGE | ca5f physical-time erf implementation and canonical/alias parser code retained; old migration binary hashes historical, no new material run. |
| `20260924-213354-multi-occupied-static-cn-test.md#139` | new | supported-method | docs/learning/03-occupied-subspace / I-053 | Weighted Procrustes formula derived under SPD S/full rank/positive fixed F; current implementation now exists. External paper attribution not adopted without independent source check. |
| `20260924-213354-multi-occupied-static-cn-test.md#140` | new | provisional-open | AG-58 / I-053 | Disposable NumPy numerical claims have no retained standalone artifact and current marker points only to a short 10/3 continuation; preserve exact record hash, do not certify quoted numbers. |
| `20260924-213354-multi-occupied-static-cn-test.md#141` | new | provisional-open | AG-58 / I-053 | Disposable MKL timing excludes Gram/application/MPI/SCF; transcript containing exact command is not located by current marker. No C++ or end-to-end speed claim accepted. |

## SessionEnd 覆盖

| marker ID | 分类 | 证据与去向 | 清理决定 |
|---|---|---|---|
| 01a004fc-81fc-7e43-83e5-e6e208d0326c | refinement | 当前marker只指10/3短续段（1个final），不能覆盖跨日期主session、旧公式冲突或10/4 stdin证据；AG-49/58及本报告 | 保留 |
| 01a0e648-54f8-7ba3-a90e-38dafb95e851 | refinement | transcript现有54个final，末尾仍为9/30展示/打包；新增ended_at不证明atlas的未决科学/资源覆盖完成，沿AG-55/56和旧分类 | 保留 |
| 01a0f3cc-4317-7350-9767-afc3bdc0a49d | duplicate | 独立核对own session ID、两user消息（规则+10/1自动化）、一次任务/一次final；其报告、4份归档、发布SHA及清理均已入账。final之后只有计量/complete/settings事件，无新工作 | 发布和哈希复核后可清理 |
| 01a0f7e1-956c-7e03-9f4e-d609f493b385 | new | transcript_path=null，无法核定独立会话覆盖 | 保留 |
| 01a1025b-c350-74d0-9084-02a066e6456c | new | transcript_path=null，无法核定独立会话覆盖 | 保留 |
| 01a10793-6f98-7491-9376-65238b914db5 | new | transcript_path=null，无法核定独立会话覆盖 | 保留 |

其余45个marker文件/hash未变，逐ID沿用10/1 manifest及报告的coverage-open处置。本轮只为唯一明确完整覆盖的审计自身session提供清理证据；不因delta更新删除其他marker。原marker对象和相关transcript哈希保存在 [证据清单](2026-10-05-artifact-evidence.json)。
