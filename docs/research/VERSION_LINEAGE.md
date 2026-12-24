# 科学源码谱系

## 2026-09-17核对增量

| 版本 | 完整commit/二进制 | 核验 | 边界 |
|---|---|---|---|
| HSE phase-map fallback | `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063` / `7eb01d06fd222a3d939888a4d048c0c1c5bdc9287077f33fec90bc3b7fcea57a` | 49283远端INPUT/STRU/KPT及完整结束日志只读核验 | 固定离子615步完成；缺直接Nexc标量，不覆盖TD+MD |
| Berry local optimize candidate | dirty `2693557cc789028e89132a2824ccab817d790194+changes` / local `a3e4a356ded7ac4751d885ea778e5d7c36f905f5a4003c73cea782532f68e297` | WSL build、6 tests、Si legacy/cached单MPI短A/B | 未提交/未推送；不得与125正式binary混写 |
| 125 systematic runtime | `2693557cc789028e89132a2824ccab817d790194` / `68628e3ee19b547299fdaa0a10885b303ba5269b23a33200c663634edb025526` | version/ldd、bundle远端哈希和P1执行身份已核 | 用于51469-51475、51621/51795及51933-51951；每个科学结论仍绑定各自INPUT/输出 |
| workspace layout commit | `146f38cba9ae24974a935ff7ea586931bcb472b4` | 提交时root main clean、ahead origin/main 1；后续systematic任务产生新dirty改动 | 仅本地workspace治理提交，未推送；不是ABACUS源码版本 |

## 2026-09-14核对增量

| 版本/产物 | 完整commit | 身份 | 本轮边界 |
|---|---|---|---|
| physical-time/observable基线 | `e7deb90d789d58c72a920ff0628deba1e56be7b0` | 2026-09-14经GitHub SSH443核对远端ref一致 | HfAlO正式binary仍为`2355e96c...86aee`；本轮未重编译，125 SSH22超时 |
| HSE phase-map fallback | `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063` | 2026-09-14经GitHub SSH443核对远端ref一致 | 当时终态不可达；2026-09-17终态见上表 |
| field-symmetry/TZDP源码点 | `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e` | 2026-09-14远端ref一致；本地正式源码树仍dirty | TZDP包声明使用此commit，但缺运行binary SHA；不能把dirty当前树当运行源码快照 |
| Berry Phase 2A exploratory binary | `e7deb90d...+uncommitted diagnostics` | binary SHA-256 `9d0cc3db27e0de8f0ec50498b2d8ed28de79ede99b07ce37f282eafac4356683` | 独立dirty worktree；只用于49724.143探索诊断，不是正式源码版本 |

## 2026-09-10核对增量

| 版本/产物 | 完整commit | 身份 | 本轮边界 |
|---|---|---|---|
| physical-time shifted-erf | `6459467a0b16566c67eaabd1e1a1a611f9bea214` | `codex/td-shifted-erf-physical-time`历史提交 | `td_error_t0`改为物理fs、amp为真实平台；旧c/step-t0卡不可直接复用 |
| observable-sampling正式提交 | `e7deb90d789d58c72a920ff0628deba1e56be7b0` | 本轮`git ls-remote`与origin完整SHA一致 | 125 binary SHA-256 `2355e96c449a62bc85f1e2a7d4eb4d3860da00c7f486cf4d4232de9529c86aee`；49721-26/49730-34终态open |
| field-symmetry探索候选 | `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e+dirty` | 远端branch仍在`747e9d26...`；本地11 modified+1 untracked | WFC/MPI/DMR-workspace binaries都绑定各自SHA；不得冒充`747e9d26`可复现发行版本 |
| DMR-workspace final candidate | `747e9d26...+dirty` | binary SHA-256 `192605e7ed1cad16b81d9e585134b1f6cecc6c0bb6709eb9f000c3df6be1c739` | 单MPI探索；局部restore归因通过，MoS₂ DMR严格门与多物理量范围仍open |

## 2026-09-07核对增量

| 版本/产物 | 完整commit | 身份 | 本轮边界 |
|---|---|---|---|
| field-symmetry后续基座 | `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e` | local branch `feature/rt-field-symmetry-response-pbe` | 本地HEAD；当前7个用户未提交文件，不能用commit单独复现候选binary |
| MoS₂ field-tail binary | `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e` | SHA-256 `e47f5b69c2a43d62525f8347aa48f6fafdb7f46ded69cca3802df75a2a53d689` | receipts记录运行时source clean并核对远程SHA；本轮未重编译 |
| HfO₂ force A/B candidate | `747e9d26...+dirty` | SHA-256 `5f472ead8d0f4373698bf9234d59a0784f962c6c60f8e73aa361d8c21f4f7501` | 指定短跑产物；后续guard binary不得替代该运行身份 |
| canonical monomial candidate | `747e9d26...+dirty` | SHA-256 `5365108e2915b567576bff15c6ebe65dc551a3c11e2dcb2208d46285e47f1f7c` | 已冻结并用于full/reduced HfO₂短A/B；不是正式源码版本 |
| WS₂ local relax/SCF binary | `de6c49fe1fde02409c638f8415f19f41120f4a7f` | SHA-256 `31a6d842110da013198e5c863b87686bb6591c382f8eba199c049a6138c76595` | 用于本地relax和primitive SCF；后续49451改用da491 runtime |

## 2026-09-03核对增量

GitHub SSH22 banner超时后，443核验以下完整refs；并未修改远端源码分支。本轮中央账本与源码共享Git对象库，但只提交账本分支。

| 版本 | 完整commit | 远端分支 | 本轮边界 |
|---|---|---|---|
| active-mask无projection | `5e619d3a76041ad3fd6bcfc5b32150ca41f07843` | `review/td-active-mask-no-projection-20260831` | SHA匹配，独立worktree clean，ZIP SHA AA8E27E5A1554172BABEDFFD83010FCB240A038006D4BA42409E0D7B3090EF84；现存norm/upsi 11+4通过；治理警告保留 |
| HSE common-P0与left EXX | `d742e1ca8a96c79951a69d8af4ede1631d2b250e` | `fix/td-hse-common-density-frame-projection-20260901` | SHA匹配，源码可查；固定离子科学验收open |
| HSE phase-map fallback | `db1e8ef4d6b8fb63d6d472676e0a58dcdf066063` | `fix/td-hse-phase-map-fallback-20260902` | SHA匹配、包含d742；49283 runtime binary实测7eb01d06fd222a3d939888a4d048c0c1c5bdc9287077f33fec90bc3b7fcea57a |
| field-symmetry审查 | `c7606336cbac84f9ab50c2f25efea797dfa4a2dd` | `feature/rt-field-symmetry-response-pbe` | SHA匹配；当前测试还含未提交改动，不能按此SHA单独复原final14 binary；保持探索性 |
| projection/postprocessor | `cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4` | `feature/td-projection-active-mask-20260822` | SHA匹配；不是新增科学运行版本 |

HSE d742的两个已存binary本轮分别实测：无LibXC的`fff5b5ace3853375f9e853592a4533277cc3922c867d8f9db787bf39d5918653`（49171初始化失败）；LibXC重建`89b56b375580c69e25408abf082bb4c8843908958d2afaa8980f75e7d5a95ab1`（49263后取消）。不得只凭commit和模块环境认为二者等价。构建环境报告仍按各任务provenance，不在本轮重建。

Berry15 `971b1eb85010d9693516d693cba5d00b16bd3767`/binary `7ae2d436c0017652c8e364257212520188286f67cf5a5129fab1164df150ae8e`用于49191，来自提交记录；本轮尚未闭合其当前GitHub可达ref及全部独立构建链，保留对应delta。四对话知识库和field文档是工作区研究资产，不冒充随上述源码提交的设计文档。

## 既有版本记录

本表的新增 beta7 stable 相关“远端”在 2026-08-25 通过 GitHub SSH 443 `git ls-remote` 实时核对；TD projection run commit 在 2026-08-28 通过 GitHub SSH 443 fetch/ancestry 实时核对。旧条目保留其原核验边界。未列出的短 SHA 不应据此推断为正式版本。

| 版本 | 父线/用途 | 完整 commit | GitHub 分支 | 正式使用边界 |
|---|---|---|---|---|
| current1 operator ledger | current1 分项诊断 | `69251a36be34de0674046bc5047a46d7b3eb345d` | `codex/current1-operator-ledger-f086-20260726` | WSL 大步长母版 |
| baseline full-band Löwdin | f086 基线 | `2cab0f7cff3ea80300a9e5629fde7407318bfc83` | 被后续 verify-frequency 分支包含 | B-20260727 正式结果 |
| legacy Löwdin verify100 | 基线后性能改造 | `7b99985c083f657d0b98d881084504bb9d59599a` | `codex/current1-legacy-lowdin-verify-frequency-f086-20260728` | WSL 大步长；125 r5 后取消 |
| Endpoint-A Löwdin verify100 | Endpoint-A + Löwdin | `28d013be6c9fc552b48fce0a91e6e32e92300403` | `codex/current1-lowdin-verify-frequency-f086-20260728` | WSL 大步长 |
| distributed full-band Löwdin | f086 分布式带矩阵 | `1fa1a703439bec7d8dfc6a9a36fdc594abcf6717` | `codex/current1-legacy-distributed-lowdin-f086-20260730` | HHG、AlP dt/nbands 正式 Runs |
| beta7 integrated | beta7 + current1/Löwdin/HFX | `270d5fb9425c78d3e6f477c2f6041f9cf557ceec` | `codex/beta7-current1-distributed-lowdin-hfx-20260730` | smoke；不产生新 HSE 科学结论 |
| Endpoint-A-only | 单变量传播时间层控制 | `4c8143f02a2789c93223e6516b3ad8e3ca8a4fb0` | `codex/current1-endpoint-a-only-f086-20260731` | Runs 47736/47737 |
| occupied propagation | 只传播活动占据列 | `5a96e82ee1505832898576d1ff0b873c9f4c37be` | `codex/beta7-occupied-propagation-20260804` | 代码/测试资产 |
| exact sHG midpoint phase | bare HR/SR + midpoint A | `b925a3b369359a8388b2f09a0a621b9e48b817cd` | `codex/beta7-shg-midpoint-phase-20260804` | 集成前组件 |
| occupied-midphase integration | occupied + exact midpoint | `655a76487921ba76e13d5070f651abf352a92dab` | `codex/beta7-occupied-propagation-midphase-20260804` | Run 47955 使用其早期科学 commit `d10ab1b708e649858fde2a345eccbee63783e025` |
| endpoint-H/S | 端点物理量时间层修复 | `da4918481ee7ad1589ebe644eae74318974eff5c` | `codex/beta7-occupied-midphase-endpoint-hs-20260804` | Runs 47995/48050 |
| midpoint observable control | current1 DMR 中点相位 | `71b6606ab466c5ddf7f5c20badca85321d6f6fd9` | `codex/beta7-current1-midpoint-observable-ab-20260804` | 独立对照，未并入 endpoint-H/S |
| distributed Lowdin metric capture | PZHEEVD前真实metric诊断 | `41d110bfe4e430e7e8c87df514cd71b2bf584a8d` | `diagnostic/lowdin-metric-capture-20260811` | 探索性 capture/replay；不直接产生科学结论 |
| full norm input capture | `norm_psi`完整输入与descriptor诊断 | `cd658254007dd9277d01b1b5d021ec190cdf6451` | `diagnostic/full-norm-input-capture-20260812` | 探索性；binary `bb3783...350601` |
| dual-precision restart | 同一内存态输出8位与max_digits10两分支 | `439aaccc15e996841a8a93c661ff5c80fc3823e9` | `feature/tddft-dual-precision-restart` | smoke与48368/48371/48372长时A/B完成；只改善横向噪声；binary `4ce004...9715a` |
| beta7 occupation threshold | 绝缘体 active-band 单一阈值，默认 `1e-3` | `f48b69bc8f25457a08cb8a39a6709dcf4eee5700` | `feature/beta7-occupation-threshold-20260813` | 组件分支；2026-08-25远端SHA已核对 |
| beta7 Lowdin global workspace | 三个 PZHEEVD workspace communicator max | `1d8c765fb70643e54075593e0bd76caac83da529` | `fix/beta7-lowdin-global-workspace-20260813` | 组件分支；4×8/N=35回归通过；不单独解释OOM |
| beta7 generated-A arrival layer | 生成场积分到达区间与 endpoint A | `3c458d7bfb29c0c3d68753c7b407a3a5749cad5d` | `fix/beta7-field-time-layer-20260813` | 组件分支；未实现 hard-event 双侧 H cache |
| beta7 diagnostics cleanup | 删除实验 current/metric/Lowdin 额外输出 | `f1f899e60cbb5bc1a9527d6dc562494a80171108` | `cleanup/beta7-remove-extra-diagnostics-20260813` | 组件分支；2026-08-25远端SHA已核对 |
| beta7 insulator stable run baseline | occupied-only + exact midpoint sHG + endpoint H/S + threshold/workspace/A layer/cleanup | `d862dd86693234f7e3bbf51e2961cbaa44702fb3` | `integration/beta7-insulator-stable-20260813` | 125 Job 48419及力审计基线；binary `96373b...22f9e`；远端分支现已前进到直接子提交 `8c887b6f...` |
| beta7 no-A-time-layer control | 只回退 generated-A endpoint 改动 | `5c90d5047f0409447c09382cc6dafb2a75f675e5` | `experiment/beta7-insulator-no-a-time-layer-20260813` | 本地同场 A/B 控制；binary `3d5bba...f4362` |
| TD projection active-mask run commit | Berry高精度父提交后增加投影输出与inactive-band mask | `de6c49fe1fde02409c638f8415f19f41120f4a7f` | `feature/td-projection-active-mask-20260822` | Jobs 48784–48790；binary `4d8f58...166bd9f`；2026-08-28核对该commit是远端tip `cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4`的祖先，服务器源码HEAD一致且clean |

2026-08-25 审计时 GitHub 标准 SSH 22 端口仍在 VPN fake-IP banner 阶段超时；显式使用项目 GitHub identity 的官方 SSH 443 端口后认证成功。该结果只证明 443 通道可用，不改变表内各科学版本原有的核验日期和边界。

正式科学版本仍须同时记录二进制 SHA-256、编译环境和 INPUT SHA-256；Git commit 单独不足以定义一个 Run。

2026-08-31 只读复核：GitHub标准SSH22可用；endpoint-H/S分支完整tip仍为 `da4918481ee7ad1589ebe644eae74318974eff5c`，projection分支tip仍为 `cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4`，本地ancestry再次确认包含 `de6c49fe1fde02409c638f8415f19f41120f4a7f`。125的projection source HEAD为de6c49f且clean。未重新编译。

- WS₂ 49028沿用da491 endpoint-H/S executable，实测SHA-256 `1a982cb2e1f98555cf7ea4bdc8aa22f28d934c12035261094cdac2e8d068f745`；脚本加载 `abacus/3.9.0`、64 MPI × 1 OpenMP。仅INPUT传播步数变化，不是新源码版本。
- MoS₂ 49118–49120沿用de6c49f executable，实测SHA-256 `4d8f58dee54bf3f137a8e25818657b3776c362dbfffc4ec043d0bdfb3166bd9f`；脚本加载 `abacus/3.9.0`、8 MPI × 8 OpenMP。本轮记录INPUT与状态，不作科学结果提升；编译环境沿用既有provenance。
- `.cache-f086-*` 的 `b7ddf1a1ad8fa55570458cafd4f394817fe2a92e` 仅作为待保护历史对象记录，未核实GitHub正式ref覆盖，不能升级为正式科学版本。


## 历史补审的目录/二进制分离

2026-08-31：GitHub stable tip仍为完整SHA `8c887b6f6e1185201b7d5c0e4eaab66683a6910b`，确认包含运行基线 `d862dd86693234f7e3bbf51e2961cbaa44702fb3`。stable executable SHA-256仍为 `96373b8455ac0e0855219b5d53c862f40ccb697103d3fe4e288a55b209e22f9e`。

但125的旧stable目录source已是clean `c94d250cc3a18754a6a60bbfcc5003b09a8f25f3`，父提交为探索性Berry精度 `971b1eb85010d9693516d693cba5d00b16bd3767`。本轮不证明c94的GitHub覆盖，也不把它作为旧stable binary的源码身份。971b verify binary SHA-256为 `7768c5673aa9ff7792b84ab9d5961a58a992c873939a4374f6eb96f64ed9451a`，仅48699烟雾完成。

HfO₂ 48743–46用独立de6正式binary，并非旧目录c94 exploratory产物；cadbc后处理文件与本地副本仅换行不同。具体路径和逐INPUT SHA见 [补审](audits/2026-08-31-history-followup-audit.md) 与manifest。

## 2026-09-21新增运行与探索谱系

- Job 51895：source `2693557cc789028e89132a2824ccab817d790194`，binary `68628e3ee19b547299fdaa0a10885b303ba5269b23a33200c663634edb025526`；固定离子HSE+sHG/TZDP 20x20运行。INPUT/KPT/STRU分别为`50808a...`/`7f7a7e...`/`503401...`，完整身份在远端`RUN_IDENTITY.txt`，不可与历史8x8混写。
- 本轮本地MoS₂ PP/dt控制使用binary-only SHA `20761c44fa1fa3c17ff581312dadc7e25b46fef167e80ed17ae01d4b7b8e3e3e`，source未嵌入；PR#7709匹配重跑使用dirty适配source `eff2a34d170025c34853e0ca57b0ba2746da0327`和binary `ec33bede009ef0b9fa1e1b2fefe07c10515acac4e89441a6613923a51116144b`，均为探索性本地运行。
- 准静态缺陷补偿原型来自`worktrees/quasistatic-defect-compensation-20260918`的dirty HEAD `747e9d26e4a3768180dc8b9a0ddb24c883d4f25e`；`.01`材料短控制使用binary `0abd38e1748f51f0523eb512380798841a2b1b48d7d482874deb60d311de4d6e`，`.02/.10`代表性控制使用`14859fad631eea652bd6ba4f36ffe325da0340c3be43995f7af713d970c3ac07`，均不构成正式版本。
- 125 systematic runtime继续绑定source `2693557cc789028e89132a2824ccab817d790194`和binary `68628e3ee19b547299fdaa0a10885b303ba5269b23a33200c663634edb025526`；53531--53533仅在RUNS中记录scheduler终态和逐INPUT身份，不把失败/未分析任务升级为科学版本。

## 2026-09-24 Berry link-order exploratory checkpoint

- Local Release PBE/sHG diagnostics OFF/ON matched build pair used runtime source checkpoint `f8c788382dc35a4ffdb3c60bf22abf4948165853`; binary SHA-256: OFF `f21566f7b56d62e59e29777de353e5a24ed286762e937069bcf3be927ee57899`, ON `991cdf3432904880a0c78e9d371c939d69bd586ddf70e1033602c475bdc42f0a`. Pair check and two-repeat one-step MoS2 PBE regression passed, but this is order-1 small-input engineering evidence, not a precision-convergence result.
- The clean local branch `codex/berry-phase-diagnostics-phase2` advanced through documentation-only commits to `e261e83d10df323278b5bba1167af891e638f3c1`; this full SHA matched the remote earlier in this audit. A later remote refresh attempt was reset, so the report records both the prior verification and refresh failure. The four-link order comparison itself used `f8c788...`; do not bind its local binaries to later commits.
- Keep this lineage exploratory. It does not certify HSE physical accuracy, k/dt convergence, `kpar_lcao>1`, moving geometry, or long-time behavior.
## 2026-09-28 Berry order-2 q-cache candidate

- `codex/berry-order2-qcache-candidate-20260927` is clean at full commit `7692afe4c286608b0fac9bf01ea40f9a9dbb859e`; a fresh GitHub `ls-remote` returned the same full SHA. This records candidate source lineage only.
- Temporary q-cache evidence includes 600-item matrix-equivalence PASS and small-case layout timings. Do not infer net cache acceleration or physical P/J accuracy; same-layout cached/no-cache end-to-end timing and resolvable-signal P/J gates remain open (I-051/AG-50).
- LiNbO₃ jobs 53756–53758 use this source and binary `3f9469c9d51d3edfc9e50188d174195d1a1a302119e5c654c874ab37ce2543a0`. Local run identities and input hashes match; `ABACUS_RUN_EXIT code=0`, 436 current rows/88 force frames, and every `running_md.log` reports `BERRY_LINK_ORDER active=2`. This verifies these executions and activation, not order-2 accuracy or nonlinear scientific acceptance (C-082).


## Official-first候选与维护谱系

本轮核对时间为10/5；完整本地提交链、当前dirty清单及GitHubref结果在[artifact evidence](audits/2026-10-05-artifact-evidence.json)。候选由official `ebc79913134f314888b44c78e27edcac4555b5b4`建立，本地27提交至`ca5f80908b05fcd681ebf44d73d58a96f4b36f1c`；同名remote ref不存在，main仍`70f5df450f2ad2620ebc8689d22c1526264de870`。本审计只发布账本，未发布候选或晋升main。

| 子线 | 关键提交/证据 | 当前解释 |
|---|---|---|
| 序列化与common EXX | 592ed662 → a13bc086 → 3a6610e → 70e92492 → cc346c90 | Berry输出精度、explicit源密度和deep accepted snapshot、生产common-frame mixer；沿用official complete HR，不重复旧EXX augmentation |
| chronological H/S | 04ffe2bb → 50a7205 → d034512f | deep全自旋历史、common A_prop reader、gather数组生命周期；4条初始smoke与np2 retry在RUNS |
| occupied-only opt-in | 267f0c83 → 2c171119 → 71f47177 → f466f498 | dense/原root adapter、固定权重和selected RHS；71f与f466分别4条on/off输出，禁止重绑新binary |
| arrival端点 | 51c6cc95 → 8b54b461 → d8928015 → 937ac898 | separate endpoint pair、arrival provider、solver接入、owned历史key覆盖；此前nullptr/old-interval状态是历史 |
| 原子换像 | 61edda8b → 9784fad2 → 87fdeafe → 36bb1dd0 → e08ea9e2/157d50cd | ket连接/源q合同，coupled before_scf transaction与MDCell精确位移；保留crossing001漏调用和002/双k成功的不同证据等级 |
| 本地原范围收尾与erf | 2cf75265 → ca5f8090 | 本地工程收尾；随后获准canonical physical-time erf迁入，不包含旧c-input或threshold修复；不是正式科学发布 |
| 最新dirty追加 | ca5f上24个tracked改动；adapter SHA`89774f7c90fac0356264dbe3db46747fd81944d1e435068a6b59120f47d7c418` | weighted polar、cadence=2、TSV和全分布式小矩阵；取代旧root LAPACK adapter。当前basic/HSE binary SHA为`d42348ce7750e72d813bec1ccbc902f7bf318eadd61108a9d2f3ee87c816e8d9` / `889aca5e785b33a80dad9ed5f20e943d9c73c529f0ca12436a103f401a6921ba`，无材料运行 |
| 补偿维护（另一工作树） | dirty747；curvature helper及binary`50c9ed30bd69515ea2ca1efed8cb6b070b54d254ffffc1a7abed57292e64ed36` | 已补构建与2/2局部测试，未迁入official候选。AG-49/54科学与driver门仍open |

详尽source/设计正文继续保持候选原位置；项目整合页为导航，逐次过程和失败在其既有阶段回执。10/1旧31 branches/20 worktrees、remote snapshot与patch-equivalence盘点是历史，不用其数量描述现在。Stable-first计划已被official-first取代；保留旧main与科学运行source/binary/input身份，不做reset/强推/整支盲合。

## 当前发布与实验子群边界

2026-10-08只读核对：main=`78b23de9a094ed51452ffdfe8eb376f93bf59d05`，develop=`c899c7919e6f1a4e4c47250ed220ee72aef8db5e`，两处工作树clean、GitHub完整SHA一致。main正常保留旧历史，经96a41ec、2c543c、d9f6fc、f617至78b；develop为main后继实验支线，默认关闭子群。10/5未发布/dirty叙述是旧阶段，不描述今天。

96a41ec最初缺Berry endpoint-A项；当前main的TD caller传入`A_state_ha()`，overlap按translation×lat0构造endpoint场相位。本轮只查代码，非零A协变/单位/P/J材料验收仍open。完整变更和负结果入口为项目根 `analysis/berry-integration-review-20261006/REPORT.md`、`analysis/symmetry-main-integration-20261007/README.md` 与 `analysis/mos2-unitary-short-audit-20261008/README.md`，逐项映射见本轮分类表。

HSE-enabled c899完整构建/CLI只证明构建：binary `30f28215598df9e6c9c3f2ac3a56e8e099aa23836770dfadeda9644960ea7365`，没有HSE SCF/RT接受。局部32步全/子群、重复与零场证据不认证长时精度或普遍加速；Gaussian strict occupation失败、Fourier方向反例和quarterturn fixture纠正保留原报告。main78b本地DZP replay exit0，指标未分析；不与49120身份混写。

## 当前 main、完整子群与补偿隔离分支

2026-10-12只读 GitHub refs 核对：main `06e679f01ca1727939663c2da08d580c960c60b4` 与 `worktrees/berry-integration-20261006` clean checkout相同，取代此前main78b的当前读法。原78b/c899运行、binary身份不改写；新main来源是接线/测试入账，不能倒填旧实验源码。

完整子群：`codex/develop-full-field-subgroup-20261008` / `worktrees/develop-full-field-subgroup-20261008`，HEAD `3f99cfc723c6f589cd1078ad6937b9b0aa417c8a` 与GitHub完整ref一致；tracked clean，原data/tmp untracked保持。阶段实现从planner/finite-A snapshot/fixed-frame到物理消费者及只读grid诊断，原记录的uncommitted/unpushed是当时阶段，详细逐条后继见[分类](audits/2026-10-12-item-classification.md)。当前application SHA `6a7ecbb13820e96a14a073ec590fb58232ba0aa0f126dd4c5faf69dd563b3862` 实查匹配；Si本地运行INPUT与binary hash见RUNS及原run-hashes。默认/一般生产精度未授予。

补偿：`codex/develop-compensation-coupled-20261009` / 同名worktree，HEAD `36741edbfcc52b840d6bb2b8e70b7a2e3635c369`；本轮GitHub没有同名ref，不宣称发布。四个Hartree probe源码/测试文件dirty，由其他任务持有。已链接H诊断binary `ba36ae982c9211805216b42b4e8d85c5a6fb99eded7fd0c8fa258174a3a6b764` 实查匹配，但构建来自98b2阶段，不能归因给当前dirty Hartree probe。最新native29+1skip/MPI每rank29 non-death日志存在，未重跑；新provider/误差界/生产caller均open。旧747补偿树/AG49/54仍保留独立谱系。

共享导航发布 `1f717b247e113c52d466db53b857582de1d3fe2a` 仅含学习索引与同步报告；项目studies正文仍为本地存放。本次修arg排版和更新受影响索引，不把导航等同科学认证。

## 当前完整子群、阈值与upstream候选（2026-10-15核验）

- private main仍 `06e679f01ca1727939663c2da08d580c960c60b4`，main checkout clean，remote同SHA。
- `codex/develop-full-field-subgroup-20261008` 已到 `9c8f7a5419dfca8d1dcf1eb1a3019a9da19ac791`，tracked clean；开发链含d7a13 recommender、864595 timers、05f669 product hoist、92f270 snapshots、df786 raw-force、b4c475 SCC、c546 overlap、9c8f空行测试。每个阶段binary/run不能换成最终HEAD；当前干净计时app仍c546/2a13f27b04732c058a0d21225044601c61a12d0cc83356de86006c61f8f0288f。
- `codex/fieldgen-15fs-develop-20261014` 为 `65d85b78a2a5c107778bf9edec8a31bc6623bc19`，remote精确匹配；继承9c8f，加入td_scf_thr和leading-band Berry兼容。binary3e07db5567b69c8825c0e5a3f89ca410f21ba1307b1ebf356dd531b1307c00fc为运行回执身份，本审未live重hash。旧aaa902独立支线与4cfcb阶段不合并归因；根747 dirty探索树仍非main。
- upstream `memii-x/abacus-develop:codex/upstream-rt-endpoint-metric-20261014` 当前 `11ee6f9a8904c85b7d4be52cb1f5f0e9ea56596e`，remote精确匹配且checkout clean，PR8145。7ae45→d19e→abaf→11ee的文档/参考/删除链见逐条原文；直接PR CPU binary0391015b42c024ec8ca4ef3a0d56d38c02fe3a3ccd125d7be16dc800ccdb7a50与早期HSE/erf共对象实验分开。最新CI本审未刷新，不继承旧head的全绿。
- upstream HSE candidate仍f264b4022fd477734de0f3ace723f6da9e306943 + staged patch，未提交/未发布；私有服务器54115/54117用f617/d92f链，只验证该私有链。normalization endpoint条件缺陷、DMcopy与real-RI诊断的私有修复按用户决定defer，未改动。
- 新补偿36741及Hartree shadow四文件仍按AG-64探索性/dirty边界保留；无新生产补偿caller或unmixed-H物理验收。

中间版本的来源、负结果、用户hold/defer和测试边界完整保存在 [130条原文及hash](audits/2026-10-15-item-classification.json)；不把旧prepared-only、temporary running或uncommitted标签当作当前状态。

## 2026-10-19 RT response solver 工程谱系

`rt-response-solver` 的 observation、native adapter、reduced client、modulo-G client、lifecycle 和 execution client 分别位于隔离 worktree/本地 commit；本轮只登记来源、测试与边界，不把未 push 分支合入正式源码，也不把 synthetic/WSL 测试绑定为生产 ABACUS binary。具体 commit、测试日志和资源释放证据见 `2026-10-19-item-classification.json` 与 `studies/rt-response-solver/README.md`。


<a id="response-platform"></a>
## RT response平台的当前分支关系

10/26 GitHub完整ref核对见[回执](audits/2026-10-26-remote-refs.txt)，各本地HEAD/dirty见[证据](audits/2026-10-26-artifact-evidence.json)。

| 功能线 | 完整SHA | 边界 |
|---|---|---|
| 原始BEC `codex/rt-response-memory-backend-20261018` | `7a74fd91f9dfb03cda0f198fc94a167f89d14ff3` | fb948839的supported occupation母态门，0893b517服务器memory委托、4025a20 caller wait、7a74fd91 fractional reduced权重；不包含sweep/native continuation |
| native continuation | `9d50af5b86d61a75ad7cedb599dead081313574f` | 普通WFC+Restart_td，完整image checkpoint候选已另存/退休；导入有限时刻不自动证明长材料接缝 |
| Li sweep/controller | `bd4299dfa5ba4a642f5ca68135ed1b594b9edd43` | 稀疏force/denseJP、single-clock显式恢复；native607babec6与二进制cb180310ef按原回执分记 |
| covariance修复 | `224103ed0a2bc73aba2ea7bb4006541deb075004` | H/S绝对门按参考范数归一，relative/unitary门保持；独立binaryaec5a15f按原正式build回执 |
| platform recovery controller | `5b16aa059f45d8600fb6f7b71cad6e976e88d3d0` | 保持固定duration显式稀疏日程，native身份独立 |
| coupled compensation本地候选 | `97fd74c9fad9e7441db16d2727d6c4674c02d19d` | clean/local，远端无该ref；不作正式版本，见AG-85 |

正式main保持`06e679f01ca1727939663c2da08d580c960c60b4`且远端核对一致；本审不修改源码或发布候选。51895和235七材料的二进制/INPUT身份引用已有回执，不以今天source HEAD反推旧binary。

## 补偿实际接线与本地后继边界

10/29 GitHub HTTPS完整ref：main `06e679f01ca1727939663c2da08d580c960c60b4`；compensation develop `9f6ea6828f96c7c5f900c093ca53cdfc829eeba4`。该线实际joint-acceptance科学binary按历史回执为`1efcefedb05bbaf397bb3a9d5a5d5c284d637a292d2da239451bf8e863c0cea2`，本审未重新hash WSL executable。当前本地clean `bc76f80644fc8c6d7086f1cd988e1d6ba59dac1d`及adaptive binary仅本地报告，不能冒作远端正式版本；1370412/34159c/8df39b/bc76及C++11/gnu++14区分见AG-86和逐条分类。原97fd/36741叙述仅属历史，负结果不删除。

## 当前候选与暂停节点

补偿本地clean `65b03e335241e67284850c07983fff2396a493c3`暂停。旧19c350de整版binary `91fab8d9c0f321c0ee2bc52f530e30fb9dfb487c7e4a51e64179dbb8a282cd5f`不含最终runtime/caller，不能绑定为65b最终binary；PT当前态导数链与旧history路线分开。恢复顺序/负门见AG-86和frontier §17。

main本审SSH22 ref `06e679f01ca1727939663c2da08d580c960c60b4`；子群集成候选 `cf44aa3690d7311e25eb9fc74916c46086854f61`已发布，Draft PR4未合入。完整PBE/HSE构建为GNU14，不称严格C++11；本地focused/MPI不替代因账户额度未启动的云matrix。角色及main→9c→8000→9d→0017见[唯一导览](../../../../studies/rt-code-maintenance/source-baselines-20261029.md)，其他分支不删除。

HSE RI私有A `5f25e4cfc979c1fa5ff9fb8ec54d343552fa6518`、B `aa98c730d83429f0983c4f1860a11a1b6c6c423b`对应54626/27；build-provenance/binary SHA见[终态日志](audits/2026-11-02-remote-terminal.txt)，A parser崩溃不冒作RT结果。

## 后继版本与被撤回候选

私有baf201aed结构整理经54637后由用户撤回，aa98配对及历史结果保留；公开PR8170后继96a1统一direct Center2镜像、0cb2修两自旋HR/hRS2存储、55a099样式更新。更晚7c4头仅原负责人报告；本审不宣称当前CI全绿。新731199绑定96a1，不追认后来spin修复。

PT：65b→ecb overlap support→438诊断→01d repeat→37ce frozen-gap→1a632 fresh Y→fb383显式内阈值→4e288原方程残差→7479猜测core→aa13 same-step猜测。完整SHA/二进制/INPUT沿原[frontier](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)及回执；本审独立重哈aa13 binary f0ec885fe891e1ecafb774892c8a6c4a7e8562934b59e8230918e21e7acf6acf一致。当前暂停。

11/05历史快照的main为06e679f01ca1727939663c2da08d580c960c60b4。本地子群集成候选未合并，普通路径计时参数、HSE构建中断、续算接缝比较仍未完成；负责人已确认暂停并释放资源。唯一[候选入口](../../../../analysis/full-field-subgroup/main-integration-20261105.md)，不以局部Si文件一致认定合并完成。

11/06 固定框架 Si PBE 配对（8→4 k 点、2 MPI）验证稠密电流和稀疏力/Berry，恢复次数5→3。后继 6f779a8b7987f42fb9fc7b1ab762ef25ca52dc27 集成权重校验缓存与逐 k DMK 读取，材料性能待测。[回归及版本记录](audits/2026-11-12-unified-project-memory-audit.md)

11/19版本入口更新。main aab242d84047a2ca6a2e65c65e501a01d535ba5d 的ILP64构建及6项接口验证沿用[原构建回执](../../../../data/mkl-ilp64/20261112/receipt.json)，同版移动离子范围见[源码审查](../../../../studies/rt-code-maintenance/rt-md-audit-20261119.md)。PR8321发布至58c797f99a5e4dee71a503c78616ce1a0b6f9923，生产与collector修复关系见[发布记录](../../../../analysis/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/README.md)。GPU build020属探索性测试版，021未构建；R04多轮正式/探索版本均按[原逐版本回执](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)引用，不能从最新分支反推历史轨迹。

11/23后继版本。PR8321最终头b361de08b9e94b71c498dce8deda6caa01911f89于11/20合入官方develop，merge f9e358370689ebe1a6893ff40b5ac70880bfe56e；[最终检查及合并身份](../../../../data/hse-bvk-boundary-audit-20261018/spin-current-20261104/upstream-fix-20261114/hse-threshold-20261119/pr8321-merged.json)。独立codex/rt-md-backports-20261119从25d659e6312cdb919726243fd756002f72e111f8推进到8af72b9f9823db2d4bab83b558992cca67ef2c13，有限温70项对照、10项CTest及输入回归通过；[逐案构建和运行回执](../../../../data/rt-md-audit/20261119/temperature-fixes/REPORT.md)。后继MoS₂/BTO运动连接与续算补丁按实验构建回执引用，未据上游合入推定私有main更新。

11/25版本更新。main44e9dc182a7268603cb878e6587c0b85712165ef已集成移动基/续算和并行STRU修复，作业源264a05c4f的对应关系见[集成回执](../../../../data/rt-md-audit/20261123/main-integration/receipt.json)。后续main3dfda6cf2f36e4bf58810d5187514d5c7bef2fca回移官方#8099回格矢、#8145到达端归一化、#8277坐标单位；125/235实际二进制分别引用原构建回执。235构建734332采用MKL ILP64，旧733803/4为LP64且部分rank异常大RSS，分配调用点未定位。[新构建与三档原输入重跑](../../../../submissions/bto-bias-probe-20261029/mobile-direct-three-bias-20261123/ilp64-retry-20261125/submission-receipt.json)；[短对照及未决验证](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)。

12/2私有main合入HSE/EXX固定离子标量复RI子群及原生磁盘续算，完整提交d8629ce951ebe6108c585a41b750c7586665b591，基线3dfda6cf2f36e4bf58810d5187514d5c7bef2fca，特性源ecd5acdad80f3105c747506d135ee6fee2baf133。13CTest和Si2MPI回归含精确接缝、续算尾电流最大5.61e−13、RI切换及缺rank拒绝；PBE稀疏P/F与稠密电流、普通共线spin2对易流保留。[构建与INPUT回执](../../../../analysis/full-field-subgroup/hse-exx-20261105/main-integration-20261202/merge-receipt.json)；[范围与负控](../../../../analysis/full-field-subgroup/hse-exx-20261105/main-integration-20261202/README.md)。SOC尚处推导阶段。

12/2主线后继。d8629ce9之后SOC固定离子/V3进入7359e5f693d064cb59cf0d1d5aa5519b14e0ce2b；HSE相位同步为6c622a2b3ac971dcec24aeec18676bcd1ad8094e，8CTest及12标量/SOC短例的已查输出、恢复差为零，[回执](../../../../analysis/hse-bvk-boundary-audit-20261018/history/hse-phase-sync-20261202/README.md)。Pauli局域势/RI优化主线f43a9d2dacb016f68f87bbb7806a1c83e5531375，父6c622a2b，[远端身份](../../../../analysis/full-field-subgroup/soc-pauli-density-20261202/integration-receipt.json)。独立Hubbard候选c9f97ae83a0136333f395e3de272f2d678d781db、独立力候选0c10e7782993cad094ceb43ab39e7806a805d88a均未合main，二进制是提交前探索性构建，不能追认正式生产身份。

初版 SOC 固定框架分支 677b86f4ec1e71d2d25b2bdedad2ca2f4f9a3564 的 12 项 CTest 和 4³ Si 对照保留为历史基线。[初版构建、输入和强场协变残差](../../../../analysis/full-field-subgroup/soc-fixed-frame-20261202/README.md)

12/7 审计增量。eebe92bc2ff0c9ae696e56f27b87e03e2c817815 修正多串 Berry 跳变，0e8461f4e84b9bb1a7e9f6aeb9220620e54c91c6 恢复 Si SOC 受限验证，两者进入 1a7b41471198880ff9326e134d7368b7c3ff445f；[主线正式构建与 12 项 CTest](../../../../data/rt-spinor-hybrid-force/unified-main/delivery.json)。固定框架 SOC+U 分支 493c145f9ae18e8a7c4998e21ccfc21189be35a5 的 RTHSEND4 接缝核验，经仅改分析的 ab5efff0fe9962caad754c1a9697052f59d46dc8 与上列主线合入 b4bde03dfed8f07e414bb2e1af46bcdc443ef105；[125 ILP64 构建及六项原样 CTest 和一项测试专用重链接](../../../../data/cof2-bias-photomagnetism/private-dftu-frame-integration/build/README.md)。对易流优化后继 a4ac58a6e8f50a78b107b29fdf6d7bc5c2cffa6d 的 125 正式构建见 [二进制和测试回执](../../../../data/opt-current-comm-velocity/build-125-a4ac58a6/receipt.json)。这些回执集中保存身份，运行由各自 INPUT、版本与二进制关联。

12/10 sHG 独立分支。Gate 工程基线 4876b66502379d1168c8f36eb6273bef4846afac → 并行正式交付 bd9063a4992b23f9f7cf006d60feac658d97b38a → 瘦身验收 94e16ecb82996fc5a50892aff1a00b21151c7673（交付头 919097359427f7524089ac7806dfc89bf6e1700e）。自动 Wilson 默认选支修复为 48967b460306b8368b82d73696b7f36a5bfe4d2c，磁对称性基础保留在 cc13d520e431b85df651ef54b1cf99c3ca22f783。真实代表点/闭合串首轮 38cf994f5b65fce795c1e44070b7546d93f689ae，失败后继 913d66a35205ad9e937dd3280b8af17876d44a4d。后者及单独保存分支完整远端 SHA 已回读。二进制、输入和构建引用 [瘦身交付](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/delivery-lean.json)、[选支修复](../../../../tmp/shg-imagtime-default-branch-fix/delivery.json) 及 [对称性版本/平台](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/symmetry/REPORT.md)。

### 12/14 sHG 独立分支

`codex/shg-imag-time-solver` 已核到 `08a3dd71f9c7078c0a83851a6ddb32bad31a7609`。69854092 修正有限场离子约束，ef86ad88 → 3d06f5d3 限定噪声尾段，96719b78 记录测量，d02a49c7 记录用户选择。54016aa0 增加梯度诊断。6287708c、11ec9e2b 的首测属探索，后进入分支历史。49fdacac 删除零场预演化，保留两种初猜。de11020d 修正 BFGS 拒步、插值及有限场接续，用于 57638.159。24c82db3 跨胞修复在其后。0b602b5d → 71a57f7c → 08a3dd71 依次接通固定种子加光、移动端点与绝对电子步释放。生产双轨采用末版，配对种子仍来自 de11020d。[构建及原始条件](../../../../submissions/shg-imagtime-parallel/verify-de11020d8-cu05/submission-receipt.json) · [后继与验证](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/ENERGY_BRANCH.md)

### 12/17 CoF₂ 续算

08a3dd71 原轨 → [4df02532 生产续算](../../../../submissions/cof2-bias-photomagnetism/rt-mobile-533-resume40-20261216/submission-receipt.json)（codex/td10-cof2-40fs）。两支均用原 .159 种子与各自 40 fs 存档。[1eeea25e 单机跨 k 测试](../../../../submissions/shg-imagtime-parallel/cof2-kowner-cpu-20261215/submission-receipt.json)和 [36367c1c P17](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p17/README.md) 属开发对照。逐例版本和实际输入沿 RUNS 指向的回执核对。

### 12/21 TD10 CPU

- [P61](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p61/README.md)至 [P96](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p96/README.md)为阶段工程对照。0fcc2dc1 沿用至 v0.1。v0.2 的 125、WSL 实测与 235 启动检查分列。v0.3→v0.3.1 增加固定帧助手及自动布局，v0.4 系列处理线程、跨布局读档和输出。v0.5.0/1 共用求解器，v0.5.2/3 调整布局并显式保留平均力选项。[版本差异](../../../../data/rt-code-maintenance/td10-v5-4/Changes.md)
- [v0.5.4 构建与运行](../../../../submissions/rt-code-maintenance/td10-v54/submission-receipt.json) f7dd8083 增加标量高斯冻结占据的中间预测。60ed9266 仅为布局预览。[第二阶段构建](../../../../submissions/rt-code-maintenance/td10-stage2/b601/receipt.json) 3a1cbd07 与组内包分别核对两个远端分支，[实际测试](../../../../submissions/rt-code-maintenance/td10-stage2/submission-receipt.json)限 125，未替换组内版。

### 12/24 TD10 与 AlN 独立线

- [v0.6 探索](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/README.md) 46bdfeda 暂停。四批重构 776cd8fb → ea071336 → e8dc55d0 → d4aa869c，依次处理故障恢复、接受态提交、试算隔离与势预测。[v1 验证](../../../../submissions/rt-code-maintenance/td10-integrity/v1/README.md) aa335241 → d5dda298，后续内部推荐 816d9881，运行对象来自 3bdc2048。5d878ab2 为独立试验。
- [返工 b01](../../../../submissions/td10-v1-repair/README.md) 5c4e0b41 → [b02](../../../../submissions/td10-v1-repair/b02/README.md) 26c559a9 → b04 3d382dda，cc532164 为夹具修订。12/24 核远端后继 ef8bb9f7，仅作版本定位。生产包未切换。
- AlN 从 5c1a3b56 的仅投影子试验到 be9e8a52 径向积分修正、79bfc650 三组初态检查与 705c7e85 实算。[235 构建与输入](../../../../submissions/rt-code-maintenance/aln-velocity-current/final235/main-submission.json)。独立分支，不改主线默认。
