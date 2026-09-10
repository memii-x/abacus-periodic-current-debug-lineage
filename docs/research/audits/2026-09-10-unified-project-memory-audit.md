# 2026-09-10 统一项目记忆审计

## 结论

本轮冻结12个pending delta、273个结构化条目与22个SessionEnd marker。逐条分类为：new 142、refinement 51、duplicate 56、conflict 3、supersession 21。

10个delta的持久内容已进入固定账本并原文归档；2个继续保留：HSE moving-ion/frame链仍缺49283终态与真实HSE/EXX/Nexc证据，外部TZDP k网格结论仍缺INPUT/KPT/J/P/E和哈希。本轮125只读SSH 22端口在12秒后超时，因此不把旧`PENDING/RUNNING`快照升级为当前终态。

没有提交、重提、重跑、取消或修改科学作业；没有修改正式源码工作树。账本只记录已发生且可定位的作业、产物和边界。

## 输入与分类

- 冻结原文、路径、字节数、SHA-256、marker transcript状态与处置：[输入manifest](2026-09-10-input-manifest.json)。
- 273项逐条分类与理由：[item classification](2026-09-10-item-classification.md)。
- 合并：WS₂ SG15/49451链、HSE k12/k16、MoS₂对称性/WFC/MPI/DMR workspace、坐标精度四路、physical-time多台阶输入、HfAlO计时/布局及两批新提交身份。
- 保留：`20260901-132025-td-hse-moving-ion-frame-audit`、`20260906-211254-mos2-tzdp-k-mesh-convergence-confirmation`。
- 覆盖确认后可清理marker：`019fe233-ef48-7112-8825-a31527d5ce8f`、`01a05dd1-bb50-7840-884d-79c8bf737f88`。其余20个marker保持`pending-review`，其中缺失/null transcript不补猜。

## 本地与Git核验

- Job49451最终summary与cycle表、本地HSE dielectric表、coordinate four-way summary、MPI full/full rank baseline、MoS₂ multi-step manifest均存在且SHA冻结在manifest。
- 本地正式源码库可解析`db1e8ef...`、`6459467...`、`e7deb90...`和`747e9d...`。`git ls-remote`确认origin的`codex/td-shifted-erf-physical-time=e7deb90...`、HSE fallback=`db1e8ef...`、field-symmetry远端仍为`747e9d...`。
- field-symmetry源码工作树当前11个modified加1个untracked，均为用户/探索性改动；本轮只读检查并保留。相关binary必须以各自SHA-256绑定，不能把dirty候选冒充commit可复现版本。
- 125只读SSH失败：`ssh: connect to host 222.195.68.125 port 22: Connection timed out`。因此49721-49726、49730-49734和49283的当前终态保持open。

## 合并后的科学边界

- WS₂ 49451有500点/25 fs正场轨迹，phase-balanced末五周期估计174.35 uA Angstrom/V²；缺`-E`、零场、幅值和dt闭合，不是最终shift conductivity。
- HSE 49497/49498输出可用，但Jx、DeltaPx、Nexc峰差约`3.84e-3/4.73e-3/1.092e-3`，未过逐观测量`1e-3`；横向Jy仍需`±E`/零场物理控制。
- field-symmetry Route-A仅在显式门控、KPAR=1与短程2/4 MPI参考路径支持；DMR max-abs严格门、Route B、EDMK/力、Berry、HSE、移动离子保持open。
- DMR workspace只证明局部restore降本；同binary HfO₂短A/B总墙时差0.0038%，不构成通用speedup。
- `e7deb90...`的physical-time field与observable sampler已推送核对；新作业只有身份/旧快照，完成状态和科学结果待连接恢复后只读核验。

## 校验与清理策略

预清理校验通过：136条RUNS均为14字段且run key唯一；53个inbox ID唯一；CLAIMS/IDEAS/TEST_FAMILIES ID唯一；273项分类计数一致；10份归档与delta原文（仅status改为merged）一致；6个artifact哈希匹配；本地Markdown链接、表格、UTF-8、数学/代码围栏和`git diff --check`通过。

只有在账本commit、GitHub push、远端完整SHA核对和输入哈希复查全部成功后，才清除上述10个外部delta与2个covered marker；失败时保留队列。
