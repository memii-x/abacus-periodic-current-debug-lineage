---
id: 20260813-174136-beta7-insulator-integration-plan
project: abacus-periodic-current-debug
created_at: '2026-08-13T17:41:36+08:00'
base_ledger_commit: 49591bd65cb75dd80362bb69f5379fe1314db898
status: merged
source_session: unrecorded
title: beta7-insulator-integration-plan
---

- [decision] 临时绝缘体应用版以 beta7 endpoint-H/S 科学母版 `da4918481ee7ad1589ebe644eae74318974eff5c` 为共同基线；场积分时间层、分布式 Löwdin workspace、占据阈值和诊断清理分别独立修复/验证，最终再合并。HSE frame 修复保持独立且不并入。
- [decision] 活动占据带阈值做成单一可配置开关，默认 `1e-3`；不增加活动带数、丢弃权重等运行时输出。适用范围暂定严格绝缘体应用。
- [evidence] 分布式 Löwdin `PZHEEVD` workspace 查询在不均匀 BLACS 布局上 rank 不一致；当前 `norm_psi.cpp` 直接按 rank-local `LWORK/LRWORK/LIWORK` 分配，4x8/N=35 非对角控制曾触发 PDLASRT 错误/挂起，而 communicator-global maxima 稳定。修复应在三个 workspace 长度上分别做 communicator max；该缺陷独立于尚未完全归因的长时 OOM。
- [handoff] 最终应用版应删除相对 legacy 新增的电流/正交化实验诊断与额外输出，保留生产 occupied-only 正交算法；正式分支实施后须按项目规则分别提交、测试、推送并核对远端 SHA。
- [repro] 四个独立版本均从 `da4918481ee7ad1589ebe644eae74318974eff5c` 派生并已推送、核对远端：占据阈值 `feature/beta7-occupation-threshold-20260813` @ `f48b69bc8f25457a08cb8a39a6709dcf4eee5700`；PZHEEVD workspace `fix/beta7-lowdin-global-workspace-20260813` @ `1d8c765fb70643e54075593e0bd76caac83da529`；生成场时间层 `fix/beta7-field-time-layer-20260813` @ `3c458d7bfb29c0c3d68753c7b407a3a5749cad5d`；诊断清理 `cleanup/beta7-remove-extra-diagnostics-20260813` @ `f1f899e60cbb5bc1a9527d6dc562494a80171108`。
- [repro] 最终集成分支 `integration/beta7-insulator-stable-20260813` 已推送并核对远端为 `0f9b624ff9c2044c5d6b7a78da685db7f7c941d9`。它保留 occupied-only + 精确 sHG 中点相位 + endpoint H/S，加入默认 `td_occupation_threshold=1e-3`、三个 PZHEEVD workspace 的 communicator max、q0 guard 与到达区间 `[(q-1)dt,qdt]` 的生成场 A 时间层，并删除 current component ledger、端点 metric/Lowdin 运行诊断和 `td_lowdin_verify_freq`。
- [evidence] 远端确认后在 WSL Ubuntu 22.04 / GCC 11.4 / OpenMPI / OpenBLAS / ScaLAPACK / LCAO Release 以 `-j14` clean rebuild 通过；场时间层、Löwdin 和输入解析 CTest 3/3 通过；32-rank、4x8 BLACS、N=35/NB=32 非均匀 workspace 回归通过；最终纯格式提交后相关源文件增量重编译及 Löwdin CTest 再次通过。正式本机二进制 `/tmp/abacus-beta7-cleanup-build-20260813/build/abacus_basic_para` SHA-256 为 `31788f46230cca22eff16684844e4134441fc1b2c2866c8882de535981652086`。未提交科学计算，故无 INPUT SHA。
- [handoff] 场修复覆盖六类生成场的 A 积分时间层、trapezoid 真实子步分段和 Heaviside 积分左极限/public 右连续输出，但尚未实现硬事件 Hamiltonian 的 `H_q^- / H_q^+` 双侧 cache；硬切换附近不能据此宣称完整二阶。HSE 密度/混合 frame 修复仍未合并。
- [learning] 将 hard-event Hamiltonian 单缓存缺陷记录为 beta7/legacy 谱系既有问题，而非本次 A 时间层补丁新引入：在有限场值硬切到零的事件点，传播到达区间需要 `H_q^-`、下一离开区间需要 `H_q^+`，但既有 endpoint-average 路径只有一个 `H_q` cache，因而把硬跳变等效涂抹成宽度一个 `dt`、斜率约 `-DeltaE/dt` 的数值线性过渡，并产生约 `DeltaE*dt/2` 的一次性面积/状态误差。当前结论边界为严格使用 `t < t_cut`；事件端点本身已受影响。正式修复需双侧 H cache 及对应 restart side 语义。
- [evidence] 对官方 `30db3a4c7b526d7bf19dce62090f3a0e09650ebb`（`Force calculation for hybrid gauge rt-tddft`）只读审计确认：其 sHG 力在 `cal_DMR_td`、`cal_foverlap_rt` 和端点后的 `cal_force` 中共用唯一 `cart_At/phase_hybrid`，而该版本 `update_At` 暴露的是传播中点 A，未维护 endpoint A；因此端点电子态的力存在 `A_end-A_mid=O(dt)` 的 frame/time-layer 缺陷。该提交还遗漏释放 `force_rt_overlap.cpp` 的 `pdsxk/tmp3`。Evidence: immutable upstream commit and `source/{source_lcao/module_rt/force_rt_overlap.cpp,source_estate/module_dm/density_matrix.cpp,source_estate/module_pot/H_TDDFT_pw.cpp}`.
- [learning] 正式绝缘体分支 `d862dd86693234f7e3bbf51e2961cbaa44702fb3` 已继承后续 `b925a3b369359a8388b2f09a0a621b9e48b817cd` 的 force endpoint 接线：端点 DMR 用 `phase_hybrid_end/cart_At_end`，sHG overlap force 以端点 A 重折叠端点 H/S；再结合生成场到达区间修复，`Et/global_vext_time` 也是 public endpoint E。这个判断仅支持普通半局域、`nspin=1/2` 的接线正确性，不等于力公式已做数值验收；HSE/EXX 输入与 mixer 仍跨 frame，非共线 sHG 力也未闭合。
- [handoff] 在把该分支用于 RT-MD 力生产前，补三类小测试：常量 A、E=0 下的一致态 gauge-invariance；固定 endpoint 普通 frame 密度的中心有限差分力；同场 `.05/.025/.0125 fs` 的 endpoint-force 判阶，并以 midpoint-force 分支作预期 O(dt) 负控。HSE、DFT+U、DeepKS 和 `nspin=4` 另列范围，不随 PBE 力验收自动放行。
- [evidence] 用户提供的 `source.zip`（SHA-256 `B01847396544EA84E6C270FDD00F2A689519B0DB0820D417D03594C60FC689A0`）虽同时维护 `cart_At`/`cart_At_end` 并把 DMR、电流、Berry 极化及 sHG force 接到 end 表，但其 legacy `update_At()` 在外层端点 q 采样并积分 `[q dt,(q+1)dt]`，故 `cart_At_end=(At+At_laststep/2)/2` 是该未来区间的右端值，而不是电子态 `C_q` 所属的 `A_q`；按连续 A 的标签近似对应 `A_{q+1}`，同时还带有漏积首个到达区间造成的累计常量偏置。正式分支 `d862dd86693234f7e3bbf51e2961cbaa44702fb3` 显式积分到达区间 `[(q-1)dt,qdt]` 并传递 `At_end=A_q`。此外压缩包 file-driven A 分支虽以文件值赋 `cart_At`，`cart_At_end` 却仍从生成场的 `At/At_laststep` 重构，并未从同一文件序列同步；正式分支已以输入值同时填充两层。两者的同名 endpoint 不可直接视为等价。
