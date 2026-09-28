# 测试族

| ID | 目的 | 固定量 | 主要变量 | 主要判据 | 可复用资产 |
|---|---|---|---|---|---|
| TF-HFX-PHASE | 验证 HSE/sHG 输入密度相位 | 结构、场、k 网格、时长 | old/patched | 原始 Pa/Pb 漂移、NaN/Inf | root-cause report、6×6/8×8 A/B |
| TF-MOS2-RAMP | 诊断 MoS₂ ramp 后平台电流 | k=12×12×1、约25 fs | propagator、dt=.05/.08 fs | shift/peak、J–dP/dt | `analysis/mos2_bigdt_25fs_20260728` |
| TF-ABS-MOS2 | 比较激发态吸收谱 | k=8×8×1、约25 fs、z impulse | dt、Endpoint-S、Endpoint-A | Jz、Im epsilon | `analysis/mos2_excitation_absorption_20260731` |
| TF-HHG-MOS2 | 比较非线性高频响应 | 63 fs、dt=.02 fs | 场强、正交处理 | J/P RMS、H3/H5/H7/H9 | `results/hhg_alp_20260801` |
| TF-ALP-DT | AlP 单台阶时间步收敛 | k=8³、50 fs、42 bands | dt=.01/.02/.04/.08 fs | 45–50 fs shift、J–dP/dt | `results/hhg_alp_20260801` |
| TF-ALP-NBANDS | 检查空带数代理效应 | k=8³、50 fs | nbands=32/42、dt | J/P RMS、NRMSE | `results/alp_single_n32_fixedocc_analysis_20260802` |
| TF-LOWDIN-MPI | 验证分布式 Löwdin 等价与性能 | 相同 INPUT/源码意图 | rank-0/distributed、MPI×OMP | RMS、峰值比、耗时 | Run registry、并行汇报材料 |
| TF-OCC-MID | 验证 occupied-only 与时间层一致性 | AlP、dt=.02 fs | midphase、endpoint-H/S、k=8³/10³ | 正交、J/P/能量定量 A/B | beta7 provenance、Runs 47955/47995/48050 |
| TF-HFX-CURRENT2 | 定位 HSE current2 偏置 | 同一 HSE A/B 输出 | observable/晶胞映射 | Jx–dPx/dt、cell mapping | HFX 源码审计与 full-run 输出 |
| TF-ALP-OOM | 定位 AlP 长时节点内存耗尽 | da491、4×8 BLACS、restart附近输入 | isolated PZHEEVD/full norm/full ABACUS、workspace | per-rank RSS/heap、调用阈值、PDLASRT、J稳定性 | 48234/35/74 forensic、48337、48375/76 |
| TF-WS2-SHIFT | 提取 WS₂ shift current 并审计频率/场强 | y偏振、24×24×1、正式da491 runtime | 频率、`±E`、零场、基组、dt | cycle mean、even component、`E²`、PyATB；先核对真实时长 | 48332/48422偶分量；48423仅5 fs；49028补25 fs；`results/ws2_2p80_dt_and_pm_20260828` |
| TF-MOS2-K | 检查正交主线 `J`–`dP/dt` 的k收敛 | dt=.05 fs、同场/结构/runtime | k=12/16/20/24 | strict derivative/integral ratio、peak、waveform | 48338-48341、统一分析脚本 |
| TF-RESTART-PRECISION | 分离restart序列化精度和状态重构误差 | 共同checkpoint和后续INPUT | legacy 8位/max_digits10/uninterrupted/full-state | first-step jump、J/P/metric、频谱 | 48360/66/67 smoke、48368/71-72 long A/B |
| TF-RT-TIME | 验证时间层契约和大时间步可用性 | fresh SCF、同版本、平滑5–20 fs窗口 | dt=.0125/.025/.05，门后筛选.10/.20 | Richardson阶、difference cosine、shape residual、成本 | `analysis/rt_tddft_time_discretization_20260813`、`analysis/mos2_beta7_dt010_dt020_25fs_20260813` |
| TF-HFX-FRAME | 验证 HSE density/HFX predictor 的同 frame 契约 | fresh HSE、相同场史、LibRI、同物理窗口 | midpoint输入/endpoint-owned输入/common-P0 mixer | Fock block、density/projector、HFX energy、J阶数、SCF稳定性 | `analysis/rt_tddft_time_discretization_20260813/shg_same_time_frame_audit.md` |
| TF-RT-BORN | 标定 RT 力的 Born 有效电荷与噪声下限 | 同一GS、固定离子、同一数值参数 | erf轨迹、可分辨`±E`、场方向、MPI×OMP | 中心差分、零场漂移、偶残差、跨场一致性、acoustic sum | 48419-21、`analysis/force_born_20260815/live` |
| TF-MOS2-PROJECTION | 验证 MoS₂ 小场响应与 excitation projection 可分辨性 | PBE、12×12×1、固定离子、projection commit `de6c49f...` | 场强、dt、`k`、`t0/c`、零场 | `Jy/ΔPy/F`线性、`N_exc-N_exc(0)`、离散`dE/dt`谱权重 | 48784–48790、`analysis/mos2-projection-validation-20260824` |
| TF-MOS2-K-RAMP | 分离面内采样与ramp截断的响应影响 | PBE、100 Ry、固定离子、de6c49f、MPI/OMP 8/8 | 12/24面内KPT、`.01/.02 fs`、历史慢场c | 场归一F/J/P、平台振荡；投影仅诊断，不预设二阶或激发可分辨 | 49118–49120；`submissions/mos2_kpoint_ramp_validation_20260831`；基线48786/48789/48790 |
| TF-FIELD-METRICS | 统一场重构和谱指标定义 | 同一连续场、物理窗、单位及参考谱 | c、kh、积分细化、FFT相位 | 二次函数MSE、erf驻点/曲率界、DC总阶跃、复谱一致 | `analysis/field-metrics-audit-20260830/check_interval_metrics.py`；本轮6类检查通过；非ABACUS作业 |
| TF-MOS2-STABLE-DT | stable场下区分dt误差与density predictor影响 | d862、相同场/结构；保持物理时间轴一致 | .025–.8 fs；first/second-order；tendfix .125–.275 | J/P/力、积分比及完整曲线误差，经验阶数而非两点自证 | 48479–82、48538–55；history manifest；16标量行+6差异行复现 |
| TF-HFO2-DT-CUTOFF | 区分场幅/左截断与传播步长误差 | d862、同一结构和场中心坐标u | 强/弱场、.01–.25 fs、base及c1e-6至1e-3 | Born平台、J/P完整曲线及独立dt阶数；不靠声学求和判单原子精度 | 48440–43、48556–61、48590–93、48678–92、48697/98；C-034 |
| TF-HFO2-PROJECTION | 同frame occupied-subspace残差诊断 | de6、E=1e3 V/m、c1e-3、3.52 fs | k=1.8/2.0 fs^-1、dt=.01/.02；3快照 | 原始metric误差、残差、匹配零场/E²；后二项仍缺 | 48743–46及离线48778数组；C-035 |
| TF-HSE-REPAIR-202609 | common-P0/history与左EXX修复验证 | 冻结patched 8×8输入、.04 fs、64CPU、稀疏projection | d742无LibXC/有LibXC、db1 fallback | 必须真实SCF/TD完成；矩阵及Nexc验收，不以sacct代替 | 49170/49171/49263/49282/49283；RT Studio不可变Run快照 |
| TF-MOS2-EXPORT-GATE | 排除export与active-mask实现对同输入响应的影响 | 3.52 fs、1e3 V/m、k=1.64637176、c1e-3、.01 fs | 48786 on/49188 off/49191 stable Berry15 | 原始F/J/P差；不同版本科学推广另验 | submissions/mos2_td_export_ab_gate_20260901；取消49189不得作结果 |
| TF-MOS2-COHERENCE | 校准投影及observable分解 | 同参考子空间、同frame/time/velocity | 零场、E²、全40空带、instantaneous/ground基 | excess信噪、Jdiag+Jcoh闭合；范数不是相位 | coherence_c40；9项后处理单元测试；新导出未正式运行 |
| TF-RT-FIELD-SYMMETRY | 逐层闭合场保群及AO星恢复 | PBE+sHG固定离子、Si 2³、单MPI、.005 fs | 完整8操作/静态4操作，full/reduced | 先operator/DMK，再DMR/current，最后EDMK/force/Berry | .scratch/shg-symmetry-current-c760633-20260903；当前只小子群探索性通过 |
| TF-MOS2-S-ANTI | 分离S反对称力的场史与离散误差 | y场、固定离子、分别锁定source/c/物理窗 | k=.4575–.8及历史dt；不得混成同源阶数 | S-pair平均/反对称/总力、零场、同源dt | WSL五k资产；20文件输入+MD_dump包；原z图排除 |
| TF-MOS2-FIELD-TAIL | 分离shifted-erf左尾`c`与速率`k`对响应/平台振荡的影响 | PBE、full-k 12x12x1、F=1e7 V/m、dt=.1 fs、固定离子 | k=.4575/.55，c=.01/.001；下一步c=1e-4 | 分别检查DeltaPy、Mo/S Fy、Jy；保持`G_h^S`与实际响应边界 | `results/mos2_t1_t2_local_20260905`；C-040/C-041 |
| TF-WS2-SG15 | 闭合SG15/user-W-2f基组下的结构、PyATB locator与TD响应 | 同一relaxed primitive、W/S SG15 PBE-1.0、同轨道 | primitive/4x4，2.75/2.76/2.80 eV，后续±E/零场/dt | relax阈值、资源哈希、PyATB频率定位、TD偶响应与E²/dt | `results/ws2_sg15_orbital_rerun_20260905`；`results/ws2_sg15_primitive_pyatb_20260905`；49451正场完成、负场open |
| TF-MOS2-HSE-KPOINT | HSE common-frame的k采样与小横向响应 | db1、同binary/INPUT/STRU、.04 fs、24.56 fs | 12×12×1/16×16×1；下一步24×24×1 | J/P/Nexc逐观测量`1e-3`、Gram/reference guard、±E物理控制 | 49497/49498；`E:/cc projects/abacus-preprocess-project/results/MoS2_HSE_kpoint_12_16_20260909` |
| TF-MOS2-CHI2-MULTISTEP | 筛选MoS₂ `chi_yxx^(2)`的场幅、dt与坐标精度 | 20×20×1、固定离子、physical-time四台阶 | exact PBE/HSE .04/.02；rounded PBE .02 | 正/负场偶分量、平台/周期平均、dt三点阶数、force/current cadence | `submissions/mos2_chiyxx_multistep_20x20_20260909`；49730-49734终态open |
| TF-HFALO-BORN-MATRIX | Hf14Al2O31三方向Born响应与性能布局 | PBEsol、固定离子、243 k、1171 NAO、e7deb90d | 三方向、.10/.05 fs、零场/放大场、MPI×OMP | `±E`/多台阶中心差分、force cadence、输出采样、同条件时序 | 49721/22、49741/43本地产物；49919当前终态open |
| TF-BERRY-PHASE-PERF | 分解LCAO Berry极化耗时并守住数值门 | e7路径、固定INPUT/64核、原MPI拓扑与reduction | 64×1/32×2/16×4、diagnostics on/off、重复性 | P/J文本与数值A/B、LU info、det范围、prepare/GEMM/LU/reduce计时 | `worktrees/berry-phase-diagnostics-phase2/tools/berry_phase_diagnostics`；49724.143探索样本 |
| TF-SHORT-WINDOW-ERROR | 检查短窗场特征能否预测台阶误差 | 同族多h、共同物理时刻、冻结前缀与heldout平台 | endpoint/midpoint $E,\dot E$、history、窗起点 | 严格未见窗误差、条件数、三步一致性、参考敏感度 | `results/short_window_field_coefficient_audit_20260910`；`results/first_fs_backtest_20260910`；`results/sliding_one_fs_backtest_20260910` |
| TF-QUASISTATIC-COMPENSATION | 验证单轨迹准静态缺陷补偿 | 同一连续场、自洽map、非正交metric | K0/K1/K2、analytic startup/history curvature | 局部/全局阶、roundtrip、稳定性、observable误差、额外成本 | `analysis/quasistatic-defect-theory`；shared knowledge 06--09；目前仅模型验证 |
| TF-BERRY-LOCAL-OPT | 验证Berry prepare/q-moment cache的矩阵等价与端到端净性能 | clean候选commit `7692afe4c286608b0fac9bf01ea40f9a9dbb859e`、同输入/二进制 | cache/no-cache、同MPI/OMP绑核；后续代表体系 | 矩阵等价、cache命中/失效、完整墙时、独立P/J与重复性 | 600矩阵项PASS及小样本layout差异已记录；同布局cache/no-cache端到端与物理门仍open |
| TF-MOS2-HSE-TZDP | 隔离MoS2 HSE响应的DZP→TZDP基组效应 | 固定PBE+TZDP几何、HSE、k20、dt=.04 fs | TZDP与历史DZP；后续signed/multistep | 完整614步、J/P、projection后处理、同定义比较 | 51621取消松弛；51778/51793派发前取消；51795步31后取消，无科学结果 |
| TF-SYSTEMATIC-RT-P1 | 七材料TZDP弱场三方向响应矩阵 | dt=.02 fs、1e5 V/m、最终结构/资源、固定采样合同 | 材料、Cartesian方向、MPI布局 | 生命周期后逐观测量J/P/F、ASR/对称性、零场与后续控制 | 51469-51475结构；44-case包；P1 Jobs51933-51951；P2未提交；Dojo线性53603–53620与AlP交叉53630–53632完成，但AlP交叉仅正号代理筛选 |
| TF-MOS2-PP-DT | 分离Mo/S赝势版本、场幅和时间步对低场MoS₂响应的影响 | PBE/TZDP/24x24x1、+x、1e5 V/m、14.4 fs | Mo PBE1.2、S PBE1.1、FR、1e6/10、dt=.02/.04 | J/P/F主方向、J-dP/dt、共同时间窗、单原子力与总漂移分离 | `analysis/mos2-pseudopotential-comparison-20260917`; `analysis/mos2-s-pseudopotential-comparison-20260918`; `analysis/mos2-timestep-control-20260917`; `analysis/combined-rt-tests-20260917_18` |
| TF-MOS2-HSE-TZDP-RESPONSE | 固定离子HSE+TZDP响应、投影与k点比较边界 | HSE+sHG/TZDP、20x20x1、dt=.04 fs、24.56 fs | 400 k投影、历史8x8；后续signed/multistep | J/P闭合、同帧Nexc、Gram/reference guard、source/binary/INPUT身份 | Job51895；`analysis/mos2_hse_tzdp_rt_20260918` |
| TF-QUASISTATIC-DEFECT-ADAPTER | 验证准静态缺陷补偿的history/stage/adapter/startup/workflow契约 | 固定离子CPU探索性原型、非正交metric | K0/K1/K2、accepted-history、deferred/frozen/lagged/shadow | convergence与algorithm acceptance、force-save门、SCF accepted-frame、单位/source/布局 | dirty `worktrees/quasistatic-defect-compensation-20260918`; 多组较早聚焦测试通过；暂停时最后schema/identity修改未验证，AG-49/54 |
| TF-RT-LIFECYCLE-PROVENANCE | 分离system RT scheduler终态、原始输出完整性和科学分析门 | 125注册runtime、TZDP/P1/zero/Dojo/k13 | completed、failed startup、local raw/derived figure | sacct/squeue、ABACUS finish、current/Berry/MD_dump/INPUT/KPT/STRU、逐观测量门 | Jobs51933-51997、53531-53533；`data/systematic-rt-p1-20260917`; `data/systematic-rt-20260921` |
| TF-BERRY-LINK-ORDER | 比较 occupied-subspace Berry link 的阶数、复行列式分量与独立指数参考 | MoS2固定波函数、同INPUT/二进制/2 MPI×2 OMP | order1/2/3；x/y/z、多link、多k网格、直接求积加密 | 分别门控phase与`log|det|`、参考积分收敛、短TD P/J；高阶保持opt-in | `worktrees/berry-phase-diagnostics-phase2/docs/developers_guide/berry_phase_precision_design_20260915.md`; 当前仅首四条x/y link |
| TF-HFO2-DOJO-DT | 区分HfO₂ Dojo横向 $\Delta P_z$ 数值步长偏差与场相关物理响应 | PBEsol/Dojo、13×13×9、同结构/场型、field-zero匹配，dt=.01/.02 fs | dt与独立初始SCF | 完整J/P/F、raw field/zero共同模态、匹配差值、$h^2$外推；两步长不证明收敛阶 | Jobs53532/53569/53587/53588；`analysis/systematic-rt-p1-20260917/figures/HfO2/analysis/dt001-vs-dt002-20260924/`；C-079 |
| TF-ALP-ALAS-K16 | 验证Dojo K16同步(+y,+z) E/2E/3E P_x链及活动带阈值后的运行边界 | Gamma16×16×16、PBEsol/Dojo、固定离子 | 材料、幅值、阈值与资源 | 首步活动带、全步数/完整曲线、匹配符号与零场、INPUT/source/binary身份 | Jobs53702–53704 AlP运行完整；53705–53707 AlAs失败，仅有31点上升沿及滤波诊断；匹配零场53763/53764于9/29 00:48 CST为RUNNING，未分析；不自动重提，不验收 susceptibility，AG-53 |
