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
| TF-QUASISTATIC-DEFECT-ADAPTER | 验证准静态缺陷补偿的history/stage/adapter/startup/workflow契约 | 固定离子CPU探索性原型、非正交metric | K0/K1/K2、accepted-history、deferred/frozen/lagged/shadow | convergence与algorithm acceptance、force-save门、SCF accepted-frame、单位/source/布局 | dirty `worktrees/quasistatic-defect-compensation-20260918`; 多组较早聚焦测试通过；10/1补本地构建和2/2聚焦测试；fresh-driver schema/identity仍缺，AG-49/54 |
| TF-RT-LIFECYCLE-PROVENANCE | 分离system RT scheduler终态、原始输出完整性和科学分析门 | 125注册runtime、TZDP/P1/zero/Dojo/k13 | completed、failed startup、local raw/derived figure | sacct/squeue、ABACUS finish、current/Berry/MD_dump/INPUT/KPT/STRU、逐观测量门 | Jobs51933-51997、53531-53533；`data/systematic-rt-p1-20260917`; `data/systematic-rt-20260921` |
| TF-BERRY-LINK-ORDER | 比较 occupied-subspace Berry link 的阶数、复行列式分量与独立指数参考 | MoS2固定波函数、同INPUT/二进制/2 MPI×2 OMP | order1/2/3；x/y/z、多link、多k网格、直接求积加密 | 分别门控phase与`log\|det\|`、参考积分收敛、短TD P/J；高阶保持opt-in | `worktrees/berry-phase-diagnostics-phase2/docs/developers_guide/berry_phase_precision_design_20260915.md`; LiNbO₃ jobs 53756–53758 confirm active order-2 and output identity only (C-082), not method accuracy |
| TF-HFO2-DOJO-DT | 区分HfO₂ Dojo横向 $\Delta P_z$ 数值步长偏差与场相关物理响应 | PBEsol/Dojo、13×13×9、同结构/场型、field-zero匹配，dt=.01/.02 fs | dt与独立初始SCF | 完整J/P/F、raw field/zero共同模态、匹配差值、$h^2$外推；两步长不证明收敛阶 | Jobs53532/53569/53587/53588；`analysis/systematic-rt-p1-20260917/figures/HfO2/analysis/dt001-vs-dt002-20260924/`；C-079 |
| TF-ALP-ALAS-K16 | 验证Dojo K16同步(+y,+z) E/2E/3E P_x链及活动带阈值后的运行边界 | Gamma16×16×16、PBEsol/Dojo、固定离子 | 材料、幅值、阈值与资源 | 首步活动带、全步数/完整曲线、匹配符号与零场、INPUT/source/binary身份 | Jobs53702–53704 AlP运行完整；53705–53707 AlAs失败，仅有31点上升沿及六帧力筛选；零场53763于2026-10-01 03:37 CST为FAILED 127:0且原因/日志未核，53764为COMPLETED 0:0但输出未核；不自动重提，不验收 susceptibility，AG-53 |
| TF-RT-OFFICIAL-BASELINE | 检查official-first候选的CPU生产调用与表示合同 | 固定Si2资源、dt=.01fs、constant场及各运行原binary身份 | PBE/HSE、np1/np2、on/off、packed RHS、endpoint接入、换像/双k | SCF真实收敛、finite current、排除列/energy保留、explicit endpoint、sewing触发、失败不写回；不认证物理精度 | `submissions/official-rt-baseline-local-smoke-20261002/README.md`；21个本地raw目录；C-087/088，AG-57/58 |
| TF-DOJO-LINEAR-DT | Dojo/PBEsol匹配步长扫描 | 七材料/两HfO2场形，dt=.02/.05/.10 | 方向、零场、k网格、dt | 相同资源/场史/共同物理时间、matched-zero J/P/F与误差模型 | 53980–54049；提交时queued70；当前未核；LiNbO3新K12不能混旧K10/SG15 |
| TF-MOS2-SHG-METRIC | sHG cadence/Gram与J/P检查 | MoS2固定离子PBE/HSE、K12 | every1/2、dt、场/零 | 同binary/source/INPUT与接受态；分别验收积分/差分 | .04 PBE完成局部诊断，.01中断；53965/66/68/69历史取消，53971/72当前未核 |
| TF-MOS2-UNITARY-SHORT | 保场子群短窗工程接口 | c899 DZP/K12/fixed23/dt.01/32步 | full/subgroup/current2/order2/repeat/zero | occupation gate、同帧P/J/F、相同INPUT身份；不认证长时或HSE精度 | 初始smearing子群exit134/noRT；修正fixed23及后续对exit0；原报告保留负结果 |
| TF-MOS2-DZP-REPLAY | 49120历史force/BEC窄回归 | DZP53/K12/dt.01/Ey.001/15.04fs | f617与78b、路径重试 | 原输入/旧轨道身份缺口、匹配窗口；不认证全部P/J | failed→pathfix interrupted→detached complete；main78b exit0待分析；RUNS保留retry |
| TF-FULL-FIELD-SUBGROUP | 完整 finite-A 子群与固定frame调用链 | isolated develop3f99 / 同source/binary | fractional glide、noncommuting/wrap、1/2/4MPI、两占据、WFC/DMR/EDMK/J/P/force | exact-occupation和短Si工程门；smearing/HSE/长期/生产仍open | `analysis/full-field-subgroup/`；C-090/091、AG-63 |
| TF-SEWING-GRID | 实际LCAO网格的协变与独立grid error | Si100Ry同binary45/48、同Gaussian场/固定占据 | full/reduced，40样本与10全方向Berry | 分开初始P、DeltaP、logged净力/MD_dump；只读复算通过，无dt/长零场门 | `analyze_observable_grid_20261011.py`；C-091 |
| TF-CAUSAL-CURVATURE | accepted-history到folding/root/L2/X/midpoint工程链 | isolated local补偿36741，三accepted加trial | startup/noise/chronology/spin/layout/real-complex/两列toy | 模型阶数/错误拒绝与生产SCF/响应界分开，无补偿caller | source `rt-accepted-curvature-history-development.md`；C-092 |
| TF-H-CLOSURE | 区分连续H差分和未混合output-H残差 | default-off diagnostic98b2，binaryba36 | trial顺序/混合反例/独立shadow owner | drho及mixed H差分不认证fixed-point误差；Hartree probe未验证 | AG-64；[学习页](../learning/sewing-grid-and-scf-closure.md) |
| TF-ATOM-SYMMETRY | 位点/平移一致性与响应分解 | LiNbO3 +/-Ez/zero、AlP/AlAs positive yz | atomwise parity/FCC translation/幅值/真实钟 | 均值/时间SD不替代对称性与收敛；AlAs partial保留 | C-093/094、AG-65/66 |

| TF-FORCE-SOURCE-CLOSURE | accepted-state到逐原子SCC/overlap来源闭合 | develop c546/b4c与同INPUT3端点MoS2 | on/off、MPI/空行列、OMP/坐标/SCF/kz/grid | native identity/完整payload与FFT/actual-kernel oracle；不得以闭合代替绝对精度 | C-097/098；AG-68；[方法](../learning/accepted-state-force-and-clean-timing.md) |
| TF-SUBGROUP-CLEAN-TIMING | 同物理功能/关额外诊断的端到端计时 | c546 K18/17端点/2MPI1OMP/scf1e-10 | full→red、red→full，两次各模式 | binary/input/绑定/SCF及可观测量共同钟；计时器嵌套不加和 | 四次exit0；1.184489限定本短窗；C-096 |
| TF-WS2-WINDOW-RESTART | shift-current窗敏感性与50fs续跑完整性 | 25fs历史/50fs新任务、native相位 | centered展示窗/晚窗标量、±E/zero、restart路径/循环计数 | 单行exit0不接受完整时域；clock/checkpoint/WFC/缝检查 | 54064–66→54071–73→54089–91；fresh54067；AG-69 |
| TF-UPSTREAM-ENDPOINT-NORM | endpoint-S传播归一化及参考更新 | official f264 + PR8145 | changing-S/frozen-S、CPU2/4MPI、历史CUDA/ASE日志 | norm与full-discretization分开；原INPUT/阈值不放宽 | 两布局28例/115检查日志与输入hash核对，最新headCI未核；C-101 |
| TF-SIGNED-NONLINEAR | AlP/AlAs有符号J/P与晶体取向 | 旧2693557原轨迹，新65d order2/dt.01八例 | ++/zero、mirror-x、full/reduced | instantaneous/integral分别、符号/幅值/单位/真实钟 | 54126–54133当前未核；四符号/多dt未整体批准；C-099 |

| TF-RT-RESPONSE-SOLVER | native-memory response solver 的状态、观测、适配、执行与生命周期工程合同 | isolated worktrees；synthetic native TSV/Berry；full-BZ mother；reduced/modulo-G | source/binary/input/layout/clock/branch/resource/cleanup | 真实 SCF/RT、imported step0→step1、material BEC/epsilon、峰值内存与生产 multi-rank recovery | `studies/rt-response-solver/README.md`；2026-10-19 audit |
| TF-LARGE-DT-EXTRAPOLATION | LiNbO3/HfO2 大步长 force/Born 与 J/P 控制 | 54155/56、54165–72；`.05/.10` 及 `.01/.02` | common clock、matched zero、SCF/field/direction identity、h² residual | 两点不证明阶数；J/P closure、atom mapping、材料精度仍 open | `analysis/linbo3-hfo2-controls-20261018` |


## 当前response和非线性对照入口

- **TF-RESPONSE-DOJO7**：PBEsol/Dojo七材料，5e5V/m、eta1e-4、.05/.10fs，initial3+guard2+center5，固定t0反射/几何恢复/uniform ASR；七材料原始KPT，HfO2积分格48x48x64。RUNS单独登记原job/replacement，半程预测不冒认实测平台。
- **TF-LINBO3-SIGNED-TIGHT**：54370–72 dt.01、54409–11 dt.02、54412–14 dt.05，K16、SCF/TD1e-10、±.05/.10/.20V/A；相同族的source/controller/采样是否一致仍须查receipt，不与旧53756–58/1e-7自动合并。
- **TF-ALP-ALAS-TIGHT-PLATFORM**：54421–24四母态十二branch，PBEsol/Dojo/DZP K16、SCF/TD1e-10、.01/.02fs、三个正yz幅值、checkpoint7.5fs；23–31/25–33fs平台窗。10/26仍运行/收尾，未验收输出。

旧历史控制、失败/未开始重试及发布边界见[运行事件](history/rt-response-run-events-20261026.md)，新数据按原研究问题复用，不复制历史INPUT或改列协议。

## 匹配分析与负门的后继范围

- TF-LINBO3-SIGNED-TIGHT：18轨迹、native .1fs共同网格、own-Q0、每时刻E²+E⁴及odd 1+3/1+3+5再Richardson；.05只作一致性检查，三点三参数不是独立验证。
- TF-ALP-ALAS-TIGHT-PLATFORM：AlP六轨迹23–31fs已形成条件估计，重试身份仍逐run保存；AlAs25–33fs交付不由本审推断完成。
- TF-COMPENSATION-CAUSAL-HISTORY：raw/comp匹配zero、GS joint acceptance、跨步反馈、实际F/J稳定和局部kernel阶数分门；synthetic retry成功不代替material精度。详AG-86。
- TF-PYATB-MATCHED-HFO2：729058母态→729059/60失败→729061；54514/15网格与54517–19频率/步长、54557细网格步长，均引用既有回执。固定矩阵、eta和optical网格分别核验，不把40eV自动当收敛。

## 本次涉及测试门

- TF-BTO-BIAS-PROBE：固定离子PBE/SG15-DZP100Ry、9d50、dt.01fs，dark/probe/half/zero同结构网格；8³/12³full与12³subgroup分开检网格/实现，13³/14³原始背景/尾窗之后再定谱网格（C-113/AG-90）。
- TF-PT-CURRENT-STAGE：65b暂停；Strict与显式General各留门，vnl0实际producer种子不作KS/material。22/24合成阶数分辨、旧材料红门、最终远端clean整版和False/True caller分开验收。
- TF-HSE-RI-REVIEW：54626/27同窗A/B，A parser Bus error、B正常终态，配对门仍缺；force缺EXX贡献warning时不验收总力。

## 后继验收门

- TF-HSE-RI：54628/B54627为1fs实现回归，54637仅结构对照；新731199为不同fresh14fs目标且被时限截断；restart8280和spin8285分开。
- TF-PT-MATERIAL：MoS2同INPUT 1.12fs短窗、显式inner/outer阈值与same-step猜测条件；Si.68fs后拒绝保留。模型阶数不替代材料门。
- TF-BTO-BIAS-PROBE：保持阶跃谱与有限矩形脉冲分开；后者0.05fs、三幅1e-4/1e-3/1e-2、关后20fs、first-order及14/20fs母态身份，以PLAN最新协议为准。

- TF-HSE-RI 后继54805/6→54841/2覆盖14fs，配对一致性与共同J−dP/dt残差分列；见[配对结果](../../../../analysis/hse-bvk-boundary-audit-20261018/fresh-pair-20261108/continue-to14fs-20261112/README.md)。
- K16三幅值双步长对照54935/54936已齐；慢场54944为两幅/.01fs，54980另列常规胞10³控制，旧K22全失败。见[统一分析](../../../../analysis/alp-alas-cross-force-coefficients-20261009/ilp64-k16/README.md)。
- TF-PT-MATERIAL 新MoS₂短窗只覆盖早期开场；5.42fs相容门和暂停状态见[frontier](../../../../analysis/quasistatic-defect-theory/compensation-model-frontier-20261031.md)。
- GPU各材料、FP64、布局、步数和whole/step计时分别保留；build021待用户恢复后验证。见[对照矩阵](../../../../analysis/rt-code-maintenance/gpu-local/CPU-GPU-general-acceleration.md)。

- TF-FORCE-THRESHOLD：AlAs/GaP全K4两原子、初始1e-10、传播1e-7/1e-10；HfO₂/MoS₂逐原子同一步诊断另列；完成、截断和取消记录各按原生输出核对。[完整矩阵](../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/README.md)。
- TF-RT-MOVING-IONS：有限温回补H₂控制与MoS₂移动连接短窗/全ramp/接缝分别验收，电子流与总流分开比较。[有限温对照](../../../../data/rt-md-audit/20261119/temperature-fixes/REPORT.md)；[实验轨迹](../../../../analysis/alas-threshold-20261022/primitive-screen-20261120/mos2-finite-t-ey-ramp/moving-gauge-full/733798.mu01/README.md)。
- TF-BTO-BIAS-PROBE后继：125的候选力门与R0/RE谱、235的三档NVE可动离子20fs及终点接缝独立记录。[现行矩阵](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)。

- TF-BTO-BIAS-PROBE后继55086弱场四谱完成；.01构型谱55204使用已验力旧候选、共同96³；.10更新55178未过门，55214补场致力。[方案及数值门](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)。
- TF-RT-MOVING-IONS旧三档BTO失败→正式ILP64734333/4/5，原输入一致并记录rank RSS；MoS₂两初速已至85.04fs，734310–327制备/释放矩阵按每项验力门推进，超门分支跳过释放。[制备矩阵](../../../../submissions/primitive-force-threshold-screen-20261120/mos2-finite-t-ey-ramp/bias-preparation-20261124/submission.json)。

- TF-BTO-BIAS-PROBE中场四谱完成；强场原始构型谱完成但弛豫构型仍缺独立力门。
- TF-RT-MOVING-IONS三档20fs连续输出与19.99→20fs接缝分开核；原接缝失败保留，周期像修正三档通过，仅强场50fs续算获当前实施授权。[原矩阵](../../../../analysis/excitation-spectra/bto-bias-probe-20261030/history/kpoint-symmetry-20261030/PLAN.md)。
- TF-HSE-RI新增d8629ce9集成回归为固定离子、标量复RI、严格SCF/out_current2、2MPI；SOC不在该验收内。[测试表](../../../../analysis/full-field-subgroup/hse-exx-20261105/main-integration-20261202/README.md)。

- TF-SOC-FIXED-ION：Si2/4/6³及八原子小窗，PBE含力、HSE不验SOC力，full/reduced和四组native q2续算分别核；三路同资源计时不外推CoF₂。[主线矩阵](../../../../analysis/full-field-subgroup/soc-pauli-density-20261202/README.md)。
- TF-RT-HUBBARD：U=0回归、数学核和FeO U=5同场闭合分列，后者失败。[矩阵](../../../../analysis/rt-code-maintenance/history/rt-hubbard-current/REPORT.md)。
- TF-RT-SPINOR-FORCE：1/2/4MPI DMR/overlap、电偶极分项、静态/零场Si通过；有限场同态总力及SOC/MD待验。[回执](../../../../data/rt-spinor-hybrid-force/delivery.json)。
- TF-COF2-STATIC 采用 15 K 六原子固定结构、全 8×8×12 SCF 网格与 12×12×18 NSCF 网格加带边细化，比较 U_eff 为 1.36、3.00、4.00 eV 的静态结果。105 点对称约化对照未收敛。[静态矩阵与带边](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/README.md)

TF-COF2-STATIC 后继（12/7 审计）固定 15 K 六原子 R₀、U_eff=2.5 eV、Dojo/DZP；保存旧 105 点异常，并保留修复后官方/私有全 k 与约化比较。[静态验证](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/official-soc-dftu-fix-record.md)。

<a id="TF-COF2-RT"></a>

- **TF-COF2-RT** 固定 R₀ 的 SOC+U 实时对照。Day 1 比较同场方向、同窗 0.01 fs 暗/有场与全 k 短控；Day 2 以原生时钟、接受步和原生保存包检查，分列初态占据、跨步接缝、SCF、光谱以及光致磁性验证。[Day 1 对照](../../../../analysis/excitation-spectra/cof2-bias-photomagnetism/day1-rt/REPORT.md)；[Day 2 条件](../../../../submissions/cof2-bias-photomagnetism/day2-bias/submission-receipt.json)。

- **TF-SHG-IMAG-TIME** 先核同一离散能量与力，再核原生 relax→seed→RT、同场冷启动/慢升场和磁对称性全 BZ/约化。材料门分别保留 NaCl 5³ ±0.005 V/Å、Si₂ SOC+U、BTO 盲测和 CoF₂ 有场弛豫条件。[配对与下一门](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/symmetry/REPORT.md)。
- **TF-SNSE-DAY1** AB′ 八原子，面外 0/±0.03 V/Å，8/12/16 网格及 12 网格 +5 Å 真空，Dojo-SR/DZP8/PBE/100 Ry。逐点先 SCF、再 Berry、再矩阵和同偏振层谱。[输入与首筛口径](../../../../studies/autonomous-rt-research/snse-day1.md)。

- **TF-SHG-IMAG-TIME 后继**　NaCl 5³ 约化到 45/125 点和 15/50 串，负场三次中位 60.16→56.50 s。1e−8 介电附加差仍超 1e−5，1e−9 同支过门。尾段同机负/正场 184.25→63.66、262.27→68.25 s。Si₂ 修复后两个七步样本均保持固定原子，有限场仅恒等回退。[测量](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/symmetry/acceptance-measured.json)
- **TF-COF2-RT 后继**　.159 种子、[110] 偏置 0.05 V/Å、5.33 eV 泵，.177/.178 仅比较 0/30 fs 释放，电子步 0.01 fs、每 5 步算力、10 fs 保存。工程四帧验证与长轨验收分开。[起步检查](../../../../submissions/cof2-bias-photomagnetism/rt-mobile-533/startup-verified.json)
- **TF-SNSE-DAY1 后继**　固定构型补 x/y、反场与 5 Å 真空，D3(BJ) +0.10 V/Å 下先核 Sn1 x/z ±0.01 Å 差分，再核两种弛豫态及匹配 q48/q96。固定晶格末力分量 0.002801/0.002632 eV/Å 均低于 0.003。[力门](../../../../analysis/excitation-spectra/snse-bias-ferroelectric/vdw-relax/force-gate.json) · [终态](../../../../analysis/excitation-spectra/snse-bias-ferroelectric/vdw-relax/relax-final.json)

- **TF-COF2-RT 续段**　[0/30 fs 释放](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p5/resume40/trajectory/README.md)，每轨 10001 个电子时刻、2001 个离子时刻。延迟轨至 q3000 不动，q3005 最大位移分量 3.3371×10⁻⁸ Å。50–100 fs 每 10 fs 各核 775 项存档，[终点](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p5/resume40/snapshots/verified-10000.json)含 768 份波函数与四个 H/S 块。两轨程序和存档退出均为 0。
- **TF-TD10**　同资源、同存档、同输出比较含电流和力的完整推进，启动另列。CoF₂ 同轮次短窗、跨材料全网格两步与故障恢复分别判断。记录轮数、力差与回退，见[方案](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/TD10.md)。

- **TF-TD10 后继**　[P96](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/p96/README.md)五步传播、[单插槽交错对照](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/v4/paired/README.md)与[内存布局选优](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/socket51/README.md)分组。v0.5.1 的 Si16、双层 AlN 用相同本地内存策略重测，BTO20 复用 v0.5.0 同程序默认内存的三对数据，不能合为默认配置。[v0.5.4](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/v54/README.md)的 AlN 324 k 从 25 fs 续十步，开关预测 9.16/10.23 s，最大力差 1.24×10⁻⁷ eV/Å。试验版与正式版保持逐 k 占据、总电流、力约定和物理时间一致再比较。

- **TF-ALN-VELOCITY**　从 q2500 的电子态和相同零速核初态出发，关闭、仅投影子、投影子与 AO 相位三组共享实际轨迹、占据及场。主窗 0.01 fs × 200，短控 0.005 fs × 10，按相同物理时刻比较两种读出。[主窗结果](../../../../submissions/rt-code-maintenance/aln-velocity-current/final235/run-results.json) · [半步结果](../../../../submissions/rt-code-maintenance/aln-velocity-current/final235/smoke-results.json)
- **TF-TD10**　写盘故障 .4707/.4709 与恢复 .4708/.4710 成对，.4720 拒绝原地迁移。Si 势预测 q15→20 与连续轨迹对照。故意不收敛的 .4778/.4795 只保留 q0。[写盘与恢复](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/integrity/README.md) · [预测边界](../../../../analysis/rt-code-maintenance/shg-imagtime-parallel/pure-imaginary-time/cof2-mobile-cpu-20261214/night19/window/prediction/README.md)。AlAs 16³ 只测开场五步，4³ 的电流 2 不替代历史 16³ 的电流 1。
