# 保守子群可审查基线

本阶段只整理现有实现，不开发波函数恢复、EDMK/力、完整时间依赖 sewing、多 MPI 或 HSE。此文件是审查入口，不是正式发布声明。

## 版本身份

- 仓库：`git@github.com:memii-x/abacus-periodic-current-debug-lineage.git`。
- 分支：`feature/rt-field-symmetry-response-pbe`；基础 HEAD：`c7606336cbac84f9ab50c2f25efea797dfa4a2dd`。
- 用户选择的 Nexc 祖先：`cadbc5ca2ced7f9f67c15aee62de24c2837dd0b4`；本轮 `git merge-base --is-ancestor cadbc5c HEAD` 返回0。
- 候选仍为 HEAD 加未提交改动，不是 clean commit；本轮未暂存、提交、推送或拆分历史。
- 本轮只读 `git ls-remote` 因 GitHub SSH banner 超时失败，不能重新确认远端 tip。历史核对不能冒充本轮核对成功。
- 最终本地构建 SHA-256：`8CCF1B3689ACF3060570C6AA11DA47D5B5998F3850BCA389E65A5ACA2C9225A1`；MoS2 优化计时程序是另一冻结 SHA `478B5B1239BE557C04F1EF4C7F2614B2899A1165810CFFBF1EFE428E4C552FE4`。

项目外层 `results/shg_static_subgroup_perf_20260903/review-baseline.json` 记录改动文件的 SHA-256、Git 和程序身份；`submissions/shg_static_subgroup_perf_20260903/review_baseline.py --check` 检测漂移。清单不是完整源码备份，不能替代 commit。

## 分层与审查顺序

表中源码路径相对于 `source/`；不能把整份工作树 diff 统称为“性能优化”。

|层|文件/符号|审查内容|
|---|---|---|
|A：功能|`source_cell/module_symmetry/field_symmetry.*` 与对应测试|保场操作加 AO 中心场向投影不变筛选；分数坐标经晶格转笛卡尔，含斜晶胞测试|
|A/D 混合|`source_esolver/esolver_fp.cpp` 的 `before_all_runners`|保留子群筛选和 `taud` 修复；另含 FULL forensic 门控，不能整文件归为纯功能|
|A：输入|`source_io/module_parameter/read_input_item_tddft.cpp`|sHG `td_stype=2` 守卫；固定离子、单MPI、无Berry/SOC、`nspin=1/2` 等限制不解除|
|A/B/D 混合|`source_lcao/module_rt/td_kpoint_symmetry.cpp/.h`|M0 与当前 A 相位共轭、原网格顺序、星权重和 DMK→DMR；静态缓存/工作区；forensic shifted-k 旁路|
|B：独立 IO 优化|`source_io/module_energy/write_eig_occ.cpp`、`source_io/test/write_eig_occ_test.cpp`|普通换行替代逐行 flush；完整字节 golden 与 append/truncate；不改传播或输出数值|
|B：缓存支撑|`source_lcao/module_ri/module_exx_symmetry/{symmetry_rotation,irreducible_sector}.{cpp,h}`|M0 const getter、重新初始化清理以及底层返回晶格/逆操作/BvK 状态|
|C：测试|同目录 `test/{CMakeLists.txt,symmetry_rotation_test.cpp,td_kpoint_symmetry_cache_test.cpp}`|CMake 链接、重复恢复、不同A、双spin、星归一化、forensic绕过及禁用清理|
|D：历史诊断|`source_esolver/esolver_ks_lcao_tddft.cpp`|约千行新增主要为取证；匿名 helper、runner、predictor、after_scf、weight_dm_rho 取证块与正常流程分开审查；正常启用日志也有修正|
|D：电流消费者取证|`source_io/module_current/td_current_io.cpp`|首个非零A处 DMK/复数DMR导出；不改电流收缩公式|
|E：文档|`docs/advanced/input_files/` symmetry相关说明和 `docs/parameters.yaml`|当前支持sHG、力尚未验收；本轮补齐 YAML 中仍写“不支持 hybrid gauge、已恢复力”的旧说明|

历史诊断代码本轮未删除、搬移或抽取。因此已测 C++ 不因整理改变；这是分层审查候选，不是已物理拆分的生产分支。源码内未跟踪的 `worktrees/` 是其他工作树，明确排除，不移动、不纳入候选。

## 诊断与正常运行边界

- `ABACUS_TD_SYMMETRY_FORENSIC=DMK`：矩阵/相位/overlap 诊断及 DMK 输出。
- `ABACUS_TD_SYMMETRY_FORENSIC=DMR`：密度及电流消费者的 DMR 导出。
- `ABACUS_TD_SYMMETRY_FORENSIC_FULL=1`：完整网格自 sewing/predictor/时间层诊断，影响网格选择。
- `ABACUS_TD_SYMMETRY_FORENSIC_STATIC_SEWING=1`：FULL 诊断内部选择保守子群。
- `ABACUS_TD_SYMMETRY_SEWING_A` 非默认值：改变恢复的 shifted-k 诊断路径，不只是日志。

这些不是正式 INPUT 接口。正常运行清除全部 `ABACUS_TD_SYMMETRY_*`；诊断计时不能混入正常基线。one-shot 静态标记不保证同进程多次任务的取证生命周期。完整 sewing 的探索 helper 不等于生产公式验收。

## 证据与缺口

- 主程序已构建；三个聚焦 CTest 目标19用例通过，详细记录见项目外层 `results/shg_static_subgroup_perf_20260903/verification.md`。
- 同目录 `README.md` / `comparison.json` 为 MoS2 四组实测；当前是工程误差范围验收，不是严格DMR/rho阈值的一般材料证明。
- 力保护仍存在；`restore_edmk` 函数存在不等于整条流程验收完成。
- 未覆盖 active initialize 更换结构、MPI分布、移动离子、HSE及Berry；缓存映射检查不比较结构/坐标/分布身份。
- 输出测试不覆盖多MPI与 `out_alllog=true` 组合。Debug/WSL单轮计时不能泛化为Release集群速度。
- `git diff --check` 不等于完整治理审核。现有治理脚本默认不检查未暂存工作树，不能用默认空检查声称全部通过。诊断代码的全局依赖、静态状态、模块归属仍待正式合并审查。

## 提交边界（建议，未执行）

先审独立本征值缓冲，再审保守子群/sHG边界及测试，然后审缓存支撑；历史取证单独标明。混合文件按 hunk 划分，不机械按文件拆分提交。拆分后的可运行版本需重新构建/验证，不能继承整体工作树的二进制身份。

用户明确要求后才暂存、commit、push及核对远端SHA；正式计算需从已同步clean源码重建并登记二进制与INPUT哈希。本阶段没有发布源码包或把本地探索运行升级为正式计算。
