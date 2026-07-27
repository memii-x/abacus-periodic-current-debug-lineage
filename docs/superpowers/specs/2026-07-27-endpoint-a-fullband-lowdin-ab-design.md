# Endpoint-A 与全带 Löwdin 组合 A/B 设计

## 目标

在已验证的 `f086efe + endpoint-S full-band Löwdin` 传播版本上，仅改变
TDDFT Hamiltonian 使用的矢势时间层，使保存的 `TD_info::cart_At` 表示电子步
端点 \(A_n\)。保持 `current_tot.txt` 的 current1 观测公式和输出调度不变，
从而隔离检验：

\[
\text{endpoint-A 传播时间层}
+
\text{endpoint-}S\text{ 全带 Löwdin}
\]

相对于现有“原矢势时间层 + 全带 Löwdin”的影响。

## 可复现基线

- 科学母版谱系：`f086efed7`。
- 全带 Löwdin 基线提交：`2cab0f7cf`。
- 隔离分支：`codex/current1-endpoint-a-lowdin-f086-20260727`。
- 历史 endpoint-A 参考实现：
  - helper/test：`7f3e058d`；
  - 生产接线：`af7a020d`。

分支必须从 `2cab0f7cf` 建立，不能从带有相干中点观测代码的
`808eee7ed` 建立。

## 行为修改

1. 在 `H_TDDFT_pw::update_At()` 中一次性应用完整的缓存增量：

   \[
   A_n=A_{n-1}+\Delta A_n.
   \]

   不再在更新函数入口和出口各加一半增量。

2. 应用增量后清零 `At_laststep`。
3. restart 时把保存值解释为已完成端点，不再退回一个电子步。
4. restart 读取中不再额外翻转缓存增量符号。
5. 保留 propagator 对相邻端点 Hamiltonian 的既有组合逻辑；本实验只改变
   Hamiltonian 构造时看到的 \(A\) 时间层。

## 保持不变

- 每次初始 SCF 迭代和 RT 自洽迭代继续执行 endpoint-\(S\) 全带对称
  Löwdin：

  \[
  C\leftarrow C(C^\dagger S_{\rm end}C)^{-1/2}.
  \]

- 正交化后的 \(C\) 继续用于密度、Hamiltonian、自洽循环和下一电子步。
- `td_current_io.cpp`、`current_tot.txt` 与 current1 物理算符不修改。
- 不生成或使用 `current_coherent_midpoint.txt`。
- `out_current_components=1` 仅保留既有分项账本和诊断，不改变总电流定义。

## 验证

1. endpoint-A helper 单元测试覆盖初态、完整增量和恒定场端点序列。
2. 既有 full-band Löwdin 单元测试继续通过。
3. 两步 smoke 检查：
   - 正常退出；
   - 仅产生标准 endpoint `current_tot.txt`；
   - 不产生 `current_coherent_midpoint.txt`；
   - 修正后 \(C^\dagger S_{\rm end}C-I\) 保持在容差内。
4. 正式 WSL A/B 使用与 full-band Löwdin 基线相同的 MoS2 输入：
   - PBE、sHG、erf \(y\) 场；
   - \(12\times12\times1\)；
   - `td_dt=0.01 fs`；
   - 2500 步；
   - 2 MPI × 6 OpenMP，共 12 个逻辑核心。

## 判据

与
`mos2-current1-fullband-lowdin-f086-dt0010-k1212x1-2500-20260726`
比较：

- \(J_y\) 主峰与平台 shift；
- \(P_y\) 和缩放后的 \(dP_y/dt\)；
- \(J_y\)–\(dP_y/dt\) 相关系数及残差；
- Löwdin 修正前后 metric；
- 不把 current observable 的任何变化混入结论。
