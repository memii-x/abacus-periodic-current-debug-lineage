# beta7 sHG 端点 overlap Löwdin 修复设计

## 背景与问题定位

`270d5fb94` 的原生时间层分布式 Löwdin 已使用当时传播终点的
`s_mat`，其科学结论不在本修复的否定范围内。`b925a3b36` 引入了
sHG 精确中点构造：上一端点和当前端点的裸 `H_R/S_R` 慢变量在实空间
平均，并统一用 `A_{n+1/2}` 的精确快相位折叠成传播矩阵。该提交移植时
遗漏了 `source.zip` 中与之配套的端点 overlap 重折叠，使传播后的
Löwdin 仍收到传播用的 `S_{n+1/2}`。

当前错误约束为

\[
C_{n+1}^{\dagger}S_{n+\frac12}C_{n+1}=I,
\]

正确约束应为

\[
C_{n+1}^{\dagger}S_{n+1}C_{n+1}=I.
\]

## 修复范围

从 `655a76487921ba76e13d5070f651abf352a92dab` 派生，不合并实验性的
`71b6606ab` current1 中点观测改动。

1. 传播器继续使用相互匹配的中点矩阵

   \[
   H_{n+\frac12},\qquad S_{n+\frac12}.
   \]

2. `evolve_elec` 在 sHG 复数 LCAO 路径向 `evolve_psi` 提供裸
   `H_R/S_R`、当前 k 点、`cart_At_end` 和 `phase_hybrid_end`。
3. `evolve_psi` 以这些参数独立折叠 `S_{n+1}` 和 `H_{n+1}`：现有占据态
   分布式 Löwdin 使用 `S_{n+1}`，传播后能带能量使用 `H_{n+1}`。非 sHG
   或无法取得端点折叠参数的路径保持原行为。
4. 临时端点矩阵使用 RAII 容器，单次调用结束即释放，不能跨电子步累积。
5. 不改变传播器阶数、SCF、占据带选择、current 算符或输出格式。

## 时间层约束

传播后保存和输出的状态记为 `C_{n+1}`。所有端点物理量统一使用
`A_{n+1}`：

\[
D_R[C_{n+1},A_{n+1}],\quad
J[C_{n+1},A_{n+1}],\quad
P[C_{n+1},A_{n+1}],
\]

力、能带能量和相关 overlap/Hamiltonian 折叠也使用端点相位。只有传播器
内部使用 `A_{n+1/2}`。若未来需要中点电流，必须先构造一致的中点状态，
不得把端点 `C_{n+1}` 与中点相位直接混合。

## 实现边界

采用师兄 `source.zip` 已验证的 `EndFoldArgs` 边界，同时传递裸 `H_R/S_R`
以及端点相位。结构有效性必须同时检查 `H_R`、`S_R`、端点相位表和 k 点
数据。折叠沿用现有 `folding_HR_td` 以及当前矩阵布局判断，确保与分布式
`h_mat/s_mat` 的本地布局一致。

当前正式 CPU MPI/OpenMP 路径采用上述端点折叠。tensor/GPU 传播路径尚未
接入等价的端点分布式折叠，因此 sHG 与 tensor 同时启用时必须明确退出，
不得静默退回中点矩阵并产生科学上错误的结果。

## 验证标准

- 相关 RT 单元测试通过；
- sHG 测试中明确验证 Löwdin 输入使用 `cart_At_end/phase_hybrid_end`；
- 验证后满足
  `max|diag(C^dagger S_end C)-1| < 1e-10` 与
  `max|offdiag(C^dagger S_end C)| < 1e-10`；
- 多电子步短程测试退出码为零，常驻内存不随步数线性增长；
- current、密度矩阵、Berry 极化和力的代码审计均保持端点相位；
- 正式版本必须提交并推送 GitHub，远端 SHA 核对一致后才能在 125 编译和
  提交正式 AlP 单台阶任务。

## 不包含内容

- 不采用 `71b6606ab` 的 current1 中点相位；
- 不修改 `270d5fb94` 的分布式 Löwdin 数学算法；
- 不在本次修复中实现 CFM4、Endpoint-A 或新的中点可观测量。
