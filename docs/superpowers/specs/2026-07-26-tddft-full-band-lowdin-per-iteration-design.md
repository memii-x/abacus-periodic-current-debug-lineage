# RT-TDDFT 全能带 Löwdin 正交化逐迭代 A/B 设计

日期：2026-07-26

## 1. 目标与边界

本实验用于检验周期体系 RT-TDDFT 中传播轨道的非对角度量误差是否会反馈到直接电流并造成平台 shift。

科学母版保持为当前可追溯分支：

- 仓库：`/home/zya/opt/abacus-patched/current-overlap-metric-legacy-f086-20260726/source`
- 分支：`codex/current1-endpoint-normalization-f086-20260726`
- 已有基线提交：
  - `f086efe`：服务器 `f09748a + 用户未提交 erf/sHG 补丁` 的正式快照
  - `69251a36b`：current1 物理算符分项账本
  - `43da3627e`：终点 overlap 逐带归一化
  - `04a3a64af`：占据分块 overlap 诊断

本实验不重新调查 HSE/sHG 输入密度相位，不修改 current1 算符分项，不改变电场物理参数，也不从官方 `2257279b` 源码树构建科学二进制。

## 2. 当前行为

传播完成后，当前 `norm_psi` 计算

\[
M=C^\dagger S_{\mathrm{end}}C,
\]

然后构造纯对角校正

\[
D_{nn}=\frac{1}{\sqrt{\operatorname{Re}M_{nn}}},\qquad D_{mn}=0\;(m\ne n),
\]

并执行

\[
C\leftarrow CD.
\]

该过程是逐带归一化，不是轨道间正交化。它能把对角范数误差压到机器精度，但保留非对角 \(M_{mn}\)。

当前 MoS₂ 算例包含 53 个 NAO 基函数、23 条传播能带、13 条初始占据带、10 条零权重空带和 \(12\times12\times1\) 共 144 个 \(k\) 点。

## 3. 已选方案

第一版采用每次内部 SCF 迭代执行一次全 23 带对称 Löwdin 正交化。该选择有意允许占据带与零权重空带之间发生由数值误差决定的小量修正混合，以进行最强的因果 A/B。

不采用以下替代方案：

- Cholesky 正交化：虽然更快，但依赖能带顺序，不适合作为第一轮科学定位。
- 每个完成电子步只正交化一次：留作问题坐实后的性能优化，第一版不使用。
- 只正交化占据块：不能严格保证全部 23 带的 \(M=I\)，不符合本轮实验目标。

## 4. 数值算法

每个 \(k\) 点、每次 SCF 迭代按以下步骤处理：

1. 使用实际终点 overlap 构造
   \[
   M=C^\dagger S_{\mathrm{end}}C.
   \]
2. 消除浮点反 Hermitian 噪声：
   \[
   M\leftarrow\frac{M+M^\dagger}{2}.
   \]
3. 求 Hermitian 本征分解：
   \[
   M=U\Lambda U^\dagger.
   \]
4. 若 LAPACK/ScaLAPACK 求解失败，或任一本征值不是有限正数，立即终止。
5. 若
   \[
   \lambda_{\min}\le 10^{-12},
   \]
   视为轨道块病态或线性相关，立即终止；不通过截断本征值继续运行。
6. 构造
   \[
   X=U\Lambda^{-1/2}U^\dagger
   \]
   并更新
   \[
   C\leftarrow CX.
   \]
7. 重新计算
   \[
   M_{\mathrm{post}}=C^\dagger S_{\mathrm{end}}C.
   \]
   若
   \[
   \max_{mn}|(M_{\mathrm{post}}-I)_{mn}|>10^{-10},
   \]
   立即终止。

对称 Löwdin 变换同时完成归一化与正交化，因此不再叠加旧的逐带对角缩放。

23 阶度量矩阵采用根进程 LAPACK Hermitian 对角化并在 BLACS 网格内分发校正矩阵。该实现避免为小矩阵新增复杂的分布式本征求解路径。

## 5. 调用位置与数据流

### 5.1 RT 传播迭代

每次内部 SCF 迭代的数据流为：

\[
\text{CN 传播得到原始 }C
\rightarrow
\text{全 23 带 Löwdin}
\rightarrow
\text{计算带能}
\rightarrow
\text{重建密度}
\rightarrow
\text{SCF 收敛判断}.
\]

实现上以全 Löwdin 替换 `norm_psi` 中原来的纯对角校正，因此与现有传播路径位于同一时间层，使用相同的实际终点 \(S_{\mathrm{end}}\)。

### 5.2 初始 SCF

第一次正常广义本征求解后，也对全部 \(k\) 点调用同一正交化函数，并用修正后的 \(C\) 重新构造密度。这样从第一次进入 RT 传播前开始，所有参与密度构造的轨道都满足 \(C^\dagger SC=I\)。

广义本征求解理论上已经返回 \(S\)-正交轨道，因此初始修正应接近恒等变换；初始投影前后指标仍必须记录。

### 5.3 后续状态和可观测量

以下对象均使用正交化后的 \(C\)：

- 本次 SCF 的密度矩阵与实空间密度；
- 收敛后的 `psi_laststep`；
- 下一电子步传播输入；
- `current_tot.txt`；
- `current_tot_components.txt`；
- Berry 极化；
- 终点 overlap 诊断。

## 6. 诊断与输出

新增逐电子步、逐 SCF 迭代的 Löwdin 诊断文件，至少包含：

- 电子步编号；
- SCF 迭代编号；
- 投影前最大对角偏差；
- 投影前最大非对角元；
- 投影后最大对角偏差；
- 投影后最大非对角元；
- \(\lambda_{\min}\)；
- \(\lambda_{\max}\)；
- 校正矩阵相对恒等矩阵的最大偏差；
- 最坏 \(k\) 点索引；
- Löwdin 处理累计耗时。

继续保留：

- `overlap_metric_endpoint.txt`
- `current_tot.txt`
- `current_tot_components.txt`
- 正常能量与 SCF 迭代输出

现有分项账本闭合检查不得退化。

## 7. 测试

### 7.1 单元测试

1. 对复数、正定、带非对角误差的 \(M\) 验证投影后 \(M=I\)。
2. 已经正交的输入保持不变到浮点容差。
3. 纯对角 \(M\) 的结果与旧逐带缩放一致。
4. 非正定、非有限或 \(\lambda_{\min}\le10^{-12}\) 的输入必须失败。
5. 验证复 Hermitian 化和校正矩阵的 Hermitian 性。

### 7.2 真实 smoke test

在 WSL 使用当前 MoS₂ PBE sHG erf 输入运行两步测试，确认：

- 初始 SCF 后 \(M-I\) 达到机器精度；
- 每次传播 SCF 迭代后 \(M-I<10^{-10}\)；
- current1 分项账本继续闭合；
- 无 LAPACK、MPI、NaN 或密度构造错误；
- SCF 能正常收敛。

## 8. 正式 A/B

第一轮正式任务使用：

- 本地 WSL；
- 12 个逻辑核心，计划为 2 MPI × 6 OpenMP；
- \(dt=0.01\) fs；
- 总物理时间 25 fs；
- 2500 个电子传播步；
- 与既有 \(dt=0.01\) fs endpoint-normalization 结果保持相同的体系、基组、\(k\) 点、电场和输出条件。

INPUT 从既有 \(dt=0.01\) fs 物理基线复用。若由其他时间步输入派生，必须按 `preserve_physical_time` 同步缩放步数表示的场中心和边界；不能只修改 `td_dt`。

提交前记录：

- 科学母版与新实现 commit；
- Git dirty 状态；
- 二进制绝对路径和 SHA-256；
- INPUT diff；
- MPI/OpenMP 配置；
- 运行目录和启动时间。

## 9. 成功标准

数值成功：

- 全部已接受迭代投影后 \(\max|M-I|<10^{-10}\)；
- 无 SCF 退化、NaN、非正本征值或账本闭合失败；
- 新增正交化开销得到实际计时。

科学判据：

- 与相同 \(dt=0.01\) fs 的 endpoint-normalization 基线比较平台 shift、峰值和分项；
- 若平台 shift 明显下降，支持非对角正交误差会反馈到直接电流；
- 若 \(M-I\) 达到机器精度但 shift 基本不变，则剩余误差主要不由非对角正交性决定，应继续检查传播度量输运或 current observable；
- 无论结果是否改善，都不能仅凭这一项 A/B 断言完整传播算法已经物理正确。

## 10. 后续但不属于本轮

若全 23 带逐迭代 Löwdin 显示明确收益，再评估：

- 每个完成电子步只正交化一次；
- 占据子空间保持的分块正交化；
- Cholesky 或其他低成本实现；
- \(dt=0.005\) fs 的确认任务；
- 更广泛体系、基组和 \(k\) 点验证。
