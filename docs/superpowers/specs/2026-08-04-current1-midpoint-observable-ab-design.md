# current1 中点相位最小 A/B 设计

## 目的

在不改变实时传播、正交化和其他物理量时间层的前提下，单独检验
`out_current = 1` 的 DMK→DMR 相位时间层是否导致 AlP 算例中电流与
电极化导数失配。

本实验只回答“current1 观测接线是否为主要原因”，不预先认定中点或端点
观测在所有离散方案下必然正确。

## 科学基线

- ABACUS 3.11 beta7 定制谱系；
- 当前合并源码提交：`d10ab1b708e649858fde2a345eccbee63783e025`；
- 保留精确中点传播、占据态传播与 32 带占据子空间 Löwdin 正交化；
- 保留 HSE/sHG 相位修复及现有 erf/ramp/logistic 电场；
- 当前分支从 provenance 提交 `655a76487921ba76e13d5070f651abf352a92dab`
  派生。

## 唯一源码改动

只修改
`source/source_io/module_current/td_current_io.cpp` 中 current1 的两处
DMK→DMR 变换：

1. 总 current1；
2. 分 k 点 current1。

两处均由端点相位

```cpp
cal_DMR_td(td_p->get_phase_hybrid_end(), TD_info::cart_At_end)
```

恢复为中点相位

```cpp
cal_DMR_td(td_p->get_phase_hybrid(), TD_info::cart_At)
```

不得顺带修改：

- 实时传播器和哈密顿量时间层；
- SCF 输入密度或下一电子步传播态；
- 占据态传播、占据带数判断或 Löwdin 正交化；
- Berry-phase 电极化；
- current2、力及其他输出物理量；
- sHG 相位表、端点相位表或外场定义。

## 数学含义

项目采用简化混合规范，不引入原子轨道中心 `tau_u`。任意实空间矩阵量按

\[
X_k(t)=\sum_R e^{i[k+A(t)]\cdot R}X_R(t)
\]

变换。current1 为

\[
J_a(t)=-\frac{1}{\Omega}\operatorname{Re}
\sum_R\operatorname{Tr}\!\left[D_R(t)V^0_{a,R}\right].
\]

此次 A/B 只把构造 \(D_R\) 时使用的 \(A\) 从端点层恢复为既有中点层，
从而隔离 observable 的相位接线。current 不反馈传播，因此该改动本身不能
改变波函数或逐步累积到电极化。

## 本机 WSL 正式算例

执行环境改为本机 `WSL Ubuntu-22.04`，不使用 RT Studio 和服务器调度器。
复用现有 AlP 单台阶输入，完整演化 50 fs：

- `td_dt = 0.02 fs`；
- `md_nstep = 2500`；
- k 点：`8 × 8 × 8`；
- `nbands = 32`，固定占据；
- `scf_thr = 1e-8`；
- 其余结构、赝势、轨道、电场和并行参数与现有 50 fs 对照完全一致。

已知对照输入摘要：

- INPUT SHA-256：`c40c40d6b9d85c5a709e8694e62f9bcf275ddca546b914a19b5abc2db73406eb`；
- KPT SHA-256：`109809520b985be1c11ea431401f5420916fbd8dc4ca81bdd6cad1215336f659`。

正式启动前必须在 WSL 再次核对实际输入摘要；不一致则停止，不得把任务
称为严格 A/B。

## 验证与判据

实施后依次完成：

1. 静态差异审计：源码差异只能包含上述两个调用点及必要版本说明；
2. 构建和相关单元测试；
3. 短程 smoke test，确认 current、P、Löwdin 日志均正常产生；
4. 运行完整 50 fs；
5. 与端点 current1 版本和旧 full-band Löwdin 对照比较：
   - `J(t)`；
   - 缩放后的 `dP/dt`；
   - 平台期偏移、峰值、相关系数和残差；
   - `P(t)` 与 Löwdin 诊断。

关键隔离判据：新旧 observable 版本的传播态、`P(t)` 和 Löwdin 结果应在
可复现数值误差内一致；主要变化只能出现在 current1 输出。若 `P(t)` 也发生
系统性变化，应判定实验没有保持单变量，先查实现或输入，不能直接作科学结论。

## 版本与可追溯性

- 设计、实现分别形成独立 Git commit；
- 新分支推送到私有 GitHub，并核对远端完整 SHA；
- 正式构建前工作树必须 clean；
- 记录 WSL 编译环境、二进制路径及 SHA-256；
- 记录实际运行目录、INPUT/KPT/二进制 SHA-256；
- `OUT.ABACUS`、波函数和生产输出不提交 GitHub。
