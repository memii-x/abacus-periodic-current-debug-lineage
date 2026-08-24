# TD 同-frame 占据子空间投影脚本

脚本：`td_projection_excitation.py`

## 为什么没有直接修改官方旧脚本

官方 `tools/02_postprocessing/rt-tddft-tools/projection.py` 可作为早期实现参考，
但其定义和本项目当前数据路径不一致：

- 参考态直接取零场 step-0 波函数，没有重建端点 `A_end` 下的同-frame 参考；
- overlap 由轨道文件另行计算，没有复用程序实际输出的 `S(R)` 及 hybrid-gauge 相位；
- 读取低精度文本 WFC，而本项目输出全精度二进制端点 WFC；
- 逐带计算投影人口，不构造对占据带内幺正旋转不变的子空间 trace；
- 没有复用 ABACUS 的精确 active-band mask，也没有完整的正交性、Hermiticity、
  奇异值边界和粒子数诊断。

因此新脚本只借鉴其 WFC/overlap 投影的基本结构，核心按当前同-frame 定义重写。

## 输入

计算必须使用：

```text
out_td_projection_data   1
```

并生成：

- `td_projection_ref_hrs1g1_nao.csr`：含完整 HSE Fock（若使用 HSE）的零场 `H(R)`；
- `td_projection_ref_srs1g1_nao.csr`：零场 `S(R)`；
- `td_projection_snapshots.dat`：端点时间、`A_end`、`E_end` 和 occupation threshold；
- `WFC/wfk*g*_nao.dat`：所选端点的全精度二进制复数 NAO 系数。

当前脚本明确限制为 `nspin=1`、整数占据绝缘体。金属、有限温度和分数占据
需要另行定义 occupation-weighted projector，不能静默套用本公式。

## 运行

在服务器分析环境中：

```bash
python3 utils/td_projection_excitation.py /path/to/case --workers 8 --plot
```

脚本默认将每个 worker 的 BLAS 线程数限制为 1，再按 k 点多进程并行，避免
`workers × BLAS threads` 过度占用节点。如确有需要，可在启动前设置
`TD_PROJECTION_BLAS_THREADS` 覆盖。

先做少量 k 点冒烟检查：

```bash
python3 utils/td_projection_excitation.py /path/to/case \
  --k-indices 1-8 --workers 1 --save-singular-values
```

局部 k 点结果只标记为诊断，不能当成全布里渊区激发电子数。

## 输出

默认写入 `OUT.ABACUS/td_projection_analysis/`：

- `td_excitation_total.csv`：每个 snapshot 的总激发电子数与最大诊断误差；
- `td_excitation_k.csv`：逐 k 点贡献、奇异值范围、正交性与 Hermiticity 误差；
- `td_excitation_singular_values.csv`：仅在 `--save-singular-values` 时生成；
- `td_excitation_provenance.json`：定义、相位、阈值和输入来源；
- `td_excitation_total.png`：仅在 `--plot` 时生成。

脚本严格使用 ABACUS 端点折叠相位：

```text
exp(i * (2*pi*k_direct.R + A_end.R_cart_bohr))
```

active band 判据与传播代码完全一致：

```text
abs(wg[k, band]) > occupation_threshold
```

若 active span 内存在空带，该带不会进入 TD 子空间；参考广义本征问题会解到
最高 active band，再选择相同的非连续 band mask。

脚本先报告原始 TD Gram 误差，然后用
`C_td (C_td^H S C_td)^(-1/2)` 构造完全相同子空间的规范正交基再计算主角度。
这一步只消除列归一化/列混合造成的数值漂移，不会消除真正泄漏到参考占据
子空间之外的分量；原始 `td_orth_error` 和 Gram 本征值范围仍保留在 CSV 中。
默认只在原始 Gram 误差超过 `1e-4` 时停止；可用 `--orthonormality-tol`
调整这个保护阈值，但不应通过盲目放宽阈值掩盖传播不稳定。

主激发数不直接用两个近似大数相减，而是构造参考占据子空间外残差
`R=C_td-C_ref(C_ref^H S C_td)`，计算 `Tr(R^H S R)`；
`Nocc-Tr(M^H M)` 只作为 CSV 中的独立交叉核验值。

## 最低验收

正式使用结果前至少检查：

1. `reference_orth_error` 与 `td_orth_error` 小于设定阈值；
2. folded `H/S` 的 Hermiticity 误差小于阈值；
3. `sigma^2` 没有显著超出 `[0,1]`；
4. 全 k 点占据电子数与体系价电子数一致；
5. 零场传播给出数值零基线；
6. 同一物理态的子空间内随机幺正旋转不改变总激发数。

