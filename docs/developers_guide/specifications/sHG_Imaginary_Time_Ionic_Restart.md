# 固定晶胞有限场弛豫的电焓、离子接受态与续算

## 同一分支上的力和能量

对固定晶胞、均匀全网格和绝缘占据子空间，采用[有限场电焓](https://arxiv.org/abs/cond-mat/0205633)的符号约定。这里的电子场能由 sHG 的离散输运和 AO 偶极算符给出，具体离散式见[虚时求解器说明](sHG_Imaginary_Time_Gate_1.md)。在原子单位下，

$$
\mathcal F=E_{\mathrm{mat}}+\mathcal F_{\mathrm{el,field}}-
\sum_I Z_I\mathbf E\cdot\mathbf R_I,
\qquad F_{I\alpha}=-\partial_{R_{I\alpha}}\mathcal F .
$$

`SHG_IMAG_TIME` 的 `energy_ha` 为总电焓，等于 `material_ha`、`field_ha`（仅电子场能）和 `ionic_field_ha` 之和。优化器内部能量用 Ry，力用 Ry/bohr。位移差分必须比较同一分支的总电焓。零场初猜留下的势差修正不适用于重新构造的有限场态。

网格上的径向轨道值和导数取自同一个三次样条。能量插值使用端点值和斜率构造 Hermite 多项式，力直接对这个多项式求导。`shg_imag_time` 静态路径和读取其种子的实时入口使用这一网格，普通 LCAO 保留原有插值。对比时应保持赝势、轨道文件、积分网格、泛函及占据参数一致。导数自洽不能代替网格收敛测试。

## 周期相位与离子试探

每条有效闭合 k 串保存其排序后的 Wilson 本征相位。若前一组相位为 $\theta$，新组某张可用对数图上的相位为 $\phi$，连续路径用
$w=\operatorname{round}[(\sum\theta-\sum\phi)/(2\pi)]$
选择相邻的总相位，再按共同切口的循环排序恢复各本征相位。离子移动、进程重启及电子试探跳过切口时沿用这一规则。要求相邻点能明确选取最近的相位延拓。遇到奇异占据重叠或无法辨认的相位仍应缩步。独立冷启可选择不同的极化分支，差值不能直接解释为材料能量差。

固定晶胞的 `relax_method bfgs` 保存最后一次接受的分布式波函数与相位。拒步时恢复两者，下一次在新重叠矩阵上正交化并重建密度、哈密顿量和 Hubbard 占据。若上次试探的位移为 $s$，基点梯度为 $g$，电焓升高 $\Delta\mathcal F$，二次插值的步长比例为
$-g^Ts/[2(\Delta\mathcal F-g^Ts)]$。
这里 $g^Ts$ 与能量同量纲，可对照 [Quantum ESPRESSO 的 BFGS 实现](https://gitlab.com/QEF/q-e/-/blob/qe-6.4/Modules/bfgs_module.f90)。信赖半径限制拟牛顿步的上界。连续触及下限时从基点沿力重试，仍上升则减半。用完离子步数仍按未收敛报告。

中间几何默认只需一次满足残差、密度和适用的 Hubbard 占据门。严格端点默认连续两次，显式 `shg_imag_consecutive` 在所有阶段生效。线搜索耗尽和电子步数耗尽使用相同的近似停机条件，只允许在弛豫内恢复并复核最后接受态。`[APPROX_CONVERGED]` 不发布严格实时种子。

## 从有限场状态续算

原算例用 `out_wfc_lcao 2`、`out_app_flag 0`。每步留档可设 `out_freq_ion 1`。新进程使用独立的输出目录，从同一份快照复制 `STRU_RE` 到 `STRU` 并保留对应的 `WFC/` 和元数据。静态 INPUT 在原场强和同一 k 网格下增加

```text
init_wfc file binary
read_file_dir ../previous/OUT.FIELD/
```

- 严格态由 `SHG_IMAG_SEED` 与 `g1` 波函数组成。只有它可用于实时种子。静态续算也可用 `SHG_IMAG_RESTART` 与编号 `gN` 的中间态，文件首行记录从零计数的离子步，$N=\mathrm{step}+1$。编号波函数按输出频率生成。
- 静态读入允许固定晶胞上的小位移。实时入口仍核对原几何，种子只证明电子态满足严格门。离子是否收敛应另看原生日志。续算重建 BFGS 历史。
- 旧版 V1 文件没有逐串相位记录时仅能提供电子初猜，读入会提示重新选支。历史电焓无法仅从 `STRU_RE` 或总能唯一恢复。对照两条路线时从同一个已记录的参考态出发。
