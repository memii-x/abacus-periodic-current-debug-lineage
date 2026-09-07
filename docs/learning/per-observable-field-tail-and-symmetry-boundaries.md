# 场尾参数与对称性验收边界

## 1. 场尾参数要逐观测量标定

对平台均值非零的物理量 $O$，使用

$$
R_O=\frac{\operatorname{ptp}(O_{\rm plateau})}
{|\langle O_{\rm plateau}\rangle|}.
$$

对平台均值接近零的电流 $J_y$，分母改为全时窗主响应尺度：

$$
R_J=\frac{\operatorname{ptp}(J_{y,{\rm plateau}})}
{\max_{t\in[0,T]}|J_y(t)|}.
$$

不能用极化或场谱代替Mo/S原子力和电流的单独验收。MoS₂现有`c=.001/.01`两点只支持工程插值/外推：DeltaPy和Mo力把千分之一放在`c~1e-3`，而S力和Jy推向`c~1e-4`。因此

$$
10^{-4}\le c\le10^{-3}
$$

只是当前可辩护的工作区间，不是收敛证书。最有区分度的下一步是固定其他物理量，直接测`c=1e-4`并优先检查S力与 $J_y$。

## 2. 对称性“通过”必须指明scope

保守static-sewing子群在固定离子、PBE/PBEsol、单MPI下可以先闭合

$$
D_K^{\rm rep}\to D_K^{\rm full}\to D_R\to J,F.
$$

sHG overlap-force的兼容路径是恢复并按star权重分裂full-BZ DMK，然后调用既有`cal_foverlap_rt`。这不等于已定义新的sHG EDMK/EDMR，也不授权把完整晶体点群的`forceSymmetry`投影到有限场结果。

短程full/reduced A/B中的舍入量级一致只支持该binary、该结构、该并行布局与该时窗。dirty源树和单次Debug时序不可升级为正式发行、稳定加速比或HSE/多MPI/移动离子/Berry验收。

## 3. 多平台与步长外推

一个场扫可作为一个包含多平台的任务，但每个平台必须独立取窗和验收。定量二阶外推需固定连续场、初态、结构、物理时窗及其他数值参数，并用 $h,h/2,h/4$ 检查

$$
R=\frac{O_h-O_{h/2}}{O_{h/2}-O_{h/4}}\to4.
$$

两个步长、一个比值的好拟合或单一平台均值不能代替整条轨迹的收敛验收。
