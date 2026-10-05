# 占据子空间、正交化与规范自由度

在非正交基中，传播轨道应满足 \(C^\dagger S C=I\)。数值传播会产生漂移，Löwdin 正交化可作为强诊断和稳定手段；但“把所有已求出的能带都正交化”并不天然等于正确的物理修复。

固定整数占据的绝缘体中，密度由占据子空间决定。电子激发并不要求把初始时刻所有零占据带都作为独立轨道传播：占据轨道本身可以在完整基组中演化。由此得到的 occupied-only 路线，是“完整基组表示 + 只维护活动的占据列”，它不同于简单把 `nbands` 截成占据数；后者还可能改变本征求解空间和初始化过程。

等占据子空间内，对轨道做右酉旋转不改变密度。因此 symmetric Löwdin 与 Cholesky-QR 等修复若作用在同一个等占据块上，可以只差规范选择。存在分数占据或不等占据时，这个结论不再直接成立：跨不同 occupation 的旋转会改变密度，必须按 occupation-aware 的块处理或另行定义活动空间。

项目中的吸收谱对照说明，正确实现的 occupied-only beta7 在已测四个时间步、25 fs MoS2 输入上与 legacy/native 的差异约为相对 `1e-10`。这支持“该测试范围内数值等价”，但不能外推为所有体系、所有 occupation 或所有强场过程都等价。


## 固定不等占据的最小位移修复

这里把修复定义为改变数值trial状态，不将它当不等占据下保持密度的规范旋转。
设$S$正定、$C$满列秩、$G=C^\dagger SC>0$，固定正权重$F=\operatorname{diag}(f_i)$。
最小化$\sum_i f_i\lVert q_i-c_i\rVert_S^2$并要求$Q^\dagger SQ=I$。
展开后，随$Q$变化的项只有$-2\operatorname{Re}\operatorname{Tr}(FQ^\dagger SC)$。
令$Y=CG^{-1/2}$，$Y^\dagger SY=I$，取$Q=YW$。
若$G^{1/2}F=U\Sigma V^\dagger$，酉Procrustes最大化给出$W=UV^\dagger$，因而

$$
Q=C\,G^{-1/2}UV^\dagger.
$$

不用求$F^{-1}$或$\Sigma^{-1}$；等权时退化为ordinary Löwdin。
同一k点把所有权重乘同一正数不改变$UV^\dagger$，所以可使用冻结的$wg=w_kf$，
但electron-count诊断仍用实际$wg$。对极小正尾部，选择集合不等于数值方向精度已验证。
不等权修复一般改变$D=QFQ^\dagger$，它必须进入随后density/H/SCF接受链，不能只验轨道混合。

实现入口是候选`worktrees/official-rt-baseline-20261002/source/source_lcao/module_rt/`的
`occupied_lowdin.cpp`、`occupied_lowdin_parallel.cpp`和`fixed_occupied_set.cpp`。
MPI当前用block-cyclic PZHEEVD/PZGESVD，dense/tensor-LAPACK用zheev/zgesvd；保留严格正权重且不改变density权重。
`td_orthonormalize`默认关闭；开启后`td_orthonormalize_every=2`按电子物理步计数，
跳过修复的步仍传播selected columns。默认关闭的diagnostics记录非空selected k点每SCF trial的raw Gram，
实际修复时另记repaired；这些量不替代材料J/P/F和时间阶验收。

公式是本项目目标函数的推导；不声称实现特定外部文献。
10/4 stdin NumPy/MKL数值与计时没有当前可定位的独立原产物，不能接受为C++/端到端性能。
本地实现证据、条件与下一门查[10/5审计](../research/audits/2026-10-05-unified-project-memory-audit.md)、C-088和AG-58。
