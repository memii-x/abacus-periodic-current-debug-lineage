# 中点、投影输出与运行生命周期边界

## 1. 中点构造先区分矩阵空间

在非正交 NAO 基组中，至少要区分

$$
P=C f C^\dagger,
\qquad
\Gamma=SPS,
\qquad
PS.
$$

$P$ 是 ordinary coefficient-space density matrix，$\Gamma$ 是协变密度，$PS$
则是系数空间作用量。三者不能在推导或实现说明中无定义地互换。

固定离子且交换核固定时，Hartree 与 screened Fock 对 $P$ 线性。因此把左右端点
密度分别去除各自 sHG 相位、统一到 ordinary frame 后，先平均密度再构造 Fock，
与分别构造两个端点 Fock 再折叠到共同目标相位严格等价。完整 HSE Hamiltonian
还含半局域 XC；其非线性使两种构造一般只保持相同时间阶，并不严格相等。

移动离子时，去除电磁相位仍不足以把两个端点密度放到同一基组：左右端点 NAO
属于不同离子几何。跨胞时还必须同步或失效 HR/SR 历史 cache。固定离子修复不能
自动升级为 TD+MD 支持。

## 2. projection 文件不等于 $N_{exc}(t)$

`td_projection_ref_hrs1g1_nao.csr`、`td_projection_ref_srs1g1_nao.csr` 和
`td_projection_snapshots.dat` 只证明参考矩阵与采样时刻/场元数据存在。若没有直接
标量文件，就不能声称已经得到 $N_{exc}(t)$。必须写明投影定义、占据阈值、参考
子空间、frame 和时间层，并以可复现后处理从 `eig_occ`/WFC 与参考矩阵生成曲线。

## 3. scheduler、程序结束与科学验收是三层状态

$$
\text{scheduler终态}
\not\Rightarrow
\text{ABACUS完整结束}
\not\Rightarrow
\text{科学验收通过}.
$$

最小生命周期门包括 ABACUS 结束标记、退出码和预期 current/field/force 样本计数。
通过这些门后，仍要按观测量检查零场、正负场、幅值、步长、$k$ 网格、对称性与
输入/二进制身份。未结束的同批 case 保持 open；已结束的子集也不能代替整个矩阵。

## 4. 兼容视图不是第二份 canonical 数据

历史路径可由 junction 或 hardlink 指向新的 canonical 位置。它们服务旧引用，不是
可独立清理的重复副本。删除前必须从迁移 receipt、引用检索、Git/worktree 身份与
provenance 出发；目录名含 `tmp`、工作树 clean 或文件内容相同都不足以授权清理。
