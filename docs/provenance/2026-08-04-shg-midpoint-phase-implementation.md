# sHG 精确中点相位实现记录

## 目标

传播器仍使用现有的端点裸矩阵平均，但不再直接平均带有不同快速相位的
`Hk_laststep` 与当前 `Hk`。对于一个电子步，构造

\[
\bar H_{R,m}=\frac{\bar H_{R,n}+\bar H_{R,n+1}}{2},\qquad
H_{k,m}=\sum_R e^{i[k\cdot R+A(t_m)\cdot R]}\bar H_{R,m},
\]

并对重叠矩阵采用同样处理。传播器本身及其阶数不变。

## 实现

- `TD_info` 同时维护中点 `cart_At/phase_hybrid` 与端点
  `cart_At_end/phase_hybrid_end`。程序生成的场满足
  `A_end = A_mid + DeltaA/2`；文件驱动的矢势没有步内增量信息，因此保持
  原有语义，中点和端点采用同一个文件值。
- `ESolver_KS_LCAO_TDDFT` 在每个收敛电子步缓存裸 `H_R/S_R`。下一电子步
  用当前精确中点相位重新折叠上一端点，再送入现有的中点平均传播路径。
- 缓存由 `unique_ptr` 管理；结构不变时复用 `HContainer` 分配，只清零并复制
  数值；结构变化时才替换。中点 `H_k/S_k` tensor 也只在形状变化时重分配。
- 分布式 CPU 路径直接保存本地折叠矩阵；tensor/LAPACK 路径使用
  `Cpxgemr2d` 搬运到根进程，临时存储全部由 `std::vector` 管理。
- 密度矩阵、电流、力和 Berry 极化等端点可观测量统一使用
  `cart_At_end/phase_hybrid_end`。传播哈密顿量的当前端仍使用精确中点相位。
- 顺带修复 `force_rt_overlap.cpp` 中原有 `pdsxk` 和 `tmp3` 未释放的问题。

## 验证

- Release MPI/OpenMP/LCAO 主程序完整编译并链接成功。
- RT 模块 5 个测试目标全部通过。
- MoS2、12x12x1、4 MPI x 3 OpenMP、120 电子步 sHG 冒烟测试退出码为 0；
  总墙钟时间约 119 s，最大常驻内存约 1,114,612 KiB。缓存建立后采样的
  单进程 RSS 保持在约 1.10--1.11 GiB，未观察到随电子步线性增长。

该测试属于本地探索性验证。分支推送 GitHub、正式二进制哈希与正式科学
任务必须按项目 `AGENTS.md` 另行完成。
