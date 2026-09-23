# Berry LCAO 局部路径优化：设计与实施报告

日期：2026-09-15
源码工作树：`worktrees/berry-phase-diagnostics-phase2`
基线分支：`codex/berry-phase-diagnostics-phase2`
基线提交：`e7deb90d789d58c72a920ff0628deba1e56be7b0`

## 范围与边界

本次只实现 `unkOverlap_lcao` 的局部结构缓存、相位缓存、工作区复用和局部
OpenMP。Berry 数学、占据子空间、闭合 $k$ 串、ScaLAPACK GEMM/LU、pivot
determinant 和 `DIAG_WORLD` 归约保持原路径。没有实现精度算法、全局链接重排、
MPI 通信重排或远端计算；没有 commit/push。

工作树原有的 Berry diagnostics、determinant 辅助路径和工具文件保持 dirty，
本报告不把这些已有修改视为本次验证结果。正式科学结论仍要求匹配源码、构建、
输入、运行结果和重复性证据。

## 实施结构

### 1. 结构与局部索引

`OrbitalInfo` 在 `init` 以及 `cal_R_number`、`cal_orb_overlap` 重建边界建立一次
全局轨道到 `(type, atom, L, N, m)` 的紧凑映射。`cal_R_number` 使用 `assign` 清空
旧的嵌套 $R$ 向量，避免重复调用时累加旧邻居；`cal_orb_overlap` 同样重建数值
向量。这样原来的每个矩阵元素重复执行 `iw2it/iw2ia/iw2iL/iw2iN/iw2im` 的
线性全局扫描被移出热循环。

局部元素表只遍历

$$
0\le i_c<n_{\mathrm{col}}^{\mathrm{local}},\qquad
0\le i_r<n_{\mathrm{row}}^{\mathrm{local}},
$$

再用 `local2global_col/row` 得到全局轨道号。每个非空局部元素保存已有
`orb1_orb2_R`、`psi_psi`、`psi_r_psi` 向量的只读指针，以及其列主序局部索引

$$
i_{\mathrm{local}}=i_c n_{\mathrm{row}}^{\mathrm{local}}+i_r.
$$

因此不再扫描每个 rank 上的全局 $N_{\mathrm{AO}}^2$ 对，也没有复制 overlap
数值本身。缓存无法证明安全时回退到保留公式的 legacy 局部填充路径；这不是对
未重建 AO/晶胞数据的科学有效性保证。

### 2. 相位缓存

对每个当前局部元素及其每个 $R$，保留原始相位

$$
\theta_R=
\left(\mathbf{k}_R\cdot\mathbf{R}-\Delta\mathbf{k}\cdot\boldsymbol\tau_1\right)2\pi
 +\mathbf{A}_{\mathrm{end}}\cdot\mathbf{R}\,a_0.
$$

实现把它拆成场相位和当前 link 相位两部分，但没有改变运算顺序中的物理项：

* `PhaseKey=(\mathrm{row\ atom},R)` 对当前 rank 精确去重；一次 link 只为每个
  `PhaseKey` 计算一次完整 `cos/sin` 相位，多个轨道对共享它；
* `unique_translations_` 对当前 rank 的非空局部元素做精确 `Vector3<double>`
  键去重，`field_phase_arguments_` 缓存每个唯一 $R$ 的
  `cart_At_end * R * lat0`，在同一时间层的多个 link 和三个方向间复用。

键比较不使用容差，也不把不同的数值 $R$ 合并；具有相同笛卡尔平移的条目可以
共享同一个场相位，因为场项只依赖该平移。每个元素的 $R$ 累加顺序保持原有
`iR=0,1,...` 顺序。

### 3. OpenMP 与工作区

OpenMP 只包住局部元素表上的静态循环。每个迭代只写一个互不重叠的
`midmatrix[local_index]`，线程内部按原顺序累加该元素的所有 $R$；共享容器的
构建、MPI、BLAS/ScaLAPACK 和 diagnostics 计时均在并行区外。没有局部元素、
单线程或 OpenMP 关闭时仍走同一串行逻辑。

`BerryWorkspace` 用 RAII `std::vector` 保存 `midmatrix`、`C_matrix`、`out_matrix`
和 `ipiv`。每次 determinant 调用清空本次使用的矩阵和 pivot，vector 只保留容量，
从而避免每条 link 的 `new[]/delete[]`。数值 LU 结果没有跨 link 缓存。

## 缓存失效边界

| 事件 | 处理 |
| --- | --- |
| `cal_R_number`：邻居、原子结构或 $R$ 列表重建 | generation 增加；清空局部元素、平移表和相位缓存；重建轨道索引 |
| `cal_orb_overlap`：AO overlap 或位置 overlap 重建 | 同上；重建轨道索引并重新捕获 cell geometry |
| `lat0`、`tpiba`、`a1/a2/a3` 或任一原子 `tau` 改变 | 精确 geometry 检查失败，暂不使用局部缓存；应先经过上述数值/结构重建边界 |
| `Parallel_Orbitals` 指针、局部行列、`nloc`、block、BLACS 网格坐标或 ScaLAPACK descriptor 改变 | 重新建立 local element 表；不复用旧布局映射 |
| `ik_R`、`dk` 或 `kvec_c[ik_R]` 改变 | 保留局部元素表，刷新当前 link 的 `PhaseKey` 相位值 |
| `TD_info::cart_At_end` 改变 | 保留局部元素表，刷新唯一 $R$ 的 field phase 和当前 link 相位；`lat0` 也作为 key 检查 |
| determinant link 改变 | 不复用任何中间数值；清空并复用工作区容量 |

这些检查使用精确值和 generation，不依赖近似相等。直接改变 cell 或 AO 数据而
不调用既有 rebuild 生命周期时，结果不能被提升为有效缓存结果；此时实现会选择
legacy 填充，正式流程仍应补齐数据重建。

## 内存账本

令 $N=N_{\mathrm{AO}}$、$E$ 为当前 rank 的非空局部元素数、$S$ 为这些元素的
$R$ 条目总数、$U$ 为精确去重后的局部唯一平移数、$Q$ 为唯一的
$(\mathrm{row\ atom},R)$ 相位键数、$W=n_{\mathrm{loc}}$。新增常驻复杂度为

$$
O(N)+O(E)+O(S)+O(U)+O(Q)+O(W).
$$

近似字节项为：轨道索引 $5N\times\text{sizeof(int)}$；局部元素元数据
`sizeof(LocalElement) * E`；每个 $R$ 一个 `size_t` 相位键 id（约
$8S$ 字节）；每个唯一相位键一个 complex 相位值（约 $16Q$ 字节）；唯一平移和
field angle 约
`(sizeof(Vector3<double>) + sizeof(double)) * U`；工作区容量约

$$
3\times\text{sizeof(complex<double>)}\times W
 +\text{sizeof(int)}\times\max(n_{\mathrm{row}}^{\mathrm{local}},1).
$$

overlap 与位置 overlap 数值仍由原有嵌套向量持有，未按缓存再次复制。旧的每
link 临时三块 complex 数组和 pivot 数组改为上述工作区容量；容量在对象生命期内
保留，结构/布局失效只会清空并重建引用表，不会保留悬空指针。

## 本机验证记录

验证环境为 WSL2 Ubuntu-22.04：8 physical / 16 logical CPU，内存约 15 GiB；
`g++ 11.4.0`、Open MPI 4.1.2、CMake 3.22.1、Ninja 1.10.1，系统存在
`libscalapack-openmpi.so.2.1`。本地并行度使用 8，低于用户授权的 12 logical CPU
上限；没有安装新依赖。

完成的对象级编译：

```text
wsl.exe -d Ubuntu-22.04 -- bash -lc \
  'cmake --build /tmp/codex-berry-phase2-local-20260915 \
      --target io_advanced --parallel 8'
[1/1] Building CXX object source/source_io/CMakeFiles/io_advanced.dir/module_unk/unk_overlap_lcao.cpp.o
OPENMP_BUILD_RC:0

wsl.exe -d Ubuntu-22.04 -- bash -lc \
  'cmake --build /tmp/codex-berry-phase2-serial-20260915 \
      --target io_advanced --parallel 8'
[1/1] Building CXX object source/source_io/CMakeFiles/io_advanced.dir/module_unk/unk_overlap_lcao.cpp.o
SERIAL_BUILD_RC:0
```

对象文件 SHA-256（仅作为本机探索性编译产物身份）：

```text
/tmp/codex-berry-phase2-local-20260915/source/source_io/CMakeFiles/io_advanced.dir/module_unk/unk_overlap_lcao.cpp.o
59ab5564c8182b7b34da6a848663e40db6afd30eec91472bac1e18c8bb6bb25d
/tmp/codex-berry-phase2-serial-20260915/source/source_io/CMakeFiles/io_advanced.dir/module_unk/unk_overlap_lcao.cpp.o
b5da05ca5c0fdaa77d9069953145e99832c4a4bd93fa2c140de27571b779180b
```

前者配置为 `ENABLE_MPI=ON, ENABLE_OPENMP=ON, ENABLE_LCAO=ON,
ENABLE_BERRY_DIAGNOSTICS=ON, ENABLE_ELPA=OFF, ENABLE_LIBRI=OFF`；后者仅关闭
OpenMP 和 diagnostics，MPI/LCAO 仍开启。两种配置均通过本文件修改后的
`unk_overlap_lcao.cpp` 编译。

完整 `abacus_basic_para` 首次构建在未启用 FFT two-center 时被工作树原有的
`module_lr/esolver_lrtd_lcao.cpp:73` 旧分支错误阻塞。重新以仓库默认
`ENABLE_FFT_TWO_CENTER=ON` 配置后成功构建：

```text
wsl.exe -d Ubuntu-22.04 -- bash -lc \
  'cmake -S <source> -B /tmp/codex-berry-phase2-local-20260915 \
       -G Ninja -DENABLE_FFT_TWO_CENTER=ON && \
   cmake --build /tmp/codex-berry-phase2-local-20260915 \
       --target abacus_basic_para --parallel 8'
[666/666] Linking CXX executable abacus_basic_para
```

同一诊断二进制通过 `ABACUS_BERRY_PREPARE_LEGACY=1` 选择旧 prepare，未设置或
取其他值时选择缓存/OpenMP prepare。使用仓库自带两原子 Si 资产，KPT 改为
$2\times2\times2$，md 短窗 11 个电子步，三个方向均报告 `strings=4/4,
links=8/8`。1 MPI × 1 OMP 的 legacy 与优化运行中，`current_tot.txt` SHA-256
均为 `473A0B5576F69A3258FD7168972CE0B2A3D6D1A4EC7119D4D3D40AE25374D4AE`，99
行极化输出逐行相同；legacy 的 33 个 prepare max 合计 `0.249188 s`，优化为
`0.134445 s`。这只证明该小输入、同一二进制的局部路径数值一致和 prepare 计时
下降，不能外推到大体系。

同一优化二进制的 1 MPI × 3 OMP 与 1 MPI × 8 OMP 也成功完成；总墙时约 6 s
和 4 s，prepare 合计分别为 `0.057483 s` 和 `0.036808 s`。相对 1×1 优化
运行，P 输出最大绝对差约 `2.1e-14`、J 约 `8.0e-18`，属于传播线程改变
浮点归约后的本机观察；没有将其解释为 Berry 算法误差或精度改进。

4 MPI × 3 OMP 运行在该小矩阵初始化 SCF 阶段显著慢于 1 MPI，手动停止，未
形成可用 layout 结论；12×1 和 3×4 未继续启动。多 MPI 性能项状态为
**UNRUN / UNDETERMINED**。本次没有重复已有 determinant 单元测试，也没有
提交远端作业。

本轮再次执行 `git diff --check` 无输出；对象级编译和完整可执行构建均通过。
本机探索性二进制 SHA-256 为
`a3e4a356ded7ac4751d885ea778e5d7c36f905f5a4003c73cea782532f68e297`。
工作树仍保留基线中的 dirty diagnostics 和工具文件，以及本次
`unk_overlap_lcao.{h,cpp}` 与本报告；无 commit、无 push。完整 HSE/LibRI、远端
节点和大体系性能仍未验证。

## 2026-09-15 稳定速度候选补充

本轮按用户决定不再把独立旧源码可执行文件作为速度版放行门。旧/新对照的准确
表述是：同一 diagnostics 二进制内，通过 `ABACUS_BERRY_PREPARE_LEGACY=1`
切换局部 prepare；它用于隔离缓存/OpenMP prepare 的差异，不证明共享的工作区和
determinant helper 等改动等价于旧源码。

修复了以下验收与失效处理：

1. `ABACUS_BERRY_PREPARE_COMPARE=1` 现在显式拒绝任一矩阵元素中的 NaN/Inf，
   对所有 `DIAG_WORLD` rank 汇总 mismatch、nonfinite 和最大误差，任一 rank 失败
   即终止；
2. ScaLAPACK pivot 测试按 `nrow + block_size` 分配，与生产工作区一致，诊断输出
   也报告实际 pivot 容量；
3. LU 返回非零时，在既有 determinant product 归约中传播无效标记，不增加每条
   link 的第二次 MPI 归约；零、溢出、下溢或非有限 determinant 会写入警告并将
   该次 Berry 结果标为 NaN，TD 传播继续。只有显式验收比较失败才终止程序。

重新构建 diagnostics ON 和 OFF 可执行文件。聚焦 determinant 测试在 1 MPI 和
2 MPI 下均为 5/5 通过，包含 pivot、近奇异、奇异、上溢、下溢、NaN/Inf 及任一
rank LU 失败传播；Python 工具测试 7/7 通过，`git diff --check` 通过。

两原子 Si、$2\times2\times2$ k 网格、11 个固定离子采样、2 MPI × 4 OMP 的
最终端到端检查中，264 条 cached/legacy prepare 比较全部 `PASS`，
`global_mismatches=0`、`global_nonfinite=0`。diagnostics ON/OFF 各输出 33 条
极化和 11 条电流；两次运行的最大绝对差分别为
$3.997\times10^{-15}$ C/m$^2$ 和 $6.744\times10^{-18}$。

探索性二进制身份：

```text
diagnostics ON
/tmp/codex-berry-phase2-release-20260915/abacus_basic_para
20761c44fa1fa3c17ff581312dadc7e25b46fef167e80ed17ae01d4b7b8e3e3e

diagnostics OFF
/tmp/codex-berry-speed-stable-off-20260915/abacus_basic_para
0c4be657a8a99d0912bdf9f4ff9cfeaa07ee7f961cc4e012c74c29544be3e8f1
```

当前速度候选的限定范围为：固定晶格、固定原子位置、LCAO、`nspin != 4`、
`KPAR=1`，本机 PBE/sHG 路径。可以计算并输出力，但不能据此让离子位置随时间步
更新。HSE/LibRI、SOC/noncollinear、`KPAR>1`、移动离子/变胞、远端节点和长时
严格收敛运行均未放行。当前源码仍 dirty、未 commit/push，故它是本机稳定候选，
不是正式生产发布版。

## 2026-09-23：本机有绑核的多 MPI 局部复核

上述 2026-09-15 的 dirty/uncommitted 描述是当时的历史状态。复核开始时，
源码分支为 `codex/berry-phase-diagnostics-phase2`、HEAD
`9c75554dae69db0d50007637d9555d18fb5f3952`；该提交未配置 upstream，
远端完整 SHA 未核实，因此仍不称作正式生产发布。

在 MoS$_2$ $10\times10\times1$、`scf_thr=0.2`、1000 V/m、默认
order-1 的单子步**性能输入**上，同一 diagnostics 二进制、相同
`INPUT/KPT/STRU` 和 2 MPI $\times$ 2 OMP 绑核布局，交替运行 cached 和
`ABACUS_BERRY_PREPARE_LEGACY=1` 各两次。每个 rank 绑定两个不同的物理核，
BLAS 线程为 1；所有运行退出 0、峰值 RSS 约 1.47 GB，无 swap。
六项 `prepare_max_s` 合计的两次均值从 legacy `0.279779 s` 降至 cached
`0.022742 s`，即约 $12.3\times$ 的**局部 prepare 加速**。独立
`ABACUS_BERRY_PREPARE_COMPARE=1` 运行中 600/600 条矩阵比较 PASS，
`global_mismatches=global_nonfinite=0`；配对极化最大差
$4.03\times10^{-16}$ C/m$^2$，电流最大差为原生单位
$6.16\times10^{-19}$。

整作业墙时 cached 均值 `12.615 s`，legacy 均值 `12.260 s`，各两次的
约 3% 差异不足以确认整作业提速；普通 cached 日志没有与 legacy 成对的
完整 `td_berry_phase_output` timer，因此也不据此宣称 Berry 总耗时提速。
这组结果只验证小输入、order-1、2 MPI $\times$ 2 OMP 下的缓存局部路径。
报告、输入和二进制哈希、逐次原始日志及 rank 绑定见
`/tmp/berry-mpi-prepare-compare-20260923/REPORT.md`。

### 已推送源码的匹配构建和短输入回归

源码 `f8c788382dc35a4ffdb3c60bf22abf4948165853` 已推送到
`git@github.com:memii-x/abacus-periodic-current-debug-lineage.git` 的
`codex/berry-phase-diagnostics-phase2`，远端完整 SHA 与本地核对一致。
在该源码上重建 PBE/sHG 的 Release、MPI、OpenMP、LCAO、LibRI OFF、
LibXC OFF、ELPA OFF 二进制；ON/OFF 均用 `/usr/bin/mpicxx`，配置除
`ENABLE_BERRY_DIAGNOSTICS` 外相同，归一化 `ldd` 依赖一致。严格
`verify_build_pair.py` 回执为 `PASS`，`--check-receipt` 再校验也为 `PASS`。
二进制 SHA-256：OFF
`f21566f7b56d62e59e29777de353e5a24ed286762e937069bcf3be927ee57899`，
ON `991cdf3432904880a0c78e9d371c939d69bd586ddf70e1033602c475bdc42f0a`。
回执保存在 Windows 临时目录的
`berry_f8c788_release_receipt_20260923/{source-identity,build-pair,repeatability,run-identity}.json`。

同一 MoS$_2$ $10\times10\times1$、2 MPI $\times$ 2 OMP 单子步输入，
ON/OFF 各独立运行并重复一次，四次均退出 0。`compare_observables.py`
给出 `physical_numeric=PASS`、`current_numeric=PASS`、
`build_identity=PASS`、`repeatability=PASS`、最终 `PASS`；主配对
P 最大差 $7.99\times10^{-15}$ C/m$^2$，J 最大差为原生单位
$1.11\times10^{-18}$。原始输出在 `/tmp/berry-f8c788-onoff-smoke`。
严格文本因 diagnostics 行和浮点格式差异而 FAIL，物理量的匹配数值门
单独 PASS。这是小输入默认 order-1 的构建/回归门，不能证明高阶物理精度、
HSE 专用二进制、完整 Berry 耗时或整作业加速。
