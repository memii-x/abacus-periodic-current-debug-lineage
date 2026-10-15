# 接受态、逐原子力来源与干净计时

## 核对顺序

先查 source/binary/INPUT 与 accepted step/iteration/version/generation，再比较共同钟的 C/Q/H/S、实际消费者输入、逐原子力和物理响应。诊断写出应 default-off，on/off 在共同端点逐量验证；原始力在净力扣除、晶体投影和裁剪前捕获，保留 native Ry/bohr 和17位精度。

主要入口（相对项目根）：

| 任务 | 唯一维护的报告与脚本 | 限制 |
|---|---|---|
| accepted C/DMK/H/S/EDMK 与实际 overlap 消费者 | `analysis/full-field-subgroup/mos2-overlap-accepted-state-20261013.{md,json}`；`compare_full_state_snapshots.py` | accepted H/S/Q 全相等只排除本次快照中的时间层/缓存错读，不认证所有路径 |
| natural vnew 的 SCC FFT/radial 回放 | `analysis/full-field-subgroup/mos2-scc-pair-oracle-20261013.json`；`audit_scc_pair.py` | 不再次调用 live get_vnew；charge_before 是当前 hamilt2rho，不补猜旧势背后的密度 |
| z-overlap H/S/Q/B/Y 及定序分解 | `analysis/full-field-subgroup/mos2-overlap-force-audit-20261013.{md,json}` | fixed-Qr 的 H 替换贡献大；定序分解不是唯一因果归属，H上游仍open |
| MPI 空行/空列 | `analysis/full-field-subgroup/empty-row-engineering-20261013.md`，对应MPI1/2/4日志 | 早期1×size BLACS只覆盖空列；9c8f补4×1与1×4，不能把旧6-test追认空行 |
| 关闭额外诊断的四次交错计时 | `analysis/full-field-subgroup/mos2-clean-timing-20261013.{md,json}`；`compare_clean_timing.py`、`compare_clean_prefix.py` | c546，2MPI×1OMP，17端点0–0.16fs；计时器嵌套不求和；与旧1MPI×6OMP不作净性能回归 |

## 保留负结果和噪声界

旧K12/K18输入 td_vext=0，只是零场泄漏；K12实际78代表点，旧72说法作废。新finite-field、坐标修正、SCF、OMP和网格控制各有独立目录。一次MD_dump帧不是力轨迹；md_nstep=1原生日志力时钟可能在最终电子端点，不能直接套MD_dump的0。

全路径OMP3重复的H/ED/力变化曾达到full/reduced差异量级；OMP1重复bitwise相等仍留下pair差异。z坐标精确化、收紧SCF或增大网格分别有改进和负结果，不能由其一推断全部SCF根因或sewing bug。几何兼容与积分/物理收敛分开。

Berry原始值保留；整数极化量子展开与初始Delta-P必须显式分开。用日志净力/原子数重建raw force时附上打印舍入界；旧固定8位小数不能声称1e-9级精确一致。Chat审阅自述不等于独立源码访问/原始数组复算，错误的99.99% ED归属不采用；桥接正文继续使用全局skill，不复制到项目。

## 当前范围与下一步

短窗干净计时已核对两种顺序；物理精度、长期漂移、DMR/all-cache与一般材料仍未验收。15fs MoS2在主Jy相近的同时具有共同的快速z振荡和明显逐原子力差，见 [C-098 / AG-68](../research/CLAIMS.md)。不能用短窗通过掩盖长窗负结果，也不能只归咎不兼容平移网格。所需下一步仍是同身份full路径的传播/SCF/dt与物理网格控制，任何新计算另需授权。
