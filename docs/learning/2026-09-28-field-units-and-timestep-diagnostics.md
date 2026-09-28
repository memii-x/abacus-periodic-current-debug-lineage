# shifted-erf 输入幅值单位与场零差分

用户确认`td_error_amp=0.016`表示$0.016\,\mathrm{V/\AA}$。ABACUS在输入转换中换成内部单位，运行日志再以$\mathrm{V/\AA}$报告；不要把这个输入值直接写成Ry/Bohr。

HfO₂ Dojo配对中，$+x$有场和零场$P_z$的原始平台标准差约为$1.9437×10^{-8}\,\mathrm{C/m^2}$（$dt=0.01\,\mathrm{fs}$），但场减零场后降至$3.3785×10^{-13}\,\mathrm{C/m^2}$。因此先看raw common-mode波动，再看匹配场零差值；两者不是同一个误差尺度。

两点步长对照中$\Delta P_z(0.02)/\Delta P_z(0.01)=4.000596$，$h^2$外推的有效场段RMS为$1.6979×10^{-12}\,\mathrm{C/m^2}$。这强烈提示该特定横向极化分量主要是离散误差；只有两个步长且两次SCF独立，不能称为已证明的收敛阶或严格零。证据见`analysis/systematic-rt-p1-20260917/figures/HfO2/analysis/dt001-vs-dt002-20260924/REPORT.md`。
