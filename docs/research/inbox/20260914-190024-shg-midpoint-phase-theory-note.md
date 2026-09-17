---
id: 20260914-190024-shg-midpoint-phase-theory-note
project: abacus-periodic-current-debug
created_at: '2026-09-14T19:00:24+08:00'
base_ledger_commit: 638e3f108cadad0fdc2ec23603b54b1a4bc691d2
status: merged
source_session: 01a057c8-c22c-7e50-8ab0-7cd7e11799a9
title: sHG-midpoint-phase-theory-note
---

- [repro] 新增独立公式笔记 studies/shg-midpoint-phase-theory/README.md，并在 PROJECT_MAP.md 增加入口。内容覆盖 sHG 输入密度去相位、目标 stage 输出折叠、端点相位平均的余弦误差、三种 A 时间量、HSE/Fock 线性、完整 Hamiltonian 非线性及 moving-ion 边界；不涉及代码实现或数值验收。
- [learning] 固定离子且交换核固定时，共同目标相位下“先平均 ordinary-frame 密度再构造 Fock”和“两个端点 Fock 分别折叠后平均”严格等价；对完整 HSE Hamiltonian，半局域 XC 的二阶泛函导数使“平均密度后构造”和“平均端点 Hamiltonian”一般只同为二阶而不严格相等。Evidence: studies/shg-midpoint-phase-theory/README.md, sections D06-D09.
- [repro] 新增可直接转发的公式简版 studies/shg-midpoint-phase-theory/FORMULAS.md，并由详细 README 链接。简版从 ordinary NAO 与 sHG Bloch 基组推导波函数展开、P=CfCdagger、Gamma=SPS、Tr(PS) 归一化，再给出端点密度去相位、Fock 线性和中点输出折叠；省略详细误差展开与测试方案。Structural check: 51 display blocks, balanced delimiters/braces/environments, all three local links resolve; SHA-256 047C2F6604E0326CCF2CB68447E9E642BD7E6E1D9B946BFD2A403A0EF463BD77.
- [repro] 新增 shifted-erf 最终交接文档 studies/field-design/ERF_STEP_BUILDER_HANDOFF.md，并从 studies/field-design/README.md 建立入口；记录构造器工作树 feature/standalone-erf-field-builder HEAD b1b4062aa52f55d8e3bbb6354bc1fbce226e41d3 仍为 dirty/untracked 快照、CLI 输入输出、默认值、field-card schema、示例和正式交接清单。
- [learning] ABACUS 的两条接口族已核对：保场对称性/PBE 分支 747e9d26e4a3768180dc8b9a0ddb24c883d4f25e 使用 k+c shifted-erf，td_error_k/td_error_c/td_error_amp 支持空格列表，t0 由 erfc^{-1}(2c)/k 派生；当前 HSE/sHG 主线 codex/td-shifted-erf-physical-time @ e7deb90d789d58c72a920ff0628deba1e56be7b0 使用 fs 单位 td_error_t0 且不使用 td_error_c。构造器打印的 td_error_t0=t0_fs/dt 不能直接粘贴到任一当前族：HSE 应取 physical_parameters 的 fs 值，k+c 才复制 abacus_input 的 c。接口族不得混用。Evidence: studies/field-design/ERF_STEP_BUILDER_HANDOFF.md sections 6-7; formal source input_conv.cpp and H_TDDFT_pw.cpp.
- [evidence] 在构造器锁定环境完成 environment doctor；使用用户指定的 Eg=1.7 eV、h1/h2=0.04/0.02 fs、四级 0.016 增量、方向 1 和显式 tolerance=1e-3 生成 field card，得到 end_fs=45.76 fs、传播区间 1144/2288；focused pytest tests/test_shifted_erf_builder.py tests/test_documentation_contract.py -q 为 17 passed。
- [handoff] 构造器虽保留极小 c 的科学计数法文本，但当前 ABACUS 最终仍以正 double 且 c>0 校验；若输入解析下溢为 0，不能靠 c_scientific 继续提交，需调整台阶时序或先改接口。
- [learning] studies/field-design/README.md 已补版本边界：旧版 amp=F/(1-c)、按步数 t0 的说明不适用于当前 normalized shifted-erf；当前 HSE/sHG physical-time 用 fs t0，k+c 分支用 c 派生 t0，详细交接以 ERF_STEP_BUILDER_HANDOFF.md 为准。
- [repro] standalone shifted-erf builder 的 `sample_drift_tolerance` 默认已统一为 `1e-3`（核心 API、CLI、文档与 handoff）；保守验收仍可显式传入 `1e-5`。验证：focused pytest 17 passed，默认 API 返回 `0.001`。
