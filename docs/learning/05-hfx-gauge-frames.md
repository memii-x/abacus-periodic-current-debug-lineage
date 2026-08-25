# HFX、规范相位与周期体系

在 sHG/HSE 中，“密度属于哪个时刻”和“Fock 算符要在哪个 frame 使用”是两个独立问题。端点系数密度 $P_{\mathrm{sHG}}(k,t_e)$ 送入 LibRI 前，应使用该密度自己的矢势 $A_e$ 去掉 sHG 相位，得到普通静态 NAO frame 的 $P^0(R,t_e)$。LibRI 构造的普通 frame Fock block 再按传播所需的 $A_{\mathrm{mid}}$ 折叠回中点 frame。

因此，左端点 predictor density 要用 $A_{\mathrm{left}}$，当前端点 density 要用 $A_{\mathrm{end}}$，而传播用的 Fock 输出仍应使用 $A_{\mathrm{mid}}$。把输入和输出都统一改成同一个 endpoint 并不能解决问题，只会把 frame mismatch 移到另一侧。

历史混合比单次相位选择更严格。若 mixer 先在 sHG k-space 中混合左右端点密度，再对混合结果乘一个相位，两个来源中至少一个仍处于错误 frame。正确顺序是：每份源密度先按自己的 $A_{\mathrm{source}}$ 回到共同 $P^0$ frame，再保留并混合 predictor history。简单清空 mixer 虽然避免跨 frame 历史，却会丢掉 predictor，并已在探索性 HSE 负控中造成严重 SCF 失稳。

正式验收应包含 constant-A identity、线性 ramp 的误差阶、共同 frame mixer 单元测试，以及较长平滑窗中的 density/projector、HFX energy、Fock block 和 current。短时三步长 A/B 能定位一致的一阶缺陷模态，但 endpoint-only partial patch 尚不能代表完整生产修复。
