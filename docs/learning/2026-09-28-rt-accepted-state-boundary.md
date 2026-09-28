# RT 补偿原型的接受态边界

一个SCF收敛标记本身不能证明传播波函数$\psi$、$DMK/DMR/ρ$、所用$H/S$、runtime history和保存端点属于同一接受帧。核对传播路径时，应记录输入/输出密度、$drho$与阈值、实际用于传播的Hamiltonian、候选校正是否接受，以及下一步消费的history索引。不要为了观察状态而触发额外$H_k$或$v_{new}$更新。

本条来自dirty exploratory worktree的源码审计和单步smoke，适用于该路径的诊断设计，不构成生产实现验证。暂停时最后加入的schema/identity写入改动尚未重新编译或测试；见AG-54。
