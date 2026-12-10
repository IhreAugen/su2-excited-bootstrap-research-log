# 文献关系与使用边界

[研究总览](../RESEARCH_PLAN.md) · [证明状态](PROOF_STATUS.md)

这里只列当前研究接口直接需要的原始来源。旧稿更长的文献审读保留在 `legacy/`，不把所有外部预印本的主张当作本项目的证明输入。

| 原始文献 | 与当前工作的关系 | 不能直接替代的步骤 |
| --- | --- | --- |
| Henry W. Lin, Zechuan Zheng, [High-Precision Bootstrap of Multimatrix Quantum Mechanics](https://arxiv.org/abs/2507.21007), PRL 136, 181603 (2026) | 正文式 (6) 的基态对易子正性，附录 D 的 adjoint gap 上界；启发真空矩到激发上界的接口 | adjoint 非 singlet 不是本项目无外荷物理激发；有限 Rayleigh 商不给全空间 gap 下界 |
| Minjae Cho 等，[Bootstrapping Euclidean Two-point Correlators](https://arxiv.org/abs/2511.08560), JHEP 08 (2026) 147 | 将反射正性、运动方程、KMS/基态正性用于连续时间两点函数的有限 SDP 界 | 相关函数可见谱与完整物理谱的排除仍需分开 |
| John C. Baez, [Spin Network States in Gauge Theory](https://arxiv.org/abs/gr-qc/9411007), Adv. Math. 117 (1996) 253–272 | 固定图上规范不变 spin-network 基底及交织子结构 | 本模型的有理矩阵实现与磁项系数仍需独立生成和核验 |
| Bruno Nachtergaele, Robert Sims, Amanda Young, [Quasi-Locality Bounds for Quantum Lattice Systems. Part I](https://arxiv.org/abs/1810.02428), J. Math. Phys. 60 (2019) 061101 | 无限维单点 Hilbert 空间和无界 onsite 项下的局域动力学工具 | 必须检查本 SU(2) 模型的拓扑、相互作用范数和相应假设 |
| Sven Bachmann 等，[Automorphic Equivalence within Gapped Phases of Quantum Lattice Systems](https://arxiv.org/abs/1102.0842), CMP 309 (2012) 835–871 | 已隔离谱路径的谱流及准局域传递 | 不能用需预先假设 gap 的谱流定理证明同一个待证 gap |
| Geneviève Dusson, Israel Michael Sigal, Benjamin Stamm, [The Feshbach–Schur map and perturbation theory](https://arxiv.org/abs/2105.02058) | 低能有效算符与完整补空间逆的谱对应 | 本项目所需体积一致逆界和所有动量估计仍是模型特有输入 |

单方格恒等式 $`[W,[G,W]]=2(1-W^2)`$ 按本模型的 Casimir 和 Wilson 归一化直接推导，详见[上界说明](MOMENT_GAP_UPPER_BOUND.md)。不把它写成 Lin–Zheng 的原公式，也不把已有单方格思路重新声明为本轮原创结果。

本项目的可审查对象是固定格距 Hamiltonian 谱证书及其解析输入。连续四维 Yang–Mills 的存在性、连续质量隙和一般耦合可计算性不由这些文献引用自动得到。
