# 2026-12-24 激发谱与静态源研究补充

这是已完成的 AI 协作研究和 Dot 独立探索的归档，独立于原完整 SU(2) 谱隙主线。用户提供研究问题和既有工程基线；各独立推导与复算按原证据标明，不将工作归为用户单独完成的论文结果。没有声称四维连续质量间隙已经解决。

**[公式阅读目录](GITHUB_MATH.md)** · [单方格完整报告](fixed-support-polynomial/REPORT.github.md) · [体积与谱隙](volume-gap-checks/SU2-volume-gap.github.md) · [四静态源](four-static-sources/SU2-four-sources.github.md)

- [固定支撑多项式](fixed-support-polynomial/GITHUB_UPDATE.md)：单方格的完整矩及认证 Ritz 上界，重复验证五种角色截断/十二种次数。完整格点上界未重新优化。
- [动量分辨原型](momentum-prototype/README.md)：真空矩 Fourier 拼装的固定探针证书及两方格检查；自由/合成与实际相互作用分开。
- [体积一致低隙与四源核验](volume-gap-checks/README.md)：条件、强耦合解析推导和有理复核，不把有限检查当完整无限维证明。
- [矩形四静态源](four-static-sources/README.md)：有外荷的不同扇区，不是无源 mass gap；有限阶系数与有限符号区间。
- [有限转移矩阵的负回归](transfer-contraction-regression/README.md)：精确隐藏低能态，阻止有限级正性被误当作能隙下界。
- 双绕中心通量的历史研究与普通 XX 基线另放在同账户的 SU(2) KMS 仓库自由探索目录，不把带中心通量最低能量与无源扇区的 gap 混同。

## 可复跑

~~~sh
(cd fixed-support-polynomial && python verify_results.py results/certificate.json)
(cd momentum-prototype && python su2_momentum.py && python sdp_certificate.py)
(cd volume-gap-checks && python check.py && python tail.py)
(cd four-static-sources && python rectangles.py && python shells.py)
(cd transfer-contraction-regression && python check.py)
~~~

具体字典、单位与第三方文献见原目录说明。固定支撑核验、体积检查与四源检查只需要 Python 标准库。动量数值原型需要 numpy/scipy。这里保存的 PDF/TeX/原始结果保留既有内容，新增汇总只区分证据状态、未替换原证明。
