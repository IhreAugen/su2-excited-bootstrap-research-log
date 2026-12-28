# SU(2) 激发谱的三篇论文

三篇沿同一模型回答三个问题。第一篇给出无外荷物理谱的统一下界。第二篇缩小耦合区间，研究最低能带里究竟有哪些态。第三篇用周期物理迹控制任意低态，另保留从有限读数检测慢态的途径。

| 论文 | 核心对象 | 现阶段可以读到什么 |
| --- | --- | --- |
| [I　显式物理谱隙下界](01-uniform-physical-gap/) | 任意激发除以真空后的漂移方程 | [16 页英文独立稿](01-uniform-physical-gap/article.pdf)、[LaTeX](01-uniform-physical-gap/article.tex)、[离线证书](01-uniform-physical-gap/supplement.zip)。$`L\ge6`$，手算推至 $`r=1/5`$，计算辅助推至 $`0.22309`$ |
| [II　最低三支能带](02-low-bands/) | 基本面图空间、补空间、动量比较 | 中文分稿。分别列出低带完整性、绝对连续性和最低点排序所需的三组证据，仍待独立重建位置表 |
| [III　虚时间与周期热迹](03-imaginary-time/PERIODIC.md) | 四向传递、真空能差与热尾 | 中文分稿。$`L\ge3`$，[两盒输入](03-imaginary-time/ENERGY.md)与[半周期平移](03-imaginary-time/HALF.md)推至 0.69154，保留[两窗判据及反例](03-imaginary-time/README.md) |

第一篇可以单独审阅。它不依赖后两篇的任何态数或衰减假设。第二篇在更窄的参数区间给出精细的能量位置。第三篇可以独立于低能带计数。进一步推至均匀模型的单位耦合仍是研究问题。

## 版本与证据

* 论文在专用分支 `papers` 上维护。后续证明、实验和失败记录继续进入 [main](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/main)。这里的历史研究文档以 [867b96e](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/867b96e43f1df361d46ce726a81ef1110bbe36a2) 为底稿。
* [原中文综合稿](no-band-counting-2026-12-27/manuscript.pdf)、[原源码与复算](no-band-counting-2026-12-27/)按原字节保存。原下界和旧窗口常数保留作历史比较。新结果按各分稿中的证明和证书读取。
* 文献对比、正式英文排版、计算证书和工具说明已纳入第一篇。稿件尚未外投。论文的匿名正文与带原仓库许可署名的代码包分开提供。
