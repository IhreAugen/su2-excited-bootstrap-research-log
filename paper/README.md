# SU(2) 激发谱的三篇论文

三篇沿同一模型回答三个问题。第一篇给出无外荷物理谱的统一下界。第二篇缩小耦合区间，研究最低能带里究竟有哪些态。第三篇用周期物理迹控制任意低态，另保留从有限读数检测慢态的途径。

| 论文 | 核心对象 | 现阶段可以读到什么 |
| --- | --- | --- |
| [I　显式物理谱隙下界](01-uniform-physical-gap/) | 任意激发除以真空后的漂移方程 | [16 页英文独立稿](01-uniform-physical-gap/article.pdf)、[LaTeX](01-uniform-physical-gap/article.tex)、[离线证书](01-uniform-physical-gap/supplement.zip)。$`L\ge6`$，手算推至 $`r=1/5`$，计算辅助推至 $`0.22309`$ |
| [II　最低三支能带](02-low-bands/) | 不变子空间、补空间排除、无限体积谱型 | [11 页英文稿](02-low-bands/article.pdf) · [LaTeX](02-low-bands/article.tex) · [离线证书](02-low-bands/supplement.zip)。完整性、绝对连续性、标量排序分别到 $`0.15,0.1226,0.1017`$ |
| [III　虚时间与周期热迹](03-imaginary-time/) | 四向传递、磁接缝与激发热迹 | [14 页英文稿](03-imaginary-time/article.pdf) · [LaTeX](03-imaginary-time/article.tex) · [离线证书](03-imaginary-time/supplement.zip)。$`L\ge3`$，$`0\le r\le0.775`$ 时 $`m_L\ge1/875`$ |

第一篇可以单独审阅。它不依赖后两篇的任何态数或衰减假设。第二篇在更窄的参数区间给出精细的能量位置。第三篇可以独立于低能带计数。进一步推至均匀模型的单位耦合仍是研究问题。

## 版本与证据

* 论文在专用分支 `papers` 上维护。后续证明、实验和失败记录继续进入 [main](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/main)。这里的历史研究文档以 [867b96e](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/867b96e43f1df361d46ce726a81ef1110bbe36a2) 为底稿。
* [原中文综合稿](no-band-counting-2026-12-27/manuscript.pdf)、[原源码与复算](no-band-counting-2026-12-27/)按原字节保存。原下界和旧窗口常数保留作历史比较。新结果按各分稿中的证明和证书读取。
* 2027-01-01 更新了第二、三篇。三篇均提供匿名正文和附有原许可的计算材料，尚未外投。各篇的目录页列出输入版本、实际重放范围和独立核查的限制。第三篇的证书来自 [f32ec35](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/f32ec354af54e91781e947c864e6e618869f30cc)，$`r=1`$ 一节是条件算例。
