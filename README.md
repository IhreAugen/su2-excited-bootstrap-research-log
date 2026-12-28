# SU(2) excited-spectrum bootstrap research log

**`papers` 论文分支**　[三篇分工](paper/README.md) · [第一篇独立英文稿](paper/01-uniform-physical-gap/article.pdf) · [源码与复算](paper/01-uniform-physical-gap/) · [第二篇低能带](paper/02-low-bands/) · [第三篇虚时间](paper/03-imaginary-time/) · [主线研究](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/main)

**[论文初稿 PDF · 三维 SU(2) 哈密顿格点规范理论的物理谱隙](paper/no-band-counting-2026-12-27/manuscript.pdf)** · [源码、证明与复算](paper/no-band-counting-2026-12-27/README.md)

[研究导读](docs/RESEARCH_GUIDE.md) · [按问题查证明和数据](docs/TOPIC_INDEX.md) · [研究计划](RESEARCH_PLAN.md) · [结果表](docs/RESULTS.md) · [证明状态](docs/PROOF_STATUS.md) · [复现](REPLAY.md) · [历史](HISTORY.md)

这里研究固定格距、连续时间的三维周期立方格。每条边保留完整 SU(2) 电表示，顶点满足无外荷 Gauss 约束。取 $`G_L=H_L/\kappa=\sum_e C_e-r\sum_p \tfrac12\operatorname{Tr}U_p`$，用 $`m_L`$ 表示 $`G_L`$ 的第一物理激发能与真空能之差。目标是让下界在 $`L\to\infty`$ 时仍严格为正。

**论文分支的结论**　$`L\ge6`$ 时，[第一篇](paper/01-uniform-physical-gap/)给出 $`0\le r\le1/5`$ 上 $`m_L\ge13/40`$ 的手算证明。计算辅助下，$`0\le r\le2/9`$ 上 $`m_L\ge0.360`$，$`0\le r\le0.22309`$ 上 $`m_L\ge0.159`$。下界传给周期真空局域极限的物理 GNS 表示。均匀 $`r=1`$ 的体积一致正隙与连续极限仍待证明。

[第三篇的周期热迹分稿](paper/03-imaginary-time/PERIODIC.md)和[两盒输入](paper/03-imaginary-time/ENERGY.md)给出 $`L\ge3`$ 的全物理谱下界。到 $`r=0.62`$ 可手核传播，到 $`r=0.66069`$ 有 $`m_L\ge5/4026`$。[半周期平移](paper/03-imaginary-time/HALF.md)给出 $`0\le r\le0.69154`$ 时 $`m_L\ge2/1765`$。附[有理数复算](paper/03-imaginary-time/witness.py)与[固定版本的计算证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/README.md)。

## 研究思路

测出一种激发给出上界。要给出下界，还要排除与探针正交的更低能态。仓库里有三种做法。

| 问题 | 已有结果 | 核心推导 |
| --- | --- | --- |
| 有限窗口怎样排除真空并恢复高自旋？ | 二维小环面完成 63 维物理矩阵，三维保留受限对偶及失败点 | [两能级证书](docs/CERTIFICATE_INTERFACE.md) · [准确账本](results/finite_certificates.md) |
| 在强耦合区能否确定最低态？ | $`L\ge8`$ 时三支低带构造到 0.15，最低点在零动量立方标量的证明到 0.1017 | [局域奇矩](research/2026-12-25-local-gap.md) · [三支谱](research/free-exploration/2026-12-26-boundary/pole/README.md) |
| 无需预先数出低能态，怎样排除过低的能量？ | 对数真空漂移直接约束任意激发，覆盖至 $`0.22309`$。同一小漂移条件无法达到 1 | [第一篇第 4 至 7 节](paper/01-uniform-physical-gap/article.pdf) · [原估计](research/free-exploration/2026-12-26-gap/DRIFT.md) |

## 为什么现在研究虚时间

在原均匀格、$`r\gt0`$ 时，[中心通量排序](research/free-exploration/2026-12-26-boundary/flux/README.md)把八个扇区约化成两个谱底，$`m_L=\min\{m_{0,L},m_{100,L}\}`$。虚时间关联能精确读出二者。下一步要控制的是相关衰减率随体积的变化。

* **中性去真空谱底**　[三步开放线的短历史](research/free-exploration/2026-12-26-boundary/probe/README.md)能探测整个中性空间。筛去指定的大块近中心磁面后，仍需证明[两窗记录矩阵](research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)的范数按边长的负幂衰减。
* **单通量能量**　[局部反号核比](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)和[初端符号耗散](research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)给出两条充分条件，均不预设中性隙。核比的统一余量和耗散的下尾估计仍待证明。

也可直接控制[带边界的时空盒](research/free-exploration/2026-12-26-gap/TIME.md)或[两段记录的最大相关](research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md)，一次覆盖全部物理态。[穿界层的 0.85 下界](research/free-exploration/2026-12-26-boundary/curtain/INVARIANT.md)只适用于保留一整层穿界磁项的模型。

[跨界研究汇总](research/2026-12-26-boundary.md) · [10 条接触图链](research/free-exploration/2026-12-26-boundary/signs/MEASURE.md) · [18 条双副本链](research/free-exploration/2026-12-26-boundary/replica/README.md) · [原始表独立复算](research/free-exploration/2026-12-26-boundary/replica/row_audit.txt)

## 快速复现

从仓库根目录运行。第一条核对文档和发布清单，第二条重放早期证书，第三条核验六阶漂移的有限输入，第四条重放选定的虚时间模块。Python 3.11 或更新版本。

```sh
python3 -BOS reproduce/check_release.py
python3 -BOS reproduce/verify_all.py
python3 -BOS research/free-exploration/2026-12-26-gap/verify.py
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only probe flux reveal signs replica
```

[分模块复跑说明](REPLAY.md)列出完整重建、数值依赖及各项核验的范围。解析证明需要另行审读。[历史公式阅读版](docs/RENDERED_REPORTS.md)和[论文式 note](paper/research-note-2026-11-19.pdf)保留原阶段范围。

## 阅读与维护

新推导按日期保存在 `research/`，原始代码和数据留在对应模块。新增结果时同步维护[主题索引](docs/TOPIC_INDEX.md)、计划、证明状态、结果表、复现说明与历史。`legacy/` 和 `archive/` 保存历史输入。发布校验见[上传说明](PUBLISH.md)。
