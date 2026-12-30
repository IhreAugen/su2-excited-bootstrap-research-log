# SU(2) excited-spectrum bootstrap research log

**[三篇分稿 · papers 分支](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper)** · [第一篇正文及证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap) · [新证明记录](research/2026-12-28-periodic.md) · [相邻盒热迹判据](research/free-exploration/2026-12-28-periodic/ratios/README.md)

**[论文初稿 PDF · 三维 SU(2) 哈密顿格点规范理论的物理谱隙](paper/no-band-counting-2026-12-27/manuscript.pdf)** · [源码、证明与复算](paper/no-band-counting-2026-12-27/README.md)

[研究导读](docs/RESEARCH_GUIDE.md) · [按问题查证明和数据](docs/TOPIC_INDEX.md) · [研究计划](RESEARCH_PLAN.md) · [结果表](docs/RESULTS.md) · [证明状态](docs/PROOF_STATUS.md) · [复现](REPLAY.md) · [历史](HISTORY.md)

这里研究固定格距、连续时间的三维周期立方格。每条边保留完整 SU(2) 电表示，顶点满足无外荷 Gauss 约束。取 $`G_L=H_L/\kappa=\sum_e C_e-r\sum_p \tfrac12\operatorname{Tr}U_p`$，用 $`m_L`$ 表示 $`G_L`$ 的第一物理激发能与真空能之差。目标是让下界在 $`L\to\infty`$ 时仍严格为正。

**当前结论**　[分段使用八阶证书](research/free-exploration/2026-12-28-periodic/trace60/WINDOW.md)得到体积一致正隙。$`0\le r\le0.77`$ 时下界为 $`1/80`$，$`0\le r\le0.774`$ 时为 $`1/150`$。最宽区间满足
```math
0\le r\le 0.775,\qquad L\ge3
\quad\Longrightarrow\quad m_L\ge 1/875.
```
[周期真空的局部迹范数收敛](research/free-exploration/2026-12-28-periodic/limit/README.md)给出同一区间的无限格点纯态，物理 GNS 谱隙保留上述下界。另有[两块增长区域之间的关联界](research/free-exploration/2026-12-28-periodic/limit/CLUSTER.md)。

**[短盒在 $`r=1`$ 的激发热迹](research/2026-12-30-shortheat.md)**　空间递推保持原样。$`T=5,6`$ 时，激发能分别从 6.03 和 4.66 起的[尾和](research/free-exploration/2026-12-28-periodic/shortheat/PHASE.md)小于 $`10^{-5}`$。[多顶点配对](research/free-exploration/2026-12-28-periodic/shortheat/VERTEX.md)给出时间 5、6 的激发迹上界 195、129。[短盒低谱](research/free-exploration/2026-12-28-periodic/shortheat/MULTIPLET.md)给出三种磁缝下的全隙下界 0.197318、正通量隙下界 0.317302。[中性分层](research/free-exploration/2026-12-28-periodic/shortheat/NEUTRAL.md)把两个热迹目标的共同充分时间降至 35，尚未达到 5 至 6。 [新限制](research/free-exploration/2026-12-28-periodic/shortheat/BRIDGE.md)排除了从 $`r_{\rm aux}\le0.83`$ 整体比较的两种办法。 [全偶面](research/free-exploration/2026-12-28-periodic/shortheat/BARRIER.md)还给出了立方体估计在任意辅助耦合下的限制。

[七阶末列分层](research/free-exploration/2026-12-28-periodic/trace60/COLUMN.md)到 0.716 给 $`2/625`$。[此前的扭转比较](research/free-exploration/2026-12-28-periodic/twist/README.md)到 0.707 给 $`21/5591`$，到 0.7055 给 $`140/11099`$。[谱切线与第四矩](research/free-exploration/2026-12-28-periodic/tangent/README.md)到 0.705 给 $`75/11438`$，到 0.70 给 $`270/11149`$，到 0.69 给 $`200/3641`$。[二阶矩](research/free-exploration/2026-12-28-periodic/variance/README.md)到 0.68 给 $`75/1136`$。此前的[半周期平移](research/free-exploration/2026-12-28-periodic/shear/README.md)到 0.6 给 $`2460/9721`$。[此前的短周期压力法](research/free-exploration/2026-12-28-periodic/lever/README.md)覆盖到 0.66069。[上次逐轨道估计](research/free-exploration/2026-12-28-periodic/profiles/README.md)覆盖到 0.6124。[原六阶表](research/free-exploration/2026-12-28-periodic/sixth/README.md)到 0.528 给 $`20/173`$，到 0.5 给 $`5/27`$。保留[五阶弦界](research/free-exploration/2026-12-28-periodic/kinetic/README.md)作对照。[双时间传播](research/free-exploration/2026-12-28-periodic/separate/README.md)在原参数下已覆盖至 0.507。[此前的五阶试探态](research/free-exploration/2026-12-28-periodic/fifth/README.md)在 $`r\le0.406`$ 给出 $`3/20`$，在 $`r\le0.35`$ 给出 $`19/80`$。[两立方盒的十六行证书](research/free-exploration/2026-12-28-periodic/boost/README.md)在 $`r\le1/3`$ 给出 $`0.11`$，在 $`r\le2/9`$ 给出 $`0.625`$。证明用完整的物理热迹覆盖全部中心通量。两个小盒中只需低次试探态的内积和剩余空间的算子下界。在重合区间，[第一篇正文及证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap)在 $`L\ge6`$ 给出 $`0\le r\le 2/9`$ 时 $`m_L\ge0.360`$，在 $`0\le r\le0.22309`$ 仍有 $`m_L\ge0.159`$。此前的[独立复算](research/2026-12-27-independent.md)保留作对照。**均匀 $`r=1`$ 的体积一致正隙仍未证明。** [周期热迹判据](research/2026-12-28-periodic.md)明确了一个足够的有限盒比值。连续极限另需控制格距、耦合和能量单位。

单个 [54 面辅助盒](research/free-exploration/2026-12-28-periodic/window52/README.md) $`A=(2,3,3)`$ 在 $`0\le r\le1`$ 有 $`m_A\ge317/5000`$，到 $`1.023`$ 仍有 $`0.001819756`$。均匀 $`r=1`$ 时，[每面真空压力](research/free-exploration/2026-12-28-periodic/cube2/README.md)在 $`[0.082047272023687,0.0836548]`$ 内。对 $`L\ge6`$，[斜切面两侧加性读数的相关系数](research/free-exploration/2026-12-28-periodic/cube2/ANGLE.md)至多为 0.62269493。跨时刻乘积仍未覆盖。[七阶试探的限制](research/free-exploration/2026-12-28-periodic/shear/CEILING.md)说明现有 28 条路径加上七阶立方盒也达不到 1。[磁接缝分组的必要条件](research/free-exploration/2026-12-28-periodic/seamcost/README.md)进一步覆盖 $`s\le0.016,\ x\ge4.12`$ 内的任意传播参数。[继续跟踪空间伸长](research/free-exploration/2026-12-28-periodic/seamcost/EIGHT.md)得到 $`s/x\lt1/110`$。即使给出真实立方盒热迹并允许任意虚时间，当前判据与八阶立方盒试探在 $`[0.999,1]`$ 也无法同时满足要求。[十六阶连通表与八阶试探矩阵](research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)已由两套求和程序核对。全部 214232 个词的[直接压力](research/free-exploration/2026-12-28-periodic/eighth/fraction16.txt)均与电能导数相等。

原格 $`r=1`$ 的[自旋截断误差](research/free-exploration/2026-12-28-periodic/THERMAL.md)已可定量控制。例如每边取 $`j\le7/2`$，若两个有限物理热迹之比 $`Z_{12}^{[8]}(12)/Z_6^{[8]}(6)^{16}`$ 达到 $`49/50`$ 即足够。还需计算这个比值。

## 研究思路

测出一种激发给出上界。要给出下界，还要排除与探针正交的更低能态。下表列出已检验的做法。

| 问题 | 已有结果 | 核心推导 |
| --- | --- | --- |
| 有限窗口怎样排除真空并恢复高自旋？ | 二维小环面完成 63 维物理矩阵，三维保留受限对偶及失败点 | [两能级证书](docs/CERTIFICATE_INTERFACE.md) · [准确账本](results/finite_certificates.md) |
| 在强耦合区能否确定最低态？ | $`L\ge8`$ 时三支低带构造到 0.15，最低点在零动量立方标量的证明到 0.1017 | [局域奇矩](research/2026-12-25-local-gap.md) · [三支谱](research/free-exploration/2026-12-26-boundary/pole/README.md) |
| 无需预先数出低能态，怎样排除过低的能量？ | 对数真空漂移直接约束任意激发，[分稿](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap)覆盖至 $`0.22309`$。同一小漂移条件无法达到 1 | [六阶下界及方法限制](research/free-exploration/2026-12-26-gap/DRIFT.md) |
| 怎样把两个小盒的有限计算推广到所有周期？ | [小盒控制完整热迹](research/free-exploration/2026-12-28-periodic/trace60/EIGHTH.md)，大盒只取试探态，已在 $`0\le r\le0.774`$ 验证 | [重叠积分](research/free-exploration/2026-12-28-periodic/overlap/GRAM.md) · [全谱传播](research/free-exploration/2026-12-28-periodic/separate/PROOF.md) · [半周期平移](research/free-exploration/2026-12-28-periodic/shear/SHIFT.md) · [磁扭转](research/free-exploration/2026-12-28-periodic/twist/FIRST.md) |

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
