# 按问题查证明和数据

[从头读研究导读](RESEARCH_GUIDE.md) · [当前计划](../RESEARCH_PLAN.md) · [证明状态](PROOF_STATUS.md) · [结果表](RESULTS.md) · [历史](../HISTORY.md) · [复现](../REPLAY.md)

这里把 [跨界研究总览](../research/2026-12-26-boundary.md)和前期工作按物理问题重排。展开标题即可查看原稿。标题保留各阶段用语，适用范围以正文为准。

## 均匀模型的短盒热迹与体积一致下界

- [原来的虚时间判据和空间传播](../research/free-exploration/2026-12-28-periodic/trace60/WINDOW.md) · [短盒问题和每轮进展](../research/2026-12-30-shortheat.md) · [短盒复算](../research/free-exploration/2026-12-28-periodic/shortheat/README.md)
- [两盒压力差](../research/free-exploration/2026-12-28-periodic/shortheat/INPUT.md) · [辅助算符的限制](../research/free-exploration/2026-12-28-periodic/shortheat/BRIDGE.md) · [单一热迹估计的限制](../research/free-exploration/2026-12-28-periodic/shortheat/BARRIER.md)
- [相干性](../research/free-exploration/2026-12-28-periodic/shortheat/COHERENCE.md) · [高区带内界](../research/free-exploration/2026-12-28-periodic/shortheat/STRIP.md) · [多顶点角动量](../research/free-exploration/2026-12-28-periodic/shortheat/VERTEX.md) · [激发谱分层](../research/free-exploration/2026-12-28-periodic/shortheat/MULTIPLET.md)
- [末列分层对真空归一化的限制](../research/free-exploration/2026-12-28-periodic/shortheat/LASTLAYER.md)
- [按闭合面同调类合并磁缝](../research/free-exploration/2026-12-28-periodic/shortheat/HOMOLOGY.md)
- [精确辅助迹在联合求和中的限制](../research/free-exploration/2026-12-28-periodic/shortheat/THRESHOLD.md)
- [二周期盒的方格配对与中性激发](../research/free-exploration/2026-12-28-periodic/shortheat/HINGE.md)
- [磁平移的成对谱与电中心联合求和](../research/free-exploration/2026-12-28-periodic/shortheat/ROTORS.md)
- [精确辅助迹仍留下的误差](../research/free-exploration/2026-12-28-periodic/shortheat/FLOOR.md)
- [两次空间伸长的联合中心投影](../research/free-exploration/2026-12-28-periodic/shortheat/CHARACTERS.md)
- [二周期盒八种磁扭转的真空能](../research/free-exploration/2026-12-28-periodic/shortheat/MAGNETIC.md)
- [从二周期盒估计原短盒的有限时间热迹](../research/free-exploration/2026-12-28-periodic/shortheat/LIFT.md)
- [二周期盒的全部电通量和九个谱下界](../research/free-exploration/2026-12-28-periodic/shortheat/SMALLBOX.md)
- [总电通量奇偶与早期热迹](../research/free-exploration/2026-12-28-periodic/shortheat/CENTRE.md)
- [六步回路与磁势梯度](../research/free-exploration/2026-12-28-periodic/shortheat/STAPLES.md)
- [十六点覆盖与中心符号的抵消](../research/free-exploration/2026-12-28-periodic/shortheat/PATCH16.md)
- [逐闭合面分配与短轴中心投影](../research/free-exploration/2026-12-28-periodic/shortheat/COLOURS.md)
- [双对易子改进下的六扇区谱界](../research/free-exploration/2026-12-28-periodic/shortheat/COUPLED.md)
- [小立方体的 动能窗口与短盒双对易子](../research/free-exploration/2026-12-28-periodic/shortheat/CURVATURE.md)
- [六个扇区与逐层真空能](../research/free-exploration/2026-12-28-periodic/shortheat/BANDS.md) · [所有标量压力线的两层检验](../research/free-exploration/2026-12-28-periodic/shortheat/TWO_LEVELS.md)
- [去常数的限制](../research/free-exploration/2026-12-28-periodic/shortheat/NEUTRAL.md) · [高区梯度与单方格投影](../research/free-exploration/2026-12-28-periodic/shortheat/STAR.md)

## 1　怎样检查一份能隙证书

先核对能量单位和体积，再找电窗口、补空间误差和原始参数。单方格扩基与四静态源使用不同的物理空间。

<details>
<summary>有限矩阵、解析输入与历史版本</summary>

- [两能级占据与电尾恢复](../docs/CERTIFICATE_INTERFACE.md)
- [真空矩上界](../docs/MOMENT_GAP_UPPER_BOUND.md)
- [有限证书分数账本](../results/finite_certificates.md)
- [机器可读账本](../results/finite_certificates.json)
- [完整二维矩阵](../legacy/full_backend/torus_2d_L2_certificate.json)
- [独立 Haar 重建](../legacy/full_backend/independent.py)
- [11 月论文稿](../paper/research-note-2026-11-19.pdf)
- [论文源文件](../legacy/note_20261119/source/note.tex)
- [历史公式阅读版](../docs/RENDERED_REPORTS.md)
- [文献对照](../docs/LITERATURE.md)
- [归档复核](../research/2026-12-10-release-audit.md)
- [验证程序](../reproduce/)
- [发布说明](../PUBLISH.md)

</details>

<details>
<summary>固定支撑的上界、动量原型、体积核验与四静态源</summary>

- [2026-12-24 激发谱与静态源研究补充](../research/free-exploration/2026-12-24-collected/README.md)
- [GitHub 公式阅读副本](../research/free-exploration/2026-12-24-collected/GITHUB_MATH.md)

- [SU(2)：固定方格支撑的多项式激发扩基](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/README.md)
- [同一方格支撑下的 SU(2) 激发变分上界](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/GITHUB_UPDATE.md)
- [SU(2) 固定空间支撑的多项式激发扩基：推导、认证与成本](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/REPORT.github.md)
- [对应原文 · REPORT.md](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/REPORT.md)
- [接入现有真空矩 SDP](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/SDP_EXPORT.github.md)
- [对应原文 · SDP_EXPORT.md](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/SDP_EXPORT.md)
- [多项式激发上界：真空矩 SDP 的认证接口](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/sdp_notes.github.md)
- [对应原文 · sdp_notes.md](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/sdp_notes.md)
- [单方格无限角色塔：精确截断与真空矩证书](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/spectral_notes.github.md)
- [对应原文 · spectral_notes.md](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/spectral_notes.md)
- [不扩大空间支撑的 SU(2) 多项式激发：独立理论审计](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/theory_audit.github.md)
- [对应原文 · theory_audit.md](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/theory_audit.md)

- [四静态源的矩形推广](../research/free-exploration/2026-12-24-collected/four-static-sources/README.md)
- [矩形四静态源的强耦合展开](../research/free-exploration/2026-12-24-collected/four-static-sources/SU2-four-sources.github.md)
- [对应原文 · SU2-four-sources.md](../research/free-exploration/2026-12-24-collected/four-static-sources/SU2-four-sources.md)

- [动量分辨的真空矩原型](../research/free-exploration/2026-12-24-collected/momentum-prototype/README.md)

- [有限时间正性不能独自证明转移谱下界：精确隐藏低能态反例](../research/free-exploration/2026-12-24-collected/transfer-contraction-regression/README.md)

- [SU(2) 固定格距谱隙与静态源的核验材料](../research/free-exploration/2026-12-24-collected/volume-gap-checks/README.md)
- [从镜像阈值到纯规范谱隙](../research/free-exploration/2026-12-24-collected/volume-gap-checks/SU2-volume-gap.github.md)
- [对应原文 · SU2-volume-gap.md](../research/free-exploration/2026-12-24-collected/volume-gap-checks/SU2-volume-gap.md)

</details>

## 2　强耦合下为什么能排除漏态

求全谱下界先读六阶漂移。若要确定最低支在哪里，转到三支谱及其补空间证明。真空压力、绕行能和磁极点的级数分别保存。

<details>
<summary>局域奇矩、三阶消元与六阶漂移</summary>

- [局域奇矩审查与撤回值](../research/2026-12-25-local-gap.md)
- [第一轮独立推导](../research/free-exploration/2026-12-25-local-gap/FIRST_PASS.md)
- [修订证明](../research/free-exploration/2026-12-25-local-gap/PROOF.md)
- [局域奇矩准确端点](../research/free-exploration/2026-12-25-local-gap/check.json)
- [免计数下界总览](../research/2026-12-26-gap.md)
- [漂移主控及必要条件](../research/free-exploration/2026-12-26-gap/DRIFT.md)
- [波函数与字符投影的独立逐块复核](../research/free-exploration/2026-12-27-independent/CERTIFICATE.md)
- [完整六阶账本复算](../research/free-exploration/2026-12-26-gap/full.txt)
- [共边双面与非均匀拼接](../research/free-exploration/2026-12-26-gap/TILES.md)

</details>

<details>
<summary>三支低带、极点位置与全阶尾项</summary>

- [用虚时间的磁响应确定低能谱](../research/free-exploration/2026-12-26-boundary/pole/README.md)
- [无限体积的整段谱和三个动量分支](../research/free-exploration/2026-12-26-boundary/pole/BAND.md)
- [何时标量极点就是全物理谱隙](../research/free-exploration/2026-12-26-boundary/pole/BOUND.md)
- [12 月 27 日复核记录](../research/free-exploration/2026-12-26-boundary/pole/CHECKS.md)
- [从虚时间二点函数在自由能量三处提取解析分支](../research/free-exploration/2026-12-26-boundary/pole/FREQUENCY.md)
- [用收敛的图空间控制磁响应](../research/free-exploration/2026-12-26-boundary/pole/GRAPH.md)
- [两条不同的路线计算相同的极点](../research/free-exploration/2026-12-26-boundary/pole/METHODS.md)
- [沿基本面连续传播时保留四条腿的约束](../research/free-exploration/2026-12-26-boundary/pole/POWERS.md)
- [从五阶列和十二步传播推到任意阶](../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)
- [一次融合返回短环的三条界](../research/free-exploration/2026-12-26-boundary/pole/RETURN.md)
- [固定一个输入方格的五阶高壳列](../research/free-exploration/2026-12-26-boundary/pole/ROOTED.md)
- [从高电壳返回六边环的代价](../research/free-exploration/2026-12-26-boundary/pole/SIX.md)
- [两个磁探针分别放在不同的面上](../research/free-exploration/2026-12-26-boundary/pole/SPACE.md)

</details>

<details>
<summary>真空压力、绕行能量与磁响应</summary>

- [原三维均匀格的十二阶真空压力与轴向磁响应](../research/free-exploration/2026-12-26-boundary/bulk/README.md)
- [同一张词表的两种有理数算法](../research/free-exploration/2026-12-26-boundary/bulk/ALGEBRA.md)
- [十四阶压力和十二阶静态磁响应](../research/free-exploration/2026-12-26-boundary/bulk/FOURTEEN.md)
- [任意阶的最远两层，只含一个正算子的幂](../research/free-exploration/2026-12-26-boundary/bulk/FRONT.md)
- [只保留后续仍会用到的普通链路](../research/free-exploration/2026-12-26-boundary/bulk/MARGINAL.md)
- [直绕行通量的单位长度能量到十二阶](../research/free-exploration/2026-12-26-boundary/string/README.md)
- [直绕行参考态上的两套精确计算](../research/free-exploration/2026-12-26-boundary/string/ALGEBRA.md)
- [把直绕行线的能量差化为局部连通系数](../research/free-exploration/2026-12-26-boundary/string/PIN.md)
- [任意周长的第一项横向色散](../research/free-exploration/2026-12-26-boundary/string/TUNNEL.md)
- [边角两时间相关的六阶检验](../research/free-exploration/2026-12-26-boundary/susceptibility/README.md)

</details>

## 3　哪些观测能读出整个物理谱

中性短历史和非零通量排序解决探针覆盖。对称性约化限定可见空间，谱权随体积变小会影响有限时间测量。

<details>
<summary>中性探针与中心通量排序</summary>

- [三步路径的短虚时间历史可以探测整个中性物理谱](../research/free-exploration/2026-12-26-boundary/probe/README.md)
- [从路径乘积构造单边转动与方格矩阵](../research/free-exploration/2026-12-26-boundary/probe/CONTROL.md)
- [三阶和规则及双时刻观测的上下界](../research/free-exploration/2026-12-26-boundary/probe/CUBIC.md)
- [用角上的混合梯度逐层恢复，再处理绕行通量](../research/free-exploration/2026-12-26-boundary/probe/GROWTH.md)
- [两个时刻的矩阵内积测到哪一部分物理谱](../research/free-exploration/2026-12-26-boundary/probe/KINETIC.md)
- [在体积极限中保持三步历史的生成能力](../research/free-exploration/2026-12-26-boundary/probe/LIMIT.md)
- [磁势和时间路径的中点公式](../research/free-exploration/2026-12-26-boundary/probe/MIDPOINT.md)
- [连续时间路径上检验二次探针](../research/free-exploration/2026-12-26-boundary/probe/SAMPLE.md)
- [非零中心通量的最低态由一条直绕行线读出](../research/free-exploration/2026-12-26-boundary/flux/README.md)
- [低密度加两盒退关联排除绕行](../research/free-exploration/2026-12-26-boundary/flux/CROSS.md)
- [沿绕行方向反射，保留物理 Gauss 约束](../research/free-exploration/2026-12-26-boundary/flux/CUT.md)
- [只用切口数据可以生成整个单侧空间](../research/free-exploration/2026-12-26-boundary/flux/HALF.md)
- [中性谱流与单通量内的关联估计](../research/free-exploration/2026-12-26-boundary/flux/LOCAL.md)
- [原均匀格上的直绕行线和一次绕行变形](../research/free-exploration/2026-12-26-boundary/flux/SAMPLE.md)
- [为什么最低算符核严格为正](../research/free-exploration/2026-12-26-boundary/flux/STRICT.md)
- [用空间传递单独核对通量排序](../research/free-exploration/2026-12-26-boundary/flux/TRACE.md)
- [沿耦合路径只需控制中性隙](../research/free-exploration/2026-12-26-boundary/flux/UNWIND.md)

</details>

<details>
<summary>长圈传播、直绕行谱权与电自旋路径</summary>

- [原均匀格在耦合一处的长圈轨迹与低能谱权](../research/free-exploration/2026-12-26-boundary/holonomy/README.md)
- [在短时间内保留每条边的自由电能](../research/free-exploration/2026-12-26-boundary/holonomy/BRIDGE.md)
- [整条乘积轨迹和直线谱权的检查](../research/free-exploration/2026-12-26-boundary/holonomy/CHECKS.md)
- [先控制任意不重复链路的连续群字](../research/free-exploration/2026-12-26-boundary/holonomy/ENTROPY.md)
- [只观察整个群字时，前缀转动还剩多少噪声](../research/free-exploration/2026-12-26-boundary/holonomy/FILTER.md)
- [同时连续观察多个圈](../research/free-exploration/2026-12-26-boundary/holonomy/JOINT.md)
- [连续观察一个有序群字时，各条边的漂移有多大](../research/free-exploration/2026-12-26-boundary/holonomy/LOCAL.md)
- [长圈产生的态有多少低能谱权](../research/free-exploration/2026-12-26-boundary/holonomy/SPECTRUM.md)
- [混合导数和有序的漂移乘积一起估计](../research/free-exploration/2026-12-26-boundary/holonomy/TRIANGLE.md)
- [耦合一处的真实绕行最低态及其直线谱权](../research/free-exploration/2026-12-26-boundary/holonomy/WINDING.md)
- [低能态中电通量路径的长度与转弯](../research/free-exploration/2026-12-26-boundary/electric/README.md)
- [低能态里哪些带通量的图样很少见](../research/free-exploration/2026-12-26-boundary/electric/PATHS.md)
- [降低任选链路的电能系数](../research/free-exploration/2026-12-26-boundary/electric/PRESSURE.md)
- [对虚时间传播加电自旋权重](../research/free-exploration/2026-12-26-boundary/electric/TILT.md)

</details>

<details>
<summary>动量、点群与无标签的方格记录</summary>

- [沿途只检验一个方向的零动量](../research/free-exploration/2026-12-26-boundary/momentum/README.md)
- [将三维动量缩到一条轴上任意固定的零点邻域](../research/free-exploration/2026-12-26-boundary/momentum/AXIS.md)
- [总和湮灭乘积真空时的局部估计](../research/free-exploration/2026-12-26-boundary/momentum/CANCEL.md)
- [对存在低能平移本征态的假设给出单边概率上界](../research/free-exploration/2026-12-26-boundary/momentum/DENSITY.md)
- [在同一格上放置两份低激发，比对谱窗维数](../research/free-exploration/2026-12-26-boundary/momentum/DOUBLE.md)
- [快速局域化的谱流与能量差滤波](../research/free-exploration/2026-12-26-boundary/momentum/FILTER.md)
- [沿途只检验总磁量的普通二点函数](../research/free-exploration/2026-12-26-boundary/momentum/MAGNETIC.md)
- [隔离有限维谱窗时如何选区](../research/free-exploration/2026-12-26-boundary/momentum/MIXED.md)
- [只用全零动量控制局部谱及所有薄片的低频权重](../research/free-exploration/2026-12-26-boundary/momentum/PAIR.md)
- [用少量占据位置选出一个可以制备低态的稀疏区域](../research/free-exploration/2026-12-26-boundary/momentum/PIN.md)
- [同一动量和同一中心通量中的维数上界](../research/free-exploration/2026-12-26-boundary/momentum/RANK.md)
- [只保留完全立方不变的标量](../research/free-exploration/2026-12-26-boundary/momentum/SCALAR.md)
- [单边概率比体积平方根的倒数再小任意个对数因子](../research/free-exploration/2026-12-26-boundary/momentum/SMALL.md)
- [沿途容许低能谱重，不要求磁量有严格硬隙](../research/free-exploration/2026-12-26-boundary/momentum/WEIGHT.md)
- [沿途只需一个全零动量的中性标量](../research/free-exploration/2026-12-26-boundary/momentum/ZERO.md)
- [连续记录无标签方格半迹，就能在一个固定虚时间间隔检验标量隙](../research/free-exploration/2026-12-26-boundary/histogram/README.md)
- [只记录四个或七个磁总和](../research/free-exploration/2026-12-26-boundary/histogram/COLORS.md)
- [用共边梯度和三面混合导数恢复群元](../research/free-exploration/2026-12-26-boundary/histogram/FRAMES.md)
- [两个实读数的全谱等式和一个读数的长时间率](../research/free-exploration/2026-12-26-boundary/histogram/FULL.md)
- [从无标签的共边关系恢复格子](../research/free-exploration/2026-12-26-boundary/histogram/GRAPH.md)
- [总磁量加三个局部标记，达到全中性隙的有限时间等式](../research/free-exploration/2026-12-26-boundary/histogram/MARK.md)
- [三个相邻位置的一个实信号探测全部中性谱](../research/free-exploration/2026-12-26-boundary/histogram/ONE.md)

</details>

## 4　怎样把局部估计传到全谱

一种方法在带边界的时空盒上证明方差不等式。另一种方法只要求在真空路径律中，两段有限记录之间的最大相关随体积下降。

<details>
<summary>全谱判据、厚层、时间窗与电谱矩</summary>

- [时空盒判据与任意正耦合的有限体积界](../research/free-exploration/2026-12-26-gap/TIME.md)
- [从两侧的相关到单侧的条件期望](../research/free-exploration/2026-12-26-boundary/SEPARATOR.md)
- [把跨界估计压缩到三种厚层](../research/free-exploration/2026-12-26-boundary/BLOCKS.md)
- [用单端窗口检验整条时间路径的最大相关](../research/free-exploration/2026-12-26-boundary/WINDOWS.md)
- [单端连续路径检验的有限矩阵化](../research/free-exploration/2026-12-26-boundary/FINITE.md)
- [单时刻检验只需有限个电谱矩](../research/free-exploration/2026-12-26-boundary/compression/README.md)
- [多层传递与互相正交的虚时间噪声](../research/free-exploration/2026-12-26-boundary/flow/README.md)
- [用一个复耦合热迹控制跨时间的传播](../research/free-exploration/2026-12-26-boundary/zeros/README.md)
- [从复谱增长率到虚时间圆周的零点](../research/free-exploration/2026-12-26-boundary/zeros/JENSEN.md)
- [一个可证伪的猜测，低温零点能否全部留在虚轴](../research/free-exploration/2026-12-26-boundary/zeros/OFF_AXIS.md)
- [起始圆盘不需要数第一能带](../research/free-exploration/2026-12-26-boundary/zeros/SEED.md)

</details>

<details>
<summary>中性矩阵、异常历史与条件重抽</summary>

- [只从有限读数判断长时间是否失隙](../research/free-exploration/2026-12-26-boundary/reveal/README.md)
- [两种固定精度的读数](../research/free-exploration/2026-12-26-boundary/reveal/ALPHABET.md)
- [固定读数后的两端为何退关联](../research/free-exploration/2026-12-26-boundary/reveal/BRIDGE.md)
- [用远端条件概率控制整段历史](../research/free-exploration/2026-12-26-boundary/reveal/DISTANT.md)
- [揭示一个随机切口，逐尺度保留方差](../research/free-exploration/2026-12-26-boundary/reveal/PLANES.md)
- [一次多告诉一条链路的完整历史](../research/free-exploration/2026-12-26-boundary/reveal/RANDOM.md)
- [即使按真实环境平均，最大分量的预测力仍会发散](../research/free-exploration/2026-12-26-boundary/reveal/RARE.md)
- [固定弱耦合点与任意端权的限制](../research/free-exploration/2026-12-26-boundary/reveal/SCALE.md)
- [中性低谱对大块近中心磁面的回避](../research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)
- [同一通量的第二个能量能降到哪里](../research/free-exploration/2026-12-26-boundary/reveal/SECOND.md)
- [如果单通量趋零，长时间还会留下哪些信号](../research/free-exploration/2026-12-26-boundary/reveal/SIGNS.md)
- [在真实外部下平均，允许少量预测力很强的环境](../research/free-exploration/2026-12-26-boundary/reveal/TAIL.md)
- [归一化末端预测、二态取等例与全边短窗](../research/free-exploration/2026-12-27-independent/OBSERVATION.md)
- [单时刻读数的精度与误差](../research/free-exploration/2026-12-27-independent/SNAPSHOT.md)
- [稀疏网格上有限读数的对数时间判据](../research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md)
- [在实际周期格上只删一组链路，再测零频预测误差](../research/free-exploration/2026-12-26-boundary/erase/README.md)
- [共面邻接下的有限分量着色](../research/free-exploration/2026-12-26-boundary/erase/PALETTE.md)

</details>

<details>
<summary>单面半迹、闭合回路和完整时间响应</summary>

- [无荷闭合方格与整个外部历史之间的相关](../research/free-exploration/2026-12-26-boundary/neutral/README.md)
- [用过去的路径选转动方向](../research/free-exploration/2026-12-26-boundary/neutral/CAUSAL.md)
- [两个半空间的全路径相关与总虚时间频率](../research/free-exploration/2026-12-26-boundary/neutral/CONE.md)
- [有限周期格上保留全部非线性对侧的方格频率界](../research/free-exploration/2026-12-26-boundary/neutral/CONE_FINITE.md)
- [无荷路径流的全时间上界](../research/free-exploration/2026-12-26-boundary/neutral/CURRENT.md)
- [从一个可局部转动的方向到全部时间频率](../research/free-exploration/2026-12-26-boundary/neutral/FREQUENCY.md)
- [全部方格线性信号的低频问题可以化为一个实数](../research/free-exploration/2026-12-26-boundary/neutral/KUBO.md)
- [长圈上的非线性观测与整段外部路径](../research/free-exploration/2026-12-26-boundary/neutral/LOOPS.md)
- [空间反射、绕行修正和横向动量](../research/free-exploration/2026-12-26-boundary/neutral/REFLECTION.md)
- [八条独立边达到四分之一](../research/free-exploration/2026-12-26-boundary/neutral/RESOLVENT.md)
- [局部转动产生的不可预测部分](../research/free-exploration/2026-12-26-boundary/neutral/SCORE.md)
- [原均匀周期格的层间零频响应](../research/free-exploration/2026-12-26-boundary/neutral/TORUS.md)
- [由所有平移的总方差控制跨界最大相关](../research/free-exploration/2026-12-26-boundary/neutral/TRANSFER.md)
- [顶点电流对邻面完整路径的相关小于四分之一](../research/free-exploration/2026-12-26-boundary/neutral/WARD.md)
- [单个穿界方格的全时间路径上界](../research/free-exploration/2026-12-26-boundary/innovations/README.md)
- [用观测历史的条件响应控制跨界传播](../research/free-exploration/2026-12-26-boundary/innovations/FILTER.md)
- [先积分法向边，再估计穿界磁力](../research/free-exploration/2026-12-26-boundary/innovations/FORCE.md)
- [完整空间盒的单时刻判据与边界算子](../research/free-exploration/2026-12-26-boundary/innovations/PLANE.md)
- [固定观测历史下的切片估计](../research/free-exploration/2026-12-26-boundary/innovations/SAMPLE.md)
- [单方格的滤波上界与任意方向时变场](../research/free-exploration/2026-12-26-boundary/innovations/TILT.md)

</details>

<details>
<summary>带荷路径、双窗与能量密度</summary>

- [原均匀模型上带顶点规范荷的任意路径函数](../research/free-exploration/2026-12-26-boundary/gauge/README.md)
- [在一个顶点的跨组面上加入观察噪声](../research/free-exploration/2026-12-26-boundary/gauge/CHANNEL.md)
- [常数核验及混合表示积分](../research/free-exploration/2026-12-26-boundary/gauge/CHECKS.md)
- [从入射腿拆出一条完整的共同转动](../research/free-exploration/2026-12-26-boundary/gauge/ROTATION.md)
- [整体中性时，分别转动两个时间窗](../research/free-exploration/2026-12-26-boundary/gauge/WINDOWS.md)
- [斜切面上的带荷响应](../research/free-exploration/2026-12-26-boundary/charged/README.md)
- [真实均匀格的能量密度和跨界关联](../research/free-exploration/2026-12-26-boundary/pressure/README.md)
- [斜切面上端点匹配的全频率上界](../research/free-exploration/2026-12-26-boundary/pressure/ANGLE.md)
- [真实方格的二阶矩和一次索引纠错](../research/free-exploration/2026-12-26-boundary/pressure/SECOND.md)
- [闭合磁面的响应与统一压力](../research/free-exploration/2026-12-26-boundary/diagonal/README.md)
- [从磁响应到与任意外部历史的夹角](../research/free-exploration/2026-12-26-boundary/diagonal/ANGLE.md)
- [有限环面的三取向响应矩阵](../research/free-exploration/2026-12-26-boundary/diagonal/AXIS.md)
- [算法复核和失败记录](../research/free-exploration/2026-12-26-boundary/diagonal/CHECKS.md)
- [先传递有限改变量，再在线性响应处求导](../research/free-exploration/2026-12-26-boundary/diagonal/LIMIT.md)
- [用两条对角方向合并耦合](../research/free-exploration/2026-12-26-boundary/diagonal/MIRROR.md)

</details>

## 5　原格单通量的下界还差什么

热平均已有面积代价的下界。局部核比和虚时间耗散分别检验最坏边界和实际开时间路径。辅助重抽的时钟与物理虚时间分开计。

<details>
<summary>整层反号、端点与传播判据</summary>

- [先积分两张切向平面，再比较整层反号的两个核](../research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)
- [只对一个法向层和相邻两平面取桥](../research/free-exploration/2026-12-26-boundary/signs/LOCAL_BRIDGE.md)
- [沿真实虚时间累计初端符号的信息损失](../research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)
- [不先输入中性隙，改查虚时间里连续未命中的概率](../research/free-exploration/2026-12-26-boundary/signs/PERSISTENCE.md)
- [用有限时间的开链与闭环比较持续未命中](../research/free-exploration/2026-12-26-boundary/signs/LOOPS.md)
- [从全格单边热浴回到连续动能](../research/free-exploration/2026-12-26-boundary/signs/REVERSE.md)
- [原均匀格上非零通量的面积下界](../research/free-exploration/2026-12-26-boundary/membrane/README.md)
- [从单通量本征态控制有向核比](../research/free-exploration/2026-12-26-boundary/membrane/AVERAGE.md)
- [翻转时同步转动顶点标架](../research/free-exploration/2026-12-26-boundary/membrane/FRAME.md)
- [给定切向历史后的整层翻转](../research/free-exploration/2026-12-26-boundary/membrane/ROTATE.md)
- [真空中的符号检验与两个不同的条件化](../research/free-exploration/2026-12-26-boundary/membrane/SIGN.md)
- [面向单一通量方向的六边星证书](../research/free-exploration/2026-12-26-boundary/membrane/STAR.md)

</details>

<details>
<summary>正负部热平均、单球支撑与局部重合</summary>

- [热平均与单通量能量](../research/free-exploration/2026-12-26-boundary/heat/README.md)
- [原格单通量下界的面积系数](../research/free-exploration/2026-12-26-boundary/heat/ACTION.md)
- [均匀一的双层截面与单通量能量下界](../research/free-exploration/2026-12-26-boundary/heat/BASE.md)
- [双层截面的时变热桥与单通量奇收缩](../research/free-exploration/2026-12-26-boundary/heat/BRIDGE.md)
- [对 Gauss 约束求一次导数](../research/free-exploration/2026-12-26-boundary/heat/DISSIPATION.md)
- [不要求正负部等重的全物理隙下界](../research/free-exploration/2026-12-26-boundary/heat/FULL.md)
- [只看磁能即可识别哪一层被热平均](../research/free-exploration/2026-12-26-boundary/heat/LABEL.md)
- [对真实热桥逐边回收电能](../research/free-exploration/2026-12-26-boundary/heat/SPEED.md)
- [单球 Fisher 耗散的两种平方项](../research/free-exploration/2026-12-26-boundary/heat/SPHERE.md)
- [磁能与动能一起估计的虚时间下界](../research/free-exploration/2026-12-26-boundary/rotor/README.md)
- [固定外部构型后的磁能与单层动能](../research/free-exploration/2026-12-26-boundary/rotor/MAGNETIC.md)
- [外场随时间改变时的单通量收缩](../research/free-exploration/2026-12-26-boundary/rotor/MOVING.md)
- [给定部分历史后，逐对站点取范数的传播界](../research/free-exploration/2026-12-26-boundary/rotor/MOVING_WALK.md)
- [保留动能预算的单通量面积界](../research/free-exploration/2026-12-26-boundary/rotor/STATIC.md)
- [真空路径中带平行移动的横向传播](../research/free-exploration/2026-12-26-boundary/rotor/TRANSPORT.md)
- [包括中性激发的有限体积下界](../research/free-exploration/2026-12-26-boundary/rotor/VOLUME.md)
- [改一块、改一层和保留磁能](../research/free-exploration/2026-12-26-boundary/patch/README.md)
- [局部翻转、随机截面与单通量正负部的重合](../research/free-exploration/2026-12-26-boundary/patch/LOCAL.md)
- [哪些斑块能抹掉一对特定低能密度](../research/free-exploration/2026-12-26-boundary/patch/PAIR.md)
- [强迫磁面均值归零的代价](../research/free-exploration/2026-12-26-boundary/patch/WALL.md)

</details>

<details>
<summary>同一外部中的全层估计与非线性奇函数</summary>

- [同一次外部抽样里，所有截面的损失能否加起来](../research/free-exploration/2026-12-26-boundary/signs/PRODUCT.md)
- [静态慢奇函数拼成物理态的切向代价](../research/free-exploration/2026-12-26-boundary/signs/STITCH.md)
- [静态对偶的最优权总可以非负](../research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md)
- [固定纵线奇偶以后，怎样只检验单通量读数](../research/free-exploration/2026-12-26-boundary/signs/RESERVE.md)
- [长时间重抽后仍能辨认共同符号，需要什么结构](../research/free-exploration/2026-12-26-boundary/signs/LONG.md)
- [单通量观测中的异常方向如何计入动能](../research/free-exploration/2026-12-26-boundary/signs/MODES.md)
- [许多弱读数可以辨认整层符号](../research/free-exploration/2026-12-26-boundary/signs/AMPLIFY.md)
- [全强度观测的窗端误差和只用边缘分布的判据](../research/free-exploration/2026-12-26-boundary/signs/ENDPOINT.md)
- [单通量的有符号传播与逐渐揭示的高斯场](../research/free-exploration/2026-12-26-boundary/signs/GAUSS.md)
- [真实外场中，一个整层符号在对数时间内仍可恢复](../research/free-exploration/2026-12-26-boundary/signs/LABEL.md)
- [任意连续外部下的对数时间饱和](../research/free-exploration/2026-12-26-boundary/signs/UNIFORM.md)

</details>

<details>
<summary>接触图、公共端点与删键的限制</summary>

- [保留跨面磁能的符号图](../research/free-exploration/2026-12-26-boundary/signs/README.md)
- [保留磁能的中心符号重合与单通量判据](../research/free-exploration/2026-12-26-boundary/signs/GRAPH.md)
- [一段没有横向连接要付多少代价](../research/free-exploration/2026-12-26-boundary/signs/COST.md)
- [接触稀释与不读取接触群元的中心条件律](../research/free-exploration/2026-12-26-boundary/signs/THIN.md)
- [公共端点和内部连通都能使单份图判据失效](../research/free-exploration/2026-12-26-boundary/signs/STAR.md)
- [最低接触强度下，给定整行仍有许多读数接到端点](../research/free-exploration/2026-12-26-boundary/signs/COLUMN.md)
- [细网格高斯图的加权割至少线性增长](../research/free-exploration/2026-12-26-boundary/signs/SLAB.md)

</details>

<details>
<summary>树输运、协变梯度与条件磁化反例</summary>

- [给定原构型后，树输运的宏观信号仍然少见](../research/free-exploration/2026-12-26-boundary/signs/TREE.md)
- [树输运的条件二阶矩在低能平方权下趋于零](../research/free-exploration/2026-12-26-boundary/signs/MULTISCALE.md)
- [看完整段历史再选方向，需要付出多快的变化](../research/free-exploration/2026-12-26-boundary/signs/ALIGNMENT.md)
- [允许振幅集中以后，协变梯度的小本征值从哪里来](../research/free-exploration/2026-12-26-boundary/signs/TAIL.md)
- [全层最低值趋零时，局部逆算符仍能指数衰减](../research/free-exploration/2026-12-26-boundary/signs/GREEN.md)
- [每个盒都有正下界，真实条件层仍可以磁化](../research/free-exploration/2026-12-26-boundary/signs/MASS.md)
- [把所有已读的切向时间片固定，仍能遇到慢奇信号](../research/free-exploration/2026-12-26-boundary/signs/CYLINDER.md)

</details>

<details>
<summary>开口截面、低能权重与纠缠</summary>

- [开口截面的电奇偶与切面纠缠](../research/free-exploration/2026-12-26-boundary/disorder/README.md)
- [从任意正耦合到大磁耦合](../research/free-exploration/2026-12-26-boundary/disorder/COUPLING.md)
- [任意删面代价与棱角计数](../research/free-exploration/2026-12-26-boundary/disorder/DELETE.md)
- [直接平均边界上的 SU(2) 转动](../research/free-exploration/2026-12-26-boundary/disorder/FOREST.md)
- [任意电奇偶约束和边界标签](../research/free-exploration/2026-12-26-boundary/disorder/LABELS.md)
- [一次插入前后的短虚时间演化](../research/free-exploration/2026-12-26-boundary/disorder/PULSE.md)
- [平直切面上的电标签与真空纠缠](../research/free-exploration/2026-12-26-boundary/disorder/SLAB.md)
- [一个孤立方格上的两种精确尺度](../research/free-exploration/2026-12-26-boundary/disorder/SQUARE.md)

</details>

## 6　把磁面逐步接回去，哪些几何已能控制

先检查哪些磁面真的打开、强度取多少。空间支撑、插入次数与时间长度的限制不能省略。

<details>
<summary>从少数链路到整层的局部比较与反例</summary>

- [跨一个切面的首个非零算子](../research/free-exploration/2026-12-26-boundary/INTERFACE.md)
- [从两条相邻链路到短时间跨界估计](../research/free-exploration/2026-12-26-boundary/WIRES.md)
- [均匀模型在短开区间上通过整层相关检验](../research/free-exploration/2026-12-26-boundary/SHORT.md)
- [冻结切面的反例与规范自由度的作用](../research/free-exploration/2026-12-26-boundary/SHEET.md)
- [用黑点的六条边保留跨界关联的方向](../research/free-exploration/2026-12-26-boundary/STARS.md)
- [六边条件判据的严格反例](../research/free-exploration/2026-12-26-boundary/stars/README.md)
- [高斯辅助变量与单点分摊的反例](../research/free-exploration/2026-12-26-boundary/stars/GAUSSIAN.md)
- [共边双方格的整段时间关联](../research/free-exploration/2026-12-26-boundary/book/README.md)
- [三转子消息的尾界和二次型证书](../research/free-exploration/2026-12-26-boundary/book/ESTIMATES.md)

</details>

<details>
<summary>完整穿界层、非均匀全格与平行面</summary>

- [整张穿界切面在耦合一处的谱隙](../research/free-exploration/2026-12-26-boundary/curtain/README.md)
- [活动面的四条边均可接入背景](../research/free-exploration/2026-12-26-boundary/curtain/ALL_SIDES.md)
- [用整块二维穿界层接通不同的活动面](../research/free-exploration/2026-12-26-boundary/curtain/BRIDGE.md)
- [一个或两个横档带中心荷时的能量](../research/free-exploration/2026-12-26-boundary/curtain/CHARGE.md)
- [同一张穿界层上的任意多个接触](../research/free-exploration/2026-12-26-boundary/curtain/CONTACTS.md)
- [切面上全部增量的联合积分](../research/free-exploration/2026-12-26-boundary/curtain/INCREMENTS.md)
- [把切面四度的物理隙从 0.55 提到 0.85](../research/free-exploration/2026-12-26-boundary/curtain/INVARIANT.md)
- [接回原格时，每块背景的接触数可以无上限](../research/free-exploration/2026-12-26-boundary/curtain/MANY.md)
- [对所有可能的另一处接触求和](../research/free-exploration/2026-12-26-boundary/curtain/PARTNERS.md)
- [给定横档的两条私边](../research/free-exploration/2026-12-26-boundary/curtain/PRIVATE.md)
- [在两个时刻插入无穷小旋转](../research/free-exploration/2026-12-26-boundary/curtain/ROTATION.md)
- [多点累积量的空间指数可以与阶数无关](../research/free-exploration/2026-12-26-boundary/curtain/TILT.md)
- [两根横档可以各付 0.46](../research/free-exploration/2026-12-26-boundary/curtain/TWO_CHARGES.md)
- [两个横档之间的协方差可以按图上行走求和](../research/free-exploration/2026-12-26-boundary/curtain/WALKS.md)
- [重新接通所有切面与平行面的能隙下界](../research/free-exploration/2026-12-26-boundary/stack/README.md)
- [固定一次转动，控制其后所有转动](../research/free-exploration/2026-12-26-boundary/stack/ANGLES.md)
- [可复算部分与失败记录](../research/free-exploration/2026-12-26-boundary/stack/CHECKS.md)
- [单元的真空方向与衰减方向](../research/free-exploration/2026-12-26-boundary/stack/COORDINATES.md)
- [把所有剩余磁面同时加回](../research/free-exploration/2026-12-26-boundary/stack/EXPONENTIAL.md)
- [从角速度的两点响应到原始 Hilbert 空间](../research/free-exploration/2026-12-26-boundary/stack/TRANSFER.md)

</details>

<details>
<summary>外部区域积分和多处接触</summary>

- [把整片外接区域按原耦合积分后控制跨界关联](../research/free-exploration/2026-12-26-boundary/islands/README.md)
- [根边的中心奇荷可以在任意深度上递推](../research/free-exploration/2026-12-26-boundary/islands/CHARGE.md)
- [用普通事件的时间邻域控制多处接触](../research/free-exploration/2026-12-26-boundary/islands/INTEGRAL.md)
- [带荷的两时刻观测可以在积分前取绝对值](../research/free-exploration/2026-12-26-boundary/islands/KERNEL.md)
- [两个标记都可以落到外接区域](../research/free-exploration/2026-12-26-boundary/islands/MARKS.md)
- [一个外接方格的更紧传播界](../research/free-exploration/2026-12-26-boundary/islands/ONE.md)
- [同一片背景可以从多条边接入](../research/free-exploration/2026-12-26-boundary/islands/PORTS.md)
- [允许任意多处接触的外部区域](../research/free-exploration/2026-12-26-boundary/exterior/README.md)
- [一个条件项为零、完整关联严格为正的立方体](../research/free-exploration/2026-12-26-boundary/exterior/BELT.md)
- [斜切面上带荷路径的全频率改进](../research/free-exploration/2026-12-26-boundary/exterior/CHANNEL.md)
- [一个外部连通分量同时碰到多张面](../research/free-exploration/2026-12-26-boundary/exterior/CONDITIONAL.md)
- [可以把任意多个跨面协方差放回完整累积量](../research/free-exploration/2026-12-26-boundary/exterior/CONNECTOR.md)
- [用任意长的相互作用带连接活动面](../research/free-exploration/2026-12-26-boundary/exterior/RIBBON.md)
- [把两个端点的规范荷分到真实链路上](../research/free-exploration/2026-12-26-boundary/exterior/TRANSPORT.md)
- [任意多条外露边都可以接入真空区域](../research/free-exploration/2026-12-26-boundary/exterior/TREE.md)
- [跨越 D 个完整夹层时可以加完前 5D/2 阶](../research/free-exploration/2026-12-26-boundary/corridors/README.md)
- [在双插入层精确切开](../research/free-exploration/2026-12-26-boundary/corridors/CUT.md)
- [任意子区域内的全部多重指标有一个共同预算](../research/free-exploration/2026-12-26-boundary/corridors/MIXING.md)
- [区间之间的传递与三个低阶计数](../research/free-exploration/2026-12-26-boundary/corridors/TRANSFER.md)

</details>

<details>
<summary>单面重复、链和任意阶树项</summary>

- [不重复的穿界方格可以全阶控制](../research/free-exploration/2026-12-26-boundary/DISTINCT.md)
- [一行基本面上的全部重复插入](../research/free-exploration/2026-12-26-boundary/strip/README.md)
- [从区间涨落到绝对可积的连通展开](../research/free-exploration/2026-12-26-boundary/strip/BUDGET.md)
- [任意端态与单条带的全谱隙](../research/free-exploration/2026-12-26-boundary/strip/GAP.md)
- [同一面重复插入的均值和涨落](../research/free-exploration/2026-12-26-boundary/strip/REPLICA.md)
- [原格上可以重复返回同一面的一类全阶树](../research/free-exploration/2026-12-26-boundary/bath/README.md)
- [时间记忆核的单边谱控制](../research/free-exploration/2026-12-26-boundary/bath/GAP.md)
- [为什么能在实参数路径上继续求和](../research/free-exploration/2026-12-26-boundary/bath/LOCAL.md)
- [树和的数值证书](../research/free-exploration/2026-12-26-boundary/bath/PRESSURE.md)
- [保留时间频率的跨界响应](../research/free-exploration/2026-12-26-boundary/bath/RESPONSE.md)
- [原均匀格上任意阶的跨界树项](../research/free-exploration/2026-12-26-boundary/pairings/README.md)
- [两端接着未知子图的任意长链](../research/free-exploration/2026-12-26-boundary/pairings/CHAIN.md)
- [允许回路、闭曲面和重复插入的跨界估计](../research/free-exploration/2026-12-26-boundary/pairings/CORE.md)
- [不把体积或阶数藏在图的常数里](../research/free-exploration/2026-12-26-boundary/pairings/COUNT.md)
- [四个插入就能看到跨界抵消](../research/free-exploration/2026-12-26-boundary/pairings/FOUR.md)
- [一个共边结点的时间积分](../research/free-exploration/2026-12-26-boundary/pairings/LINK.md)
- [逐个槽分拆取绝对值，在固定跨界面带上也发散](../research/free-exploration/2026-12-26-boundary/pairings/RAW.md)
- [任意面积的闭曲面及其树枝](../research/free-exploration/2026-12-26-boundary/pairings/SURFACE.md)
- [任意重数的两端配对和生成树界](../research/free-exploration/2026-12-26-boundary/strands/README.md)
- [片间的连通量只付一棵重叠树](../research/free-exploration/2026-12-26-boundary/strands/FOREST.md)
- [有任意重复插入的区域与稠密曲面相连](../research/free-exploration/2026-12-26-boundary/strands/JOINT.md)
- [一条链路上的自旋升降与两端的配对](../research/free-exploration/2026-12-26-boundary/strands/LINK.md)
- [接缝树的绝对积分](../research/free-exploration/2026-12-26-boundary/strands/SUM.md)

</details>

<details>
<summary>高重缝、稠密回路与闭曲面</summary>

- [把少量任意高重事件接到其余曲面上](../research/free-exploration/2026-12-26-boundary/seams/README.md)
- [只在未切的链路上先取累积量](../research/free-exploration/2026-12-26-boundary/seams/CONDITIONAL.md)
- [当所有未切侧都在块内连接](../research/free-exploration/2026-12-26-boundary/seams/NEAR.md)
- [在同一条物理链路上接回所有外部槽](../research/free-exploration/2026-12-26-boundary/seams/TREE.md)
- [切开处的竖直时间没有衰减时怎样积分](../research/free-exploration/2026-12-26-boundary/seams/VERTICAL.md)
- [消去三条边已配对的部分，余下哪些图](../research/free-exploration/2026-12-26-boundary/skeleton/README.md)
- [剪开的环可以接任意固定数量的其他事件](../research/free-exploration/2026-12-26-boundary/skeleton/CHAINS.md)
- [空间、时间都局部的单边响应](../research/free-exploration/2026-12-26-boundary/skeleton/LOCAL.md)
- [任意长的双插入环](../research/free-exploration/2026-12-26-boundary/skeleton/RING.md)
- [自洽单边核下的闭曲面](../research/free-exploration/2026-12-26-boundary/skeleton/SURFACE.md)
- [双插入面形成的稠密回路与双层曲面](../research/free-exploration/2026-12-26-boundary/cycles/README.md)
- [把中心和长度积分的总次数一起计入](../research/free-exploration/2026-12-26-boundary/cycles/BALANCE.md)
- [两层闭曲面和真空项的精确相减](../research/free-exploration/2026-12-26-boundary/cycles/CLOSED.md)
- [四槽核及开曲面正性、闭曲面相减](../research/free-exploration/2026-12-26-boundary/cycles/COLOR.md)
- [两次插入的开曲面怎样逐面增长](../research/free-exploration/2026-12-26-boundary/cycles/GROW.md)
- [中心生成树与长度森林怎样共同分摊代价](../research/free-exploration/2026-12-26-boundary/cycles/JOINT.md)
- [把所有双插入开曲面加完](../research/free-exploration/2026-12-26-boundary/cycles/OPEN.md)
- [从时间隙重算双插入面的连续时间系数](../research/free-exploration/2026-12-26-boundary/cycles/RENEWAL.md)
- [先积中心，再积长度](../research/free-exploration/2026-12-26-boundary/cycles/TIME.md)
- [让回路跟随最大生成树](../research/free-exploration/2026-12-26-boundary/cycles/TREE.md)
- [任意多个闭曲面沿共边相接](../research/free-exploration/2026-12-26-boundary/shells/README.md)
- [两个立方体怎样传递一次连通响应](../research/free-exploration/2026-12-26-boundary/shells/BRIDGE.md)
- [共边上同时接一个曲面和一个双插入面](../research/free-exploration/2026-12-26-boundary/shells/MIXED.md)
- [固定一条共边时，任意闭曲面带回的时间矩](../research/free-exploration/2026-12-26-boundary/shells/MOMENT.md)

</details>

## 7　怎样核对有限时间数据

先查采样测度、共享初值和更新深度，再看均值和标准误。两批数据的明细行数都大于独立外层样本数。

<details>
<summary>连续路径、接触图及双副本定义</summary>

- [用连续时间磁插入测量层间相关](../research/free-exploration/2026-12-26-boundary/paths/README.md)
- [从真实磁权的有限开时间链测量单份图](../research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)
- [两份法向层在同一切向历史下的重合](../research/free-exploration/2026-12-26-boundary/replica/README.md)
- [双副本更新、有限深度偏差和固定接触表的奇性](../research/free-exploration/2026-12-26-boundary/replica/KERNEL.md)
- [切向历史相同时，两份法向层还能测出什么](../research/free-exploration/2026-12-26-boundary/replica/OBSERVABLES.md)
- [去掉同站与面平均后，还容许多大的线性信号](../research/free-exploration/2026-12-26-boundary/replica/RESIDUAL.md)

</details>

<details>
<summary>原始记录、独立汇总与重放程序</summary>

- [接触图原始文件](../research/free-exploration/2026-12-26-boundary/signs/contact_data/)
- [连通明细](../research/free-exploration/2026-12-26-boundary/signs/graph_data.txt)
- [双副本压缩数据和校验表](../research/free-exploration/2026-12-26-boundary/replica/data/)
- [所有深度的读数](../research/free-exploration/2026-12-26-boundary/replica/analysis.txt)
- [十进制独立汇总](../research/free-exploration/2026-12-26-boundary/replica/row_audit.txt)
- [重新汇总脚本](../research/free-exploration/2026-12-26-boundary/replica/row_audit.py)
- [桥采样验证](../research/free-exploration/2026-12-26-boundary/replica/validation.txt)
- [分模块复算](../research/free-exploration/2026-12-26-boundary/replay.py)

</details>

[返回研究导读](RESEARCH_GUIDE.md) · [回到首页](../README.md)
