# SU(2) 激发谱 Bootstrap：研究计划与当前结果

**最近更新：2026-12-31** · [四向热迹](research/2026-12-28-periodic.md) · [虚时间跨界](research/2026-12-26-boundary.md) · [免计数下界](research/2026-12-26-gap.md) · [12 月 25 日审查](research/2026-12-25-local-gap.md) · [12 月 24 日推导与公式](research/free-exploration/2026-12-24-collected/GITHUB_MATH.md) · [结果表](docs/RESULTS.md) · [证明状态](docs/PROOF_STATUS.md) · [历史](HISTORY.md) · [复现](REPLAY.md)

本项目希望在原 SU(2) Hamiltonian 的无外荷物理空间中，用可检查的有限证书控制第一激发能，并把证书推广到任意充分大的周期体积及同一真空的无限格点表示。工作已形成完整的有限电窗口后端、两能级对偶接口和强耦合解析证明稿。当前优先研究均匀弱耦合的体积一致下界，继续保留真空矩上界的复算路线。

[辅助耦合的限制](research/free-exploration/2026-12-28-periodic/shortheat/LIMIT.md)已排除仅靠调参把逐面 Hölder 用到整份激发迹。[分通量的低能证书](research/free-exploration/2026-12-28-periodic/shortheat/SECTORS.md)接上[轴向角度积分](research/free-exploration/2026-12-28-periodic/shortheat/PHASE.md)后，充分时间降至 91 和 95。[辅助耦合不超过 0.83](research/free-exploration/2026-12-28-periodic/shortheat/BRIDGE.md)时，两种用一个常数比较整份谱的办法都过不了时间 6。[立方体全偶面](research/free-exploration/2026-12-28-periodic/shortheat/BARRIER.md)给出任意辅助耦合下的限制，当前估计即使优化也过不了 $`T\le6.72`$。[两个窗口](research/free-exploration/2026-12-28-periodic/shortheat/EXTEND.md)将两项充分时间降到 66。[六层带内比较](research/free-exploration/2026-12-28-periodic/shortheat/STRIP.md)已把共同充分时间降到 65。[多顶点角动量](research/free-exploration/2026-12-28-periodic/shortheat/VERTEX.md)给出时间 6 的 129，低能下界不变时共同时间降至 64。[新的低能谱](research/free-exploration/2026-12-28-periodic/shortheat/MULTIPLET.md)使完整迹目标在 34 通过，正通量迹目标在 36 通过。维持原 63 步空间递推。[中性投影](research/free-exploration/2026-12-28-periodic/shortheat/NEUTRAL.md)将共同时间降到 35，排除了原去常数投影给四项共同下界的方案。

[六扇区估计](research/free-exploration/2026-12-28-periodic/shortheat/BANDS.md)把短盒两项热迹的共同充分时间降到 25。[两层矩阵](research/free-exploration/2026-12-28-periodic/shortheat/TWO_LEVELS.md)给出只提高标量压力精度的限制。接下来在固定 $`q\le44`$ 的显式区域外，先研究相隔 12 的电能层间方格跃迁能有多大，并检验是否可利用真实的低高耦合把更强的界传入低谱。保持空间递推不变。

**当前优先。** [短盒激发热迹](research/2026-12-30-shortheat.md)以 $`5\le T\le6`$ 为目标。先在三种磁接缝下分开估计完整迹和短方向正电通量迹，再与真空压力差合并。沿用已核验的 63 步空间路径。[轴向角度积分](research/free-exploration/2026-12-28-periodic/shortheat/PHASE.md)已把时间 5 的问题缩到 $`0\lt \Delta\lt 6.03`$。

**已达节点。** [按耦合区间拼接](research/free-exploration/2026-12-28-periodic/trace60/WINDOW.md)得到三个下界。$`0\le r\le0.77`$ 时下界为 $`1/80`$，$`0\le r\le0.774`$ 时为 $`1/150`$，$`0\le r\le0.775`$ 时为 $`1/875`$。此前[八阶试探与混合弦](research/free-exploration/2026-12-28-periodic/trace60/EIGHTH.md)在 $`0\le r\le0.774`$ 给出全部 $`L\ge3`$ 及周期真空物理 GNS 下界 $`3/800`$。[七阶末列分层](research/free-exploration/2026-12-28-periodic/trace60/COLUMN.md)此前在 $`0\le r\le0.716`$ 给出 $`2/625`$。[分通量热迹](research/free-exploration/2026-12-28-periodic/trace60/README.md)此前已达 $`0.715`$。[联合接缝](research/free-exploration/2026-12-28-periodic/balance/README.md)在 $`0\le r\le0.71`$ 给出 $`\inf_{L\ge3}m_L\ge33/10984`$。此前[磁扭转和电通量分组](research/free-exploration/2026-12-28-periodic/twist/README.md)给出 $`0\le r\le0.7072`$ 时 $`\inf_{L\ge3}m_L\ge15/11192`$。到 0.7055 有 $`140/11099`$。[谱切线与第四矩](research/free-exploration/2026-12-28-periodic/tangent/README.md)到 0.70 有 $`270/11149`$，到 0.69 有 $`200/3641`$。首次伸长利用横向换轴，后续沿用[半周期接缝](research/free-exploration/2026-12-28-periodic/shear/README.md)的空间传播。在 $`r\le1/2`$ 下界为 $`3680/8799`$。两盒的总负能量差需乘上实际空间体积比再比较。仅在 $`(2,3,3)`$ 上，分段中性支撑至 0.8，物理正隙至 1.023。此前的[按电能层选乘子的限制](research/free-exploration/2026-12-28-periodic/profiles/ROWS.md)适用于指定的星形比较矩阵。

[周期真空极限](research/free-exploration/2026-12-28-periodic/limit/README.md)已从四向窗口导出局域迹范数收敛、纯性和物理 GNS 隙。后续更强参数可以沿用同一传递引理，需分别记录各行空间指数率。

[最短周期的十六组压力界](research/free-exploration/2026-12-28-periodic/cube2/README.md)适用于各周期至少为 2 的长方格。新增的[分层压力](research/free-exploration/2026-12-28-periodic/window52/PRESSURE.md)在 $`\lambda=1.06`$ 处给 $`b=0.09459`$，把[短盒](research/free-exploration/2026-12-28-periodic/window52/README.md)到 $`r=1`$ 的下界从 $`3/200`$ 提高到 $`317/5000`$。要推进体积一致的端点，仍需同时控制两盒总真空能的差和短盒激发热迹。[两侧加性读数的角度](research/free-exploration/2026-12-28-periodic/cube2/ANGLE.md)已收紧，下一步需处理跨时刻的中性分量。

十四与十五阶真空压力和十二阶电能分布已经核验。[同点括号归约](research/free-exploration/2026-12-28-periodic/straight/README.md)已通过整表比较。电能分界到九的热尾、两种新增压缩和十四阶分布已经复核。短盒自由态重数已核至 $`4h=60`$。半周期平移可传播 0.01505 的初始费用。双扭转缺陷不超过普通费用的四分之三时，新证书可传播 0.01514。已用四阶矩和两种不同的方格压缩降低早时刻热迹。晚时刻需要同时减小能差。[初始压力的必要精度](research/free-exploration/2026-12-28-periodic/seamcost/README.md)给出了七阶立方盒空间在四种热迹输入下的排除区间。[全部路径的初始限制](research/free-exploration/2026-12-28-periodic/seamcost/BUDGET.md)经[第十和第十一步](research/free-exploration/2026-12-28-periodic/seamcost/EIGHT.md)收紧。任意时间需要 $`d_0\lt0.0105`$，若保留 $`T\ge9`$ 则需要 $`d_0\lt0.0035`$。$`r=1`$ 时现有九列立方盒波函数的全部线性组合都给出 $`d_0\gt0.0107275`$。继续调整这九列的系数或时间参数不足以解决问题。[第十七阶绕行项](research/free-exploration/2026-12-28-periodic/eighth/SEVENTEEN.md)已单独核对。十六阶已从封存副本恢复。原断点为短盒内积 177/512、直接压力 5/512，立方盒新增词为 48/48 与 4/48。[总次数至 15 的第八列](research/free-exploration/2026-12-28-periodic/eighth/PREFIX.md)已合并，两盒十六阶的带号词已完成配对。[十六阶对角元和八阶试探矩阵](research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)已由完整分层积分恢复。[直接压力和分层求导](research/free-exploration/2026-12-28-periodic/eighth/full16.txt)已逐词比较，四个分片目录全部完整。三个磁边界下的算子余项均已核验到 $`r=0.775`$。[完整七阶变分空间](research/free-exploration/2026-12-28-periodic/fullgram/README.md)已给出。即使另有立方盒精确激发热迹，在此前费用不超过 0.00879 的路径下，七阶大盒试探在 $`0.793\le r\le1`$ 仍无法通过[分时判据](research/free-exploration/2026-12-28-periodic/anchors/LIMITS.md)。在半周期平移的 28 条路径下，[七阶排除区间](research/free-exploration/2026-12-28-periodic/shear/CEILING.md)依早时刻输入分别从 0.8025 和 0.84 开始。其中的 $`3B_A/2-b'\lt0.002814`$ 仅为旧路径及其热迹输入的预筛条件。

**本子课题已收尾。** 若今后仍以 $`r=1`$ 为目标，就需要能突破九列变分空间误差的立方盒压力界，或改变现有递推对压力误差的要求。仅通过必要条件也还需控制激发热迹。这两项均留作开放问题。

[相邻盒判据](research/free-exploration/2026-12-28-periodic/ratios/README.md)把最小候选降至边长 3 的热迹和边长 4 的试探能量。借助[热态熵和缺边估计](research/free-exploration/2026-12-28-periodic/entropy/README.md)，边长 3、时长 8、每边保留到 $`j=3`$ 时，检验 $`\log Z_3^{[7]}(8)-648p_{\rm trial}\le0.00102245`$ 已足够。下一步要为这两个量求方向正确且足够窄的界。未使用截断模型的空间反射正性。

[逐层计算](research/free-exploration/2026-12-28-periodic/face/README.md)已将 $`r=1`$ 时给定面乘积态的每面积分误差压到 $`3.62\times10^{-7}`$ 内。[相邻面修正](research/free-exploration/2026-12-28-periodic/hinges/README.md)证明这个乘积态的能量损失已超过整个预算。下一步研究如何保留小盒与大盒中相同的局部相关，使未算出的体积项在比较时相消。

## 当前目标与验收标准

[论文初稿](paper/no-band-counting-2026-12-27/manuscript.pdf)把已得的全谱下界和虚时间等价判据放在同一真空变换下。第 9 页式 (7.2) 给出分扇区路线仍要证明的两个估计。[研究导读](docs/RESEARCH_GUIDE.md)解释各路线怎样接起来。[主题索引](docs/TOPIC_INDEX.md)按物理问题列出原始推导和反例。

**当前目标是在均匀 $`r=1`$ 模型上证明 $`\inf_{L\ge6}m_L\gt0`$。** 强耦合区的[全谱下界](research/free-exploration/2026-12-26-gap/DRIFT.md)已经绕过低带计数，但现有漂移范数有必要条件限制。对跨边界信息的控制沿用现有联合接缝递推。

| 选择 | 当前要控制的量 | 对完整目标的作用 |
| --- | --- | --- |
| 同时处理全部物理态 | [两窗最大相关](research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md)按 $`L`$ 的负幂衰减，或[时空盒](research/free-exploration/2026-12-26-gap/TIME.md)在保留跨界磁项后通过条件方差阈值 | 任一项足够 |
| 先处理单通量 | 在 $`T=cL`$ 证明[局部反号核比](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)与 1 有固定间距，或控制[开时间累计耗散的下尾](research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md) | 可独立证明 $`m_{100,L}`$ 的一致下界 |
| 同时研究中性扇区 | 对[筛查后的记录矩阵](research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)证明幂衰减，或证明逐尺度预测系数可求和 | 给出 $`m_{0,L}`$ 的一致下界，与单通量结果合用 |

数值上优先比较两种相反初端的传播。现有[双副本批次](research/free-exploration/2026-12-26-boundary/replica/README.md)可检验共同初值偏差，但它的内层更新次数和物理虚时间是两个变量。

## 12 月 28 日进展

[第一篇正文及证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap)把 $`2/9`$ 处的下界推到 $`0.360`$，原综合稿留存。后续证明继续在 `main` 上记录。[四向热迹](research/2026-12-28-periodic.md)用一个有限盒检验直接控制所有物理激发。接下来要在 $`r=1`$ 约束小盒的激发热权和加倍时的每面真空压力差。后者已有 $`2L`$ 阶首项公式，还缺高阶误差。优先尝试能同时消去两个真空体积项的估计，保留两窗及分扇区路线。

[小周期精确表](research/free-exploration/2026-12-28-periodic/periods/README.md)给出了直带之后的修正。[空间传递](research/free-exploration/2026-12-28-periodic/defect/TRANSFER.md)已给出第二项的完整三项分解，[完整频带的证书](research/free-exploration/2026-12-28-periodic/frequency/README.md)证明 $`L\ge3`$ 的下一偶次均为负，并从 $`L=4`$ 起控制系数比值的有限周长误差。[按简单夹层切开环](research/free-exploration/2026-12-28-periodic/hopping/README.md)已得到固定充分小正耦合的完整渐近。在 $`r=1`$ 处，短段可反复插入并已控制。下一步是处理长段、简单夹层不足两处的绕行及热激发。平面项已有[面积指数](research/free-exploration/2026-12-28-periodic/periods/PLANE.md)，在耦合为一时还需独立的余项界。

[磁插入的混合图](research/free-exploration/2026-12-28-periodic/networks/README.md)已可在边长 6 起同时容纳壳、局部无圈的网及多面接触。下一步将回路上同一顶点的伴随颜色实际算入，检查哪些图能和多面共边放在一起。角圈反例排除了只保留标量的简单推广。

[高自旋的局部控制](research/free-exploration/2026-12-28-periodic/THERMAL.md)已把起点缩成每边 $`j\le7/2`$ 的两个有限物理热迹。下一步优先降低两个热迹比较时按体积增长的压力误差，考查较小起步盒与去真空后的热权。直接张量积仍很大。

## 12 月 27 日进展

[六阶独立重建及观测误差](research/2026-12-27-independent.md)用波函数和字符卷积复核全表。在 $`0\le r\le2/9`$ 的统一下界提高到 $`0.056678325232`$。原两窗判据的四次根可改为三次根。下一步估计真实记录的矩阵范数，分别考察固定精度的稀疏读数和随体积提高精度的单时刻读数。两者都要排除随体积变化的测试向量，单个探针的衰减不足以完成这一步。

以下保留本轮的具体尝试。利用[通量排序](research/free-exploration/2026-12-26-boundary/flux/README.md)，需要同时控制中性去真空谱底和单通量能量。两者都还缺一致估计。

<details>
<summary>直接检验全谱与中性扇区</summary>

* [有限窗检验](research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md)只看稀疏网格上的两份定时记录。长度为 $`O(\log L)`$，每次读数的精度固定。两份记录的最大相关按某个固定负幂下降，与体积一致正隙等价。已经证明给定记录后的端点收缩，尚需控制记录本身能传递多少信息。
* [任意固定耦合](research/free-exploration/2026-12-26-boundary/reveal/SCALE.md)也可用同一判据，采样频率依赖所取耦合上限。下一步区分真实真空端权与最坏端权。后者在自由点已有固定窗的反例。
* [中性筛查](research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)后，控制式 (18) 双侧中心化矩阵的幂衰减，或证明式 (26) 的逐盒预测系数按倍尺度可求和。保留一般非线性信号。用[固定远端](research/free-exploration/2026-12-26-boundary/reveal/DISTANT.md)处理稀有外场的重复出现。
* [逐条揭示](research/free-exploration/2026-12-26-boundary/reveal/RANDOM.md)已给出任意非线性信号的方差损失。新发现的[真实坏块反例](research/free-exploration/2026-12-26-boundary/reveal/RARE.md)表明，固定比例随机隐藏后，最强分量的预测指标会依概率发散。下一步改用局部动能支付小分量，检查仍允许的对数级损失和大块尾部。
* 中性方向仍用[短历史完备性](research/free-exploration/2026-12-26-boundary/probe/README.md)检验长时间衰减。优先处理多个互相重叠的小闭圈。单面线性响应无法覆盖这项。

</details>

<details>
<summary>单通量的局部核、路径耗散和静态比较</summary>

* 优先在[局部块](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)内联合积分两侧切向链路，检验时长与 $`L`$ 同阶时反号核比对外边界的敏感度。若采用实际路径平均，直接测[两份相反初端](research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)的可辨认性。已完成的双副本测量可用于诊断采样偏差，读数与该判据不同。
* [初端符号的耗散](research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)给出应检验的路径下尾。待控制总耗散低于时间固定倍数的概率，或证明[局部反号核比](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)在时长 $`O(L)`$ 内有一致余量。
* [局部桥归约](research/free-exploration/2026-12-26-boundary/signs/LOCAL_BRIDGE.md)给出端点比较和自由转折窗口。均匀 $`r=1`$ 时，下一步要控制给定两端后中片的热浴谱底，以及原中片与整层反号中片的重叠。
* [有限时长的配分函数比](research/free-exploration/2026-12-26-boundary/signs/LOOPS.md)不再依赖未知基态端权。待控制插入未命中概率后的闭环相对自由端开链的衰减率，并缩短目前很长的端点缓冲。
* [全格热浴的反向比较](research/free-exploration/2026-12-26-boundary/signs/REVERSE.md)已有对数尺度。待检验无散场配对能否去掉这一损失，以及各层给定历史的慢信号能否拼成低代价的当前物理函数。
* [单通量下界](research/free-exploration/2026-12-26-boundary/membrane/FRAME.md)的指数现在按截面面积计。下一步优先检查[真实切向历史下的条件奇相关](research/free-exploration/2026-12-26-boundary/membrane/SIGN.md)。若已控制中性谱，只须固定时间间隔下有一致正概率使单层奇相关与一相差至少 $`b/L`$。任意冻结外场都通过的版本已被排除。
* [同通量内的第二能量](research/free-exploration/2026-12-26-boundary/reveal/SECOND.md)受中性隙约束。若单通量相对中性隙趋零，低空间必有[三个符号及其乘积](research/free-exploration/2026-12-26-boundary/reveal/SIGNS.md)的结构，可用来设计反例检验。
* [非负对偶权](research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md)可用于估计给定当前行后看见足够总代价的概率。要越过[逐历史反例](research/free-exploration/2026-12-26-boundary/signs/CYLINDER.md)，需证明更一般的低费用历史必有某种可在真空下排除的结构。
* [逐层代价](research/free-exploration/2026-12-26-boundary/signs/PRODUCT.md)优先估计 $`J_L=\mathbb E\min(1,\sum_j\Gamma_{1,j})`$ 的下尾和总量，允许快层随机出现。若它趋零，用[夹层条件投影](research/free-exploration/2026-12-26-boundary/signs/STITCH.md)检验不同历史能否共用同一张符号表。
* 优先检验[静态奇函数费用](research/free-exploration/2026-12-26-boundary/signs/LONG.md)式 (25) 的非恒定对偶权，或把它与真实切向变化的动能结合。若用长时末态检验，需控制半程无序对的相对密度或后半程互信息下降。[独立分块例子](research/free-exploration/2026-12-26-boundary/signs/AMPLIFY.md)排除了只靠高斯后验乘积结构的逆推。

</details>

<details>
<summary>测量与反例，包括共同初值、符号图和辅助逆核</summary>

* [剩余协方差](research/free-exploration/2026-12-26-boundary/replica/RESIDUAL.md)可控制逐层线性近似的贡献。待估计低能函数投影到这些线性读数后的误差，并区分共同初值偏差和真实的远距贡献。
* [双副本检验](research/free-exploration/2026-12-26-boundary/replica/README.md)已改变锚距、窗长、粒子数与深度。仍需对共同初值带来的剩余偏差给出可信上界。对全层判据需研究非加性奇函数的代价。
* [最低接触强度](research/free-exploration/2026-12-26-boundary/signs/COLUMN.md)下优先检验不借共同端点的内部连通，区分 $`b=1`$ 与 $`b\ge2`$。[开时间链](research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)的长窗趋势只能用作诊断。若希望证明物理隙，需保留符号相消，不能仅数单份分量。
* [符号图的条件律](research/free-exploration/2026-12-26-boundary/signs/GRAPH.md)保留跨面磁能分布，但[最大分量的下界](research/free-exploration/2026-12-26-boundary/signs/STAR.md)排除了只调窗长或重复串联删键来闭合单份图的普通真空比较。后续重点是先保留不同路径的符号相消，检验双份交换，并减少对法向路径方向的读取。
* [单通量的二元检验](research/free-exploration/2026-12-26-boundary/signs/MODES.md)优先估计完整扫描的逐站方差增量，或以 $`\tau=L`$ 估计共同取向的剩余方差。对 $`n=L^2`$、$`\tau\le a\log n`$、$`a\lt1/3`$ 的独立钟，[所有外部均近乎完整泄露取向](research/free-exploration/2026-12-26-boundary/signs/UNIFORM.md)。低秩方向只有在计入局部条件方差或控制剩余响应后才可消去。
* [逐渐增加观测强度](research/free-exploration/2026-12-26-boundary/signs/GAUSS.md)，先将一次坐标按当前行取条件均值，再估计该投影协方差。优先检查[各强度的分位数](research/free-exploration/2026-12-26-boundary/signs/ENDPOINT.md)，保留高响应方向与真实信号的相关。对正半窗步长都至多 $`1/128`$ 的[逐表正删减](research/free-exploration/2026-12-26-boundary/signs/SLAB.md)，原加权割不再列为一致下界的候选。
* [局部逆核](research/free-exploration/2026-12-26-boundary/signs/GREEN.md)已控制。因[有序反例](research/free-exploration/2026-12-26-boundary/signs/MASS.md)，返回物理信号须保留单位球约束，并估计产生有序层的外场概率。
* [协变梯度的两侧尾界](research/free-exploration/2026-12-26-boundary/signs/TAIL.md)排除了用全域最低商直接取正常数。局部逆核的条件矩指数衰减已证，不能逐外场套用到真实条件协方差。
* [慢变强对齐](research/free-exploration/2026-12-26-boundary/signs/ALIGNMENT.md)有双端点加权的指数尾。振幅可集中的情形已由时空盒估计处理。
* [树输运限制](research/free-exploration/2026-12-26-boundary/signs/TREE.md)已能处理给定过去一行及低能平方权。分块单位方向已允许读取全历史，非线性集体慢模仍待控制。
* [带平行移动的传播](research/free-exploration/2026-12-26-boundary/rotor/TRANSPORT.md)已可逐对站点取范数并对空间求和。下一步检验真实单通量条件响应能否分解为这种有序乘积和可控余项，尤其注意依赖未来外场的系数不满足当前的 Markov 方程。

</details>

<details>
<summary>热平均、面积损失与有限体积下界</summary>

* [磁能与动能的支撑线](research/free-exploration/2026-12-26-boundary/rotor/MAGNETIC.md)可用于任意外场。静态时先按时间积分，真实双层时每个时刻分别支付。[三组下界](research/free-exploration/2026-12-26-boundary/rotor/README.md)已改进，下一步需要保留局部磁能和有符号的传播，不再靠延长热平均时间消除面积损失。
* [磁能障碍](research/free-exploration/2026-12-26-boundary/patch/WALL.md)和[粗截面计数](research/free-exploration/2026-12-26-boundary/patch/LOCAL.md)表明，进一步压缩整层热平均的常数不能消除面积损失。重点转向[保留真空的重抽](research/free-exploration/2026-12-26-boundary/patch/PAIR.md)和给定伴随群元后的加权割，检查能否在适应当前构型时控制代价。
* [全物理隙](research/free-exploration/2026-12-26-boundary/rotor/VOLUME.md)在 $`r=1`$ 的有限体积比较为 $`2.204m_L e^{4.408m_L}\ge e^{-1.364L^3}`$。任意 $`r\gt0`$ 可取体积系数 $`9.618 r/(\sqrt r+0.727)`$ 和时间 2.139。还保留较短时间的[旧界](research/free-exploration/2026-12-26-boundary/heat/FULL.md)。
* [时变热桥](research/free-exploration/2026-12-26-boundary/heat/BRIDGE.md)解决了静态层估计不能用于真实历史的问题。现在能对任意端权、任意连续时变外场给出[传播比较](research/free-exploration/2026-12-26-boundary/rotor/MOVING.md)。还需量化典型外场的收益，尤其是能否避免热平均清空整层磁能。
* [辅助热平均](research/free-exploration/2026-12-26-boundary/rotor/STATIC.md)给出单通量面积系数 1.098，$`L\ge24`$ 时可取 1.081。辨认热平均层的信息项仍然保留。

</details>

<details>
<summary>切面纠缠、电通量路径与强耦合低带</summary>

* [开口截面](research/free-exploration/2026-12-26-boundary/disorder/PULSE.md)的低谱压缩已能按边界长度指数控制，适用于给定边界外的量子侧信息。整截面没有变号面，仍须求真实符号的时间衰减。下一步检验是否能把多个短时插入接成对整个奇空间有效的估计，并排除只控制静态重叠的假象。
* [所有正耦合下的切面](research/free-exploration/2026-12-26-boundary/disorder/FOREST.md)用两侧波函数的最大乘积重叠衡量纠缠。保留规范群的连续变量能在大 $`r`$ 时控制自旋重数空间。它提供计算截断的必要检查，不能据此推定真实隙。
* [电自旋尾界](research/free-exploration/2026-12-26-boundary/electric/TILT.md)在原格上控制任意给定的边集。[同时对位置求和](research/free-exploration/2026-12-26-boundary/electric/PATHS.md)后排除了低能态中概率不消失的近直绕行路径。要扩展到任意绕行，还需控制弯折多、选择数随长度指数增长的图样。
* [低能带的解析控制](research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)在 $`L\ge8`$ 时达到 $`r=0.15`$，绝对连续性到 0.1226，标量谱底到 0.1017。[新核验](research/free-exploration/2026-12-26-boundary/pole/CHECKS.md)包含十四阶分位置的两套计算。这里的排序证明与不需排序的全谱下界分别保留。

</details>

## 12 月 26 日进展

[跨界检验](research/2026-12-26-boundary.md)在 $`r=1`$ 取得两类结果。原格的单面半迹对其余链路完整历史的最大相关至多 0.83507185。仅保留穿界方格时，任意大小的四度切面有 0.85 的物理隙下界。[四边接触](research/free-exploration/2026-12-26-boundary/curtain/ALL_SIDES.md)已对位置求和，另有[任意多点的时空指数界](research/free-exploration/2026-12-26-boundary/curtain/TILT.md)。把多点接回三维展开时仍需[总费用条件](research/free-exploration/2026-12-26-boundary/curtain/MANY.md)。原均匀模型的所有磁项同时打开时，尚无足以覆盖全谱的估计。

在原均匀格 $`r=1`$，已把[整条长圈轨迹](research/free-exploration/2026-12-26-boundary/holonomy/README.md)与外部所有边的完整历史分开，固定窗长时最大相关随圈长趋零。短时演化还给出[低能谱权的指数上界](research/free-exploration/2026-12-26-boundary/holonomy/SPECTRUM.md)。[变形绕行线](research/free-exploration/2026-12-26-boundary/holonomy/WINDING.md)说明直线探针在单通量最低态上的重叠平方虽严格为正，却随周长指数趋零。下一步要控制短圈及大量重叠支撑，并使时间衰减估计覆盖整个中性空间和单通量谱底。

[闭合基本面的虚时间响应](research/free-exploration/2026-12-26-boundary/diagonal/README.md)在有限周期格恰由一个三阶矩阵的最大特征值给出。在真空局域极限里，只需控制均匀压力的对称二阶差商。凸性已给出几乎所有正耦合上的线性响应界。下一步要检查 $`r=1`$ 这一点，并处理有限体积才可见的长波模和非线性闭圈。

[共同规范转动](research/free-exploration/2026-12-26-boundary/gauge/README.md)对全部面取一的原模型给出任意非线性带荷历史的相关上界 $`384/385`$。整体中性、只转动后一个时间窗时带荷，也有[时间间隔依赖的严格余量](research/free-exploration/2026-12-26-boundary/gauge/WINDOWS.md)。目前完全不随转动变化的闭圈历史仍可能承载慢模。

[平面配对](research/free-exploration/2026-12-26-boundary/stack/README.md)把所有剩余磁面同时加回。选中层之间的穿界面可取一，其他面取 0.001 时物理隙一致下界为 0.22，取 0.0013 时为 0.05。证明允许共享私边和重合端点。当前[半径条件](research/free-exploration/2026-12-26-boundary/stack/CHECKS.md)本身要求剩余强度小于 0.003。

[低能谱](research/free-exploration/2026-12-26-boundary/pole/README.md)在 $`L\ge8`$ 确定到 $`r=1/10`$ 的低能带，最低支排序通过至 0.0645。新计算包括十四阶压力、十二阶直绕行能量和十二阶标量极点。三者在耦合一处均只有有限阶数据。

[六阶漂移证明](research/free-exploration/2026-12-26-gap/DRIFT.md)把均匀模型的免计数下界推进到 $`r=2/9`$，端点为 $`27/500`$。同一小漂移条件必要求 $`r\lt13/40`$。继续算高阶可改善强耦合区间，不能单靠它覆盖任意大参数。

[虚时间判据](research/free-exploration/2026-12-26-gap/TIME.md)给任意正耦合的有限体积界和一个体积一致的充分条件。下一步要控制带外部边界的时空盒条件方差。[非均匀块模型](research/free-exploration/2026-12-26-gap/TILES.md)允许部分面的大耦合，其拼接条件在所有面同时取大参数时失效。

## 12 月 25 日审查结果

在固定格距、无外荷的三维模型中，[局域奇矩证明](research/free-exploration/2026-12-25-local-gap/PROOF.md)先独立数出每个动量在 $`(0,33/10)`$ 内的三个物理态，再用最高五阶矩把它们限制在窗口内。$`L\ge6`$ 的周期格及其真空任一局域极限的物理 GNS 隙均满足

```math
\left|m^2-\left(9-\frac{71}{70}r^2\right)\right|\le 2570r^4
\qquad(0\le r\le3/40).
```

较小端点有更紧的常数，见[参数表](docs/RESULTS.md)。[审查记录](research/2026-12-25-local-gap.md)逐项说明推导、反例和检验范围。本轮保留了共边几何枚举。若继续计算，先逐项代回二、三阶列并复核四阶低块返回，再与既有 Hermitian 路线比较。该项尚未完成。

## 1. 研究对象与动机

主对象是三维周期立方格 $`\mathbb T_L^3`$，每条边保留完整的 $`L^2(SU(2))`$，每个顶点施加 Gauss 约束，不引入外部色荷。采用固定格距、连续时间和归一化

```math
G_L=H_L/\kappa=\sum_e C_e-r\sum_pW_p,\qquad
C_e|_{j_e}=j_e(j_e+1),\qquad W_p=\tfrac12\mathrm{Tr}U_p.
```

文中能量均针对 $`G_L`$，恢复物理单位时乘 $`\kappa`$。主线取 $`L\ge6`$，有 $`3L^3`$ 条边和同样多的基本面。最短非平凡回路至少为四时，自由物理 gap 为 $`3`$。二维 $`L=2`$ 环面是单独的后端验证例：真实的两边绕行必须保留，其自由 gap 是 $`3/2`$。

有限体积的目标为 $`\Delta_L=E_{1,L}-E_{0,L}`$。无限体积使用周期真空极限的物理 GNS 生成元 $`K`$，按 $`K\Omega=0`$ 归一化，研究非零谱底。这里的无限格点极限不改变格距；连续极限需要另行控制耦合、能量单位和局部场。

## 2. 研究方法：先保证选中激发，再控制总能误差

第一激发态的难点是排除真空，同时排除所有未测试的低能方向。我们采用前两能级和的 Ky Fan 形式。在物理电窗口 $`P_N`$ 内，令 $`A_L=P_NG_LP_N`$，则

```math
a_0+a_1=\min\left\{\mathrm{Tr}(A_L\Gamma):
0\preceq\Gamma\preceq I,\ \mathrm{Tr}\Gamma=2\right\}.
```

每个态最多占一单位权重，因而两份权重不能同时落入真空。完整空间的秩一修正给出易检查的对偶：若 $`z\ge0`$、$`\phi\in P_N\mathcal H_L`$ 是归一化物理向量，且 $`A_L+zP_\phi\succeq yI`$，则 $`s_A=2y-z\le a_0+a_1`$。

电窗口仅用于有限计算。整个低能谱投影的算符范数尾界、完整低高能耦合和两分支压缩估计负责恢复原模型。归一化物理试探态给出 $`U\ge E_0`$，最终检验

```math
d_0=U-\ell_A+\epsilon_0,\qquad
B_L=\min\{s_A-2U-\epsilon_0-\epsilon_1,\ \Lambda-2d_0\}
\le\Delta_L.
```

总能精度是实质限制：两能级和下界的误差与真空上界误差以非负方式相加，不能期待自动抵消。阶数、电窗口及试探态精度必须随体积调整。[完整接口](docs/CERTIFICATE_INTERFACE.md)

全体积路线通过 log 真空的连通展开构造参考母算符，利用 Gauss 约束分离自由低壳与完整补空间，以 Schur 补控制低高能反馈。保留有符号返回、局部群积分和几何重数改善常数。最后把母算符 gap 和总残差预算转写为原两能级对偶。这条路线的解析输入比有限 SDP 本身多，必须同时检查其函数空间范数和谱识别。

## 3. 已经实际完成的有限结果

| 对象 | 实际完成内容 | 当前证据 |
| --- | --- | --- |
| 二维 $`L=2,N=1,r=1/200`$ 周期格 | 完整 63 维物理基底、734 个非零 Hamiltonian 元、全有理秩一对偶；完整电表示下 $`B_L\approx1.49373869245`$ | 3969 个矩阵位置独立 Haar 重建、第二配对基底惯性与误差扣除 |
| 三维 $`L=6,N=6,r=1/2500`$ | 两变量、三个标量约束的受限对偶；$`B_L\approx2.98712254364743`$ | 准确有理目标、试探态和尾误差复算；全空间正性依赖解析比较 |
| 三维 $`L=6,N=6,r=1/1800`$ | 同一受限族；$`B_L\approx2.98207088675771`$ | 同上 |
| 三维 $`r=1/64`$ 的低阶试探 | $`L=6,8`$ 分别得到负的 $`B_L`$ | 保留失败；主要损失来自真空投影控制，电尾很小 |
| 更早的 9 组固定参数见证 | 保留改进真空投影预算前后的正、负结果；例如 $`L=6,r=1/280`$ 从约 $`-0.98417`$ 改为 $`2.87797`$ | 原始有理见证重算；不把固定参数点称作原巨大 SDP 最优值 |
| 三维连通系数 | 二阶、四阶及相关几何/返回系数已有精确有限核算 | 直接计算、独立几何、周期比较及有理余项程序 |
| 通用 Schur 搜索 | 保存一组开动量盒的上下见证；更高精度运行可返回 `incomplete` | 已运行范围和未展开阶数分别记录 |

上述二维实例确实生成了完整矩阵。账本中标为受限族最优的 6 个三维条目，已求出该受限族的最优参数；9 组更早条目仅为固定参数见证。这些是不同的计算，不能用同一个“SDP规模”概括。[参数与失败行](docs/RESULTS.md)

## 4. 11 月稿件的解析范围

以下按 11 月 19 日稿件当时的假设列出。后续低带范围和最新判据见[研究导读](docs/RESEARCH_GUIDE.md)。

- 在 $`0\le r\le3/100,L\ge6`$，统一物理 gap 下界 $`39/25`$；按总残差转换为原全格两能级证书时有明确损失。
- 三维标量低带的展开系数为

```math
e_2=-\frac{71}{420},\qquad
e_4=-\frac{12097402853}{63567504000}.
```

- 在 $`r=1/2500,L\ge69`$ 的条目中，六阶余项预算给出的共享区间宽度为 $`4.8521472\times10^{-15}`$。这来自连通系数与解析余项估计，不是大型矩阵 SDP 的浮点最优值。
- 通过有界局部关联函数、谱流、动量开集中的正谱权重，把有限体积的谱下端识别到同一真空 GNS；以此提出 $`0\lt r\le1/48`$ 内的任意精度有限证书生成规则。

当前公开整理把这些列为**附解析证明稿的命题**。本轮重放验证了相应有限系数和预算，没有把函数空间闭合、完整补空间可逆性及 GNS 传递变成机器证明。各命题所需进一步审读的具体环节列在[证明状态表](docs/PROOF_STATUS.md)。因此超高精度区间应连同其解析依赖一起引用。

## 5. 真空矩与激发能：接入 Lin 的思路

对真实真空和中心化的规范不变算符 $`\widehat A=A-\omega(A)`$，

```math
(G-E_0)A\Omega=[G,A]\Omega,\qquad
\Delta\le\frac{\omega(\widehat A^\dagger[G,\widehat A])}
{\omega(\widehat A^\dagger\widehat A)}.
```

对一个基本方格，设 $`w=\omega(W_p),q=\omega(W_p^2)`$，则 SU(2) 代数给出

```math
[W_p,[G,W_p]]=2(1-W_p^2),\qquad
\Delta\le\frac{1-q}{q-w^2}.
```

零耦合时 $`w=0,q=1/4`$，上界恰为 $`3`$。早期报告已使用同类单方格 Dirichlet/方差上界；最近的 Lin 对照是把它重新提炼成真空矩 SDP 的接口。**用独立真空矩 SDP 优化并认证这两个输入，目前尚未完成。** 有限激发算符族的最小 Rayleigh 商给上界；全空间下界仍需原两能级证书或完整二次型比较。[推导与认证方式](docs/MOMENT_GAP_UPPER_BOUND.md)

## 6. 持续跟进的证明与证书问题

**下界优先。** 在原格上处理局部转动平均后剩下的中性历史，特别是不同时间窗、自旋混合以及等时闭圈之间的关联。分层估计另需保留四奇激发回到真空的符号和相对动能，检验能否在平行面和相邻穿界层同时打开时压低局部激发费用。只有所有剩余耦合都恢复、可作用到稠密探针族且衰减率与体积无关，才算完成均匀格目标。求和中的重数与接触数必须显式保留。[六边条件反例](research/free-exploration/2026-12-26-boundary/stars/README.md)已排除一种逐邻居最坏边界估计。下列真空矩和原证书任务保留。

1. **完成真空矩上界的最小计算。** 选择固定有理耦合，生成 SU(2) 迹恒等式、Gauss、平稳性和基态正性约束；认证 $`w,q`$ 的区域及严格正的方差下界。输出完整对偶、残差和独立核验，计算可与 $`B_L`$ 比较的激发上界。
2. **扩大激发算符族。** 从相邻方格和矩形回路构造协方差与对易子矩阵，按立方对称性和动量组织。用认证矩区间计算上界，量化每次扩基的增益；保留零动量标量通道的真空减除。
3. **完成解析依赖的逐项外部审读。** 优先审计带根范数中的逆算符界、完整补空间的谱排除，以及带谱向 GNS 的识别。若发现缺口，同步收缩对应参数域和结果状态。
4. **改善原全格证书的总能成本。** 保持占据约束与全局秩一修正有效，改善试探真空和相对残差范数；用已经保存的 $`r=1/64`$ 负结果检验是否真正突破瓶颈。

每轮更新同时交付参数范围、证明或证书、运行数据及失败记录。有限尺寸扫描用于发现结构；覆盖所有充分大体积的结论必须来自明确的生成规则或比较定理。

## 7. 文件与维护

`legacy/` 是历史原件，`docs/` 是当前解释，`results/` 汇总准确分数与来源，`logs/2026-12-10/` 记录本轮实际复跑。每次研究更新同时维护本页、日期日志、结果状态与复现入口；不把预算复算的 PASS 扩写为未检查分析命题的证明。

## 2026-12-24 补充研究记录

[本次独立探索/协作研究归档](research/free-exploration/2026-12-24-collected/README.md)：固定方格扩基、动量分辨原型、体积能隙及矩形四静态源的整理与复跑，以及有限转移矩阵负回归；不将有外荷或单方格结论视为全谱定理。

**固定空间支撑能把上界推近多少？** 在 r=1 的单方格模型中，把一次探针扩到三次，上界由约 3.13506649 降至 3.11386627，参考值约为 3.11386381。[有理证书](research/free-exploration/2026-12-24-collected/fixed-support-polynomial/results/certificate.json)覆盖 5 种角色截断和 1 至 12 次多项式。下一步先检验全格真空矩能否控制四阶矩及方差下界，再判断二次探针能否实际改善上界。

**有限时间数据漏掉什么？** [精确反例](research/free-exploration/2026-12-24-collected/transfer-contraction-regression/README.md)中，两种正测度的零至五阶矩完全相同，其中一种却含有权重仅为 1/6000 的低能态。因此有限阶正性不足以认证全谱下界。还需控制未覆盖的态及体积依赖。四静态源计算单独约束有外荷扇区。
