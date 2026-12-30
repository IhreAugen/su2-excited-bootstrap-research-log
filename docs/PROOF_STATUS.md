# 证明依赖与当前复核范围

[研究导读](RESEARCH_GUIDE.md) · [主题索引](TOPIC_INDEX.md) · [研究计划](../RESEARCH_PLAN.md) · [有限结果](RESULTS.md) · [本轮运行记录](../logs/2026-12-10/reproduction_review.json)

本页记录**精确有限核验**、**附解析证明稿的命题**、**仅生成规则/预算**以及**未完成或失败**。另将有限窗采样的均值和误差列为数值诊断。条件命题要分开读已证的推论与尚未核实的前提。

## 2026-12-30　[短盒激发热迹](../research/2026-12-30-shortheat.md)

[按序号的高能尾](../research/free-exploration/2026-12-28-periodic/shortheat/README.md)已给出算子证明和精确有理核验。[加阶极限及两项限制](../research/free-exploration/2026-12-28-periodic/shortheat/INPUT.md)区分了实际压力差与变分误差。[按实际激发能的尾界](../research/free-exploration/2026-12-28-periodic/shortheat/ENERGY.md)另有两条立方体积分检验。[闭合面和单点插入](../research/free-exploration/2026-12-28-periodic/shortheat/SURFACE.md)进一步给出 21.16 的对数上界，按对偶格计数和第二组区间独立复核。[连续时间单方格积分](../research/free-exploration/2026-12-28-periodic/shortheat/RING.md)把物理相对迹在时间 1.5 的对数上界压到 13.686，2324 个系数区间逐一核对。时间 5 的两条热迹总量和压力条件尚未全部证明。

[五个时间的上界](../research/free-exploration/2026-12-28-periodic/shortheat/TILT.md)有整数包围和球运算复核。[不能只调参数的证明](../research/free-exploration/2026-12-28-periodic/shortheat/LIMIT.md)以两张支撑平面覆盖无界参数域，两路分别用迹导数和割线核验。它不排除真实热迹满足所需条件。

[两条跃迁的相对符号](../research/free-exploration/2026-12-28-periodic/shortheat/COHERENCE.md)由最高权法和 54 阶有理矩阵复核。[18 组分谱下界](../research/free-exploration/2026-12-28-periodic/shortheat/SECTORS.md)通过两条整数途径核验，分别用完整有向图和按高区消元的系数。低能重数是按扇区作极小极大比较得到的序号范围。

[六面共同积分](../research/free-exploration/2026-12-28-periodic/shortheat/CUBE.md)对十组参数的每一种排列都用两路核验。解析反射证明直接处理精确桥积分，有限证书逐一计算混合积分，不要求近似多项式满足反射正性。

12 月 31 日续算的[转角积分](../research/free-exploration/2026-12-28-periodic/shortheat/PHASE.md)仅用保持自由桥端点约束的圆群。两套森林方案各 18 行，分别由连通分量和二元域秩验证。两种算法复核五组参数的 17430 个系数，完整激发迹目标和正通量目标在时间 5 至 6 仍未通过。

[单常数比较的两条限制](../research/free-exploration/2026-12-28-periodic/shortheat/BRIDGE.md)覆盖辅助耦合 $`[0,0.83]`$ 与所有辅助时间。全空间允许扣掉辅助真空，余维一压缩取未扣真空的全辅助迹。给出可加下界，靠自由谱三路枚举、切线包围及独立区间细分检查。

[立方体方法的限制](../research/free-exploration/2026-12-28-periodic/shortheat/BARRIER.md)使用独立的有限下界。41 个顶点标号，13 个代表。整数计算按两个体对角顶点收缩，Arb 计算直接求和并以割线核验。两条支撑平面覆盖整个非负辅助参数域。

[扩大两个窗口](../research/free-exploration/2026-12-28-periodic/shortheat/EXTEND.md)给出短盒隙下界 0.094118 和正通量隙下界 0.170202。已验证新压力的两套行算法与真空 Schur 补。窗口 41 的最高权重建核对 9735769 条有向记录。显式低列和公共指数斜率均复核。$`T=66`$ 的热迹输入通过，$`r=1`$ 全体积结论仍未得到。[首层障碍](../research/free-exploration/2026-12-28-periodic/shortheat/WALL.md)限于所列高能对角及显式低列条件。

[带内跃迁](../research/free-exploration/2026-12-28-periodic/shortheat/STRIP.md)以两种有理算法核对 1629 个局部块。全隙和正通量隙分别升到 0.094668 和 0.170772。三种磁缝的热迹输入在 $`T=65`$ 同时通过。两维反例只约束一条压力和宽度 10 的带内比较。

[多顶点投影](../research/free-exploration/2026-12-28-periodic/shortheat/VERTEX.md)核验 1,130 种局部算符、39,846 个组矩阵和 356,820 个正主元。二周期盒 $`\lambda=1.127`$ 的每面压力上界 0.107710 对全部表示成立。三种磁缝的四个时间分别经整数和区间算法核对。

[短盒 18 组下界](../research/free-exploration/2026-12-28-periodic/shortheat/MULTIPLET.md)在高行消元和未消元原图上均通过。共享输出的边单独检查相干性，组矩阵只用其它边。完整迹和正通量迹在时间 36 同时达标，仍缺时间 5 至 6 的控制。

[中性扇区的压缩](../research/free-exploration/2026-12-28-periodic/shortheat/NEUTRAL.md)核验两个新增的投影和行比较。八阶列给去常数压缩的严格上限。换投影后有限维 Ritz 值不能作为全空间下界。当时正通量门槛的共同时间为 35。

[末列分层对真空归一化的限制](../research/free-exploration/2026-12-28-periodic/shortheat/LASTLAYER.md)在三个短盒扭转下证明有限试探空间的上下界。试探下界适用于物理负真空能，Temple 上端仅限压缩。

[按闭合面同调类合并磁缝](../research/free-exploration/2026-12-28-periodic/shortheat/HOMOLOGY.md)由早时刻八种磁迹的共同 Fourier 系数和单调凸的前缀函数得到三种磁缝的统一上界。未证明原盒在时间 6 达标。

[精确辅助迹在联合求和中的限制](../research/free-exploration/2026-12-28-periodic/shortheat/THRESHOLD.md)　任意起点传播到不晚于 6，正通量上界公式仍大于 0.003094。仅将速率提高到 0.52 时仍大于 0.003015。

[二周期盒的方格配对与中性激发](../research/free-exploration/2026-12-28-periodic/shortheat/HINGE.md)　24 个单方格在带号零和空间作配对，正极因子收益同步缩放。把常数放回后，中性第一激发在 $`G+2`$ 下至少为 1.26862。

[磁平移的成对谱与电中心联合求和](../research/free-exploration/2026-12-28-periodic/shortheat/ROTORS.md)　层内磁平移在选定特征块中给出实偶重数。对不同插入作联合前缀和比较，给原短盒的相对激发迹上界。

[精确辅助迹仍留下的误差](../research/free-exploration/2026-12-28-periodic/shortheat/FLOOR.md)　固定两次中心投影、原短盒真空移位及正通量速率，即使给出精确的 64 个辅助带号迹，任意起算点传播到 $`T\le6`$ 的上界仍大于 0.003185。排除对象是充分公式。

[两次空间伸长的联合中心投影](../research/free-exploration/2026-12-28-periodic/shortheat/CHARACTERS.md)　固定格距 $`r=1`$。在两次伸长中分别用三种中心标号控制正号块的降序部分和。只对短盒给出热迹和真空上界。

[二周期盒八种磁扭转的真空能](../research/free-exploration/2026-12-28-periodic/shortheat/MAGNETIC.md)的四个区间两两不交。带缝真空使用全部常数正交补的中性下界，无须完整空间群不变性。该结果给出原短盒热迹比较的输入，不改变体积一致结论。

[从二周期盒估计原短盒的有限时间热迹](../research/free-exploration/2026-12-28-periodic/shortheat/LIFT.md)对三个磁缝类都成立。两个长向分别使用三次与二次迹比较，保留短向时间接合翻转。原短盒的充分时间在 0.001 网格上为 15.853 和 17.340，体积一致结论不变。

[二周期盒的全部电通量和九个谱下界](../research/free-exploration/2026-12-28-periodic/shortheat/SMALLBOX.md)在二周期盒上成立。全正磁项的物理隙至少 0.9099744，中性隙至少 1.0522644。九个压缩比较对任意固定磁号成立，不能把二周期盒的隙直接传给大盒。

[总电通量奇偶与早期热迹](../research/free-exploration/2026-12-28-periodic/shortheat/CENTRE.md)利用中心插入迹非负性，只将较低的余谱下界用于最多一半的含真空总量。两项充分时间分别为 18.656 和 20.792。

[六步回路与磁势梯度](../research/free-exploration/2026-12-28-periodic/shortheat/STAPLES.md)给出原短盒每一组磁缝上的双对易子二次型界。奇、偶高区压缩下界为 0.93085 和 0.97015，未将其当作物理谱隙。

[十六点覆盖与中心符号的抵消](../research/free-exploration/2026-12-28-periodic/shortheat/PATCH16.md)在固定顶点表示内由 BMV 定理得到四次矩特征标系数的正性。两路有限求积及无穷尾控制给出短盒 $`U_j(19)\le0.017990`$、$`U_j^+(21)\le0.002819`$。

[逐闭合面分配与短轴中心投影](../research/free-exploration/2026-12-28-periodic/shortheat/COLOURS.md)有两路角度和热积分证书。对短盒的三个磁缝类，共同有 $`U_j(20)\le0.016035`$、$`U_j^+(22)\le0.002823`$。只涉及短盒。

[双对易子改进下的六扇区谱界](../research/free-exploration/2026-12-28-periodic/shortheat/COUPLED.md)覆盖短盒全部表示。在同一磁缝真空归一化下，全隙至少 0.370218、正通量隙至少 0.509202。两种激发热迹共同充分时间为 23，时间 6 的估计仍超过预算。

[小立方体新压力与六层双对易子](../research/free-exploration/2026-12-28-periodic/shortheat/CURVATURE.md)均有两路精确证书。新比较严格超过同一条标量压力线加原带内信息的上限。与[全部精确压力线的限制](../research/free-exploration/2026-12-28-periodic/shortheat/TWO_LEVELS.md)适用条件不同。

[六个电通量扇区与逐层真空界](../research/free-exploration/2026-12-28-periodic/shortheat/BANDS.md)有两份有理计算。三种磁缝的短盒全隙至少 0.342418、正通量隙至少 0.467302。热迹的充分时间分别为 22 和 25。[高区两层限制](../research/free-exploration/2026-12-28-periodic/shortheat/TWO_LEVELS.md)只适用于指定压力、带内界与秩计费。$`r=1`$ 的体积一致正隙仍待证明。

## 2026-12-30　[十六阶全量复核](../research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)

分层和、独立运行的直接压力递推、标准库逐词求导、GMP 与 FLINT 的汇总均相符。全量范围是两个流的 214232 个词。两种顶点表示的核对仅覆盖 18 个样本。几何从空目录重建到十七阶，两套接缝计数和全部平移一致。下方[分段结论](../research/free-exploration/2026-12-28-periodic/trace60/WINDOW.md)的常数不变。

## 2026-12-29　[重叠区间内的八阶谱隙界](../research/free-exploration/2026-12-28-periodic/trace60/WINDOW.md)

$`0\le r\le0.77`$ 时下界为 $`1/80`$，$`0\le r\le0.774`$ 时为 $`1/150`$，$`0\le r\le0.775`$ 时为 $`1/875`$。适用于全部 $`L\ge3`$ 的物理空间与周期真空极限的物理 GNS 表示。先用 $`[0,0.7055]`$ 上的 $`140/11099`$，再在前一段终点接上下一段。各段用实际左端重查第四矩、压力多项式、完整与正通量热迹及空间递推。

## 2026-12-29　[八阶立方盒空间和当前判据的限制](../research/free-exploration/2026-12-28-periodic/seamcost/EIGHT.md)

所有合法路径有 $`s/x\lt1/110`$。结合绕行线、晚时刻的 $`T d_0\le s`$ 和立方盒的最优八阶变分值，任意虚时间都排除 $`[0.999,1]`$。保留 $`T\ge9`$ 时排除 $`[0.8995,1]`$。排除的对象是这组证明输入。

## 2026-12-29　[原均匀模型的八阶证书](../research/free-exploration/2026-12-28-periodic/trace60/EIGHTH.md)

固定格距、连续时间，保留全体物理中心通量。$`0\le r\le0.774,\ L\ge3`$ 时 $`m_L\ge3/800`$。周期真空的局部迹范数极限及物理 GNS 下界同样延伸。三个短盒符号共用压缩算子界，各自核验真空能。$`r=1`$ 仍开放。

## 2026-12-29　[补齐第八列的范数](../research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)

总次数 16 的 214232 个词已有完整分层积分。两盒四组 $`9\times9`$ 矩阵逐项核对了电能、磁能、内积及分层半正定性。这里的压力来自电能导数，直接递推仍在进行。

## 2026-12-29　[保留辅助向量的最后一列](../research/free-exploration/2026-12-28-periodic/trace60/COLUMN.md)

$`0\le r\le0.716`$ 上的全部周期和物理 GNS 表示都有正隙 $`2/625`$。将短盒最后一列按电能投影，逐层优化对偶余量，只用到总次数 15。立方盒仍在原七阶试探空间内。

## 2026-12-29　[空间递推与初始误差](../research/free-exploration/2026-12-28-periodic/seamcost/BUDGET.md)

联合接缝验证器接受的每条路径都满足 $`s/x\lt1/100,\ s\lt27/800`$。以七阶立方盒控制晚时刻，取任意合法虚时间并允许使用真实的立方盒热迹，从 $`r=0.918`$ 到 1 仍无法通过。若 $`T\ge9`$，排除起点降至 $`0.825`$。

## 2026-12-29　[接缝比较的必要条件](../research/free-exploration/2026-12-28-periodic/seamcost/README.md)

设 $`s\le0.016,\ x\ge4.12`$，晚时刻以七阶立方盒试探控制压力。若按现有第四矩使用 $`T\ge9`$，则从 $`r=0.768`$ 起不能同时满足所需条件。放开时间后，用共用正通量上界、按接缝分别估计、直接知道立方盒真实热迹这三种输入，排除起点依次是 $`0.831,0.834,0.846`$。各段止于 1。结论只涉及指定的证书。

## 2026-12-29　[第四矩和短向电通量](../research/free-exploration/2026-12-28-periodic/trace60/README.md)

已证 $`0\le r\le0.715`$ 时 $`\inf_{L\ge3}m_L\ge2/625`$，同一物理真空的 GNS 表示保留该下界。[第四矩](../research/free-exploration/2026-12-28-periodic/trace60/MOMENT.md)控制任意高电能，切线斜率对每个本征值选一次。在 $`q=4h\le60`$ 按短向电通量分开计数。全部扇区进入总热迹。七阶试探已足够。

## 2026-12-29　[两盒有限系数的复核](../research/free-exploration/2026-12-28-periodic/eighth/PREFIX.md)

已恢复右次数至 8、总次数至 15 的两盒连通系数。短盒原 473 个分层项与 356 项变号记录逐项复原，立方盒在旧范围内核对 43 个位置。两个实现给出相同的十六、十七阶磁权重。此时尚缺十六阶，后来已在[完整矩阵](../research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)中补算 $`(8,8)`$，并检验了完整八阶变分空间。

## 2026-12-29　[二周期压力与短盒物理正隙](../research/free-exploration/2026-12-28-periodic/window52/README.md)

$`C=(2,2,2)`$ 的中性区显式枚举至 $`4h=52`$，用星界控制余下全部标号。按电能分配余项，得 $`P_C(1.06)\le0.09459`$。代入单个 $`A=(2,3,3)`$ 的常数正交补，核对高区消元和原图两种算法。重算[真空修正](../research/free-exploration/2026-12-28-periodic/window52/interval.txt)后，$`r\le1`$ 的能隙为至少 $`317/5000`$，到 1.023 仍为正。这个压力界适用于任意周期至少为 2 的盒，能隙结论只在 $`A`$ 上成立。

## 2026-12-29　[联合时间与磁接缝](../research/free-exploration/2026-12-28-periodic/balance/README.md)

已证 $`0\le r\le0.71`$ 时全部 $`L\ge3`$ 的物理谱隙及周期真空的物理 GNS 谱隙至少为 $`33/10984`$。[分通量压缩](../research/free-exploration/2026-12-28-periodic/balance/CAPS.md)按 $`4h`$ 奇偶选择高区起点。两个带平移的迹来自[同一个未扭转长盒](../research/free-exploration/2026-12-28-periodic/balance/JOINT.md)，给出两个偏差绝对值之和的界。第一次伸长使用这个界，后续三轴用原半移。七阶波函数和十五阶压力足以封闭证明。十六阶计算独立进行。

## 2026-12-28　[三种接缝与第一次伸长](../research/free-exploration/2026-12-28-periodic/twist/README.md)

[短盒](../research/free-exploration/2026-12-28-periodic/twist/SIGNED.md)逐词核对绕行数。25534 词中有 11 词混合不同绕行类。正电通量热迹从压缩余维减少九项。[最大分组](../research/free-exploration/2026-12-28-periodic/twist/EARLY.md)控制初始周期热迹。[四类重数](../research/free-exploration/2026-12-28-periodic/twist/FIRST.md)只在横截面为 $`3\times3`$ 的第一步使用。两种程序核对十组时间比较和十一条路径，最宽区间到 0.7072。没有使用十六阶断点或十七阶数据。$`r=1`$ 的体积一致结论仍待证明。

## 2026-12-28　[单独核验第十七阶](../research/free-exploration/2026-12-28-periodic/eighth/check17.txt)

直接递推与连通重叠的电能导数逐词相等。每个奇重支撑在面积 9 的平面上有非零投影。已核对符号、有理重数、交叉复用和有限盒总和。十六阶的完整内积及八阶试探的算子余项仍待验证。

## 2026-12-28　[谱切线与四阶矩](../research/free-exploration/2026-12-28-periodic/tangent/TRACE.md)

由平均电能控制每个本征态，用逐边自旋与中心奇偶给四阶矩。两次非嵌套压缩分别按余维 28、46 界定谱序号，原始跃迁图独立复核。保留了[算子取最大值和两个短方向的反例](../research/free-exploration/2026-12-28-periodic/tangent/controls.txt)。新热迹适用于 $`[0.68,R]`$，较小耦合接续上一组下界。$`R=0.706`$ 等四行在列明的时刻失败。

## 2026-12-28　[双边算子余项](../research/free-exploration/2026-12-28-periodic/variance/DUAL.md)和[磁能方差热尾](../research/free-exploration/2026-12-28-periodic/variance/TRACE.md)

在 $`4h\ge35`$ 压缩后对有限矩阵用 Golden–Thompson，不在单个矩阵元上使用迹不等式。原图复核三组新比较，独立算术复算 13 行多项式和早晚余量。[七阶逐词坐标法](../research/free-exploration/2026-12-28-periodic/tiers/verification.txt)已完成全表复核。[同一路径的对照](../research/free-exploration/2026-12-28-periodic/variance/controls.txt)保留三个失败输入。

## 2026-12-28　[从绕行线到试探空间的必要条件](../research/free-exploration/2026-12-28-periodic/shear/CEILING.md)

新路径若沿用短盒输入，立方盒压力下界 $`b'`$ 必须满足 $`3B_A/2-b'\lt0.002814`$。45 段共 672 个端点顺序主子式均为正。时间排除分别以凸函数切线和一万段区间算术复核。只排除指定试探空间和判据的组合。

## 2026-12-28　[半个时间周期的空间接缝](../research/free-exploration/2026-12-28-periodic/shear/SHIFT.md)

实传递核的奇时间频率成对。四的倍数切分上由相同商格的两种描述得到一个新的空间伸长不等式。28 条路径、45 组模型输入经有理数与区间算术检验，36 行给出正下界。[自由谱维数](../research/free-exploration/2026-12-28-periodic/shear/COUNT.md)算到 $`4h=60`$，两种独立收缩一致。保留[反例与 9 个失败参数](../research/free-exploration/2026-12-28-periodic/shear/verification.txt)。

## 2026-12-28　[短盒至 1.005，立方体积一致至 0.66069](../research/free-exploration/2026-12-28-periodic/lever/README.md)

38 组整数权重均通过消元图和原图验证。七阶真空试探给短盒 $`B_A\ge4.469r^2`$。在 45 行两时刻证书中，有理程序与 FLINT / Arb 的判号及早晚两项余量的下取整相同，34 行通过并传递至局部极限。保留 [6 组失败权重](../research/free-exploration/2026-12-28-periodic/lever/rejected.txt)和 [11 组晚时刻超支参数](../research/free-exploration/2026-12-28-periodic/lever/uniform_gap.txt)。

## 2026-12-28　[最短周期上界与孤立环下界](../research/free-exploration/2026-12-28-periodic/cube2/README.md)

[符号比较](../research/free-exploration/2026-12-28-periodic/cube2/SIGNED.md)和[对向漂移非正](../research/free-exploration/2026-12-28-periodic/cube2/OPPOSITE.md)均覆盖奇周期。十六组压力界经两套有理程序验证，共用同一份十四阶词表。已证的跨界角度适用于单时刻读数的和，多时刻乘积仍需控制。

## 2026-12-28　[逐轨道支撑、逆矩阵比较与谱隙](../research/free-exploration/2026-12-28-periodic/profiles/README.md)

22 组逐轨道证书经压缩图和原图两种整数程序复核。复用其中一组延伸至短盒 $`r=0.69794`$，并由 12 个顺序主子式证明[按层取值的限制](../research/free-exploration/2026-12-28-periodic/profiles/minors.txt)。体积一致结果到 0.6124，16 组通过，另 12 组晚时刻预算未通过。

## 2026-12-28　[两条独立输入与七阶空间的限制](../research/free-exploration/2026-12-28-periodic/anchors/README.md)

已证。全部 24 个传播见证首次使用短盒空间估计的相对时间至少为 1.994472，故可在 1.9 单独检验空间费用。17 个区间通过，4 组晚时刻预算未通过。用 50 组短盒有理向量以及 733 个独立主子式检验七阶空间限制。短盒绕行重数为 $`9,6,6`$，已按正确几何重验[两组时间不等式](../research/free-exploration/2026-12-28-periodic/anchors/minors.txt)。

## 2026-12-28　[十四阶电能分布及两道热迹分界](../research/free-exploration/2026-12-28-periodic/tiers/README.md)

已证。新增两个压缩的四组整数权重。25373 个词对应 1082042 个热核有理系数，还原后有 96 个半正定电能层。两种聚合与区间算法的[有理主证书](../research/free-exploration/2026-12-28-periodic/tiers/combined.txt)和[分层复算](../research/free-exploration/2026-12-28-periodic/tiers/blocks.txt)同意 14 行通过和 3 行预算未通过。最宽区间费用 $`0.008788243468\lt0.00879`$。

## 2026-12-28　[九以下电能与能量分段下界](../research/free-exploration/2026-12-28-periodic/filters/SCHUR.md)

已证。用两个算法核对 5276200 个自旋标号的重数表和 1883638 条轨道耦合，分别在原图及 Schur 补检验 32 组整数权重。[14 组体积一致下界](../research/free-exploration/2026-12-28-periodic/filters/uniform6.txt)与[独立区间结果](../research/free-exploration/2026-12-28-periodic/filters/secondary.txt)的费用上界一致，末行 $`0.008787200282\lt0.00879`$。其余三组费用未通过。

## 2026-12-28　[同点调和括号的归约](../research/free-exploration/2026-12-28-periodic/straight/README.md)

二分量行列式关系保持逐边电表示。已证每条归约分支终止。两种配对完整复算了 3013 行，局部仿射展开检查 3876 种乘积。

## 2026-12-28　[短盒第六列与十四次余项](../research/free-exploration/2026-12-28-periodic/sixth/README.md)

已证。逐词确认[两个真空能系数](../research/free-exploration/2026-12-28-periodic/longer/README.md)及[十二阶电能分布](../research/free-exploration/2026-12-28-periodic/pairing/TWELFTH.md)，用 $`H_{77}/63`$ 在唯一需要的正项处下估 $`N_{77}`$。26 个全区间的 Bernstein 与分段区间验证均通过，末行 $`0.008767225943\lt0.00878`$。另 9 组费用未达标。

## 2026-12-28　[周期真空的全序列收敛](../research/free-exploration/2026-12-28-periodic/limit/README.md)

已证。以相同时间接合上的复共轭空间反射控制任意有界算符的插入，从四向窗口得到迹范数收敛、[两带聚类](../research/free-exploration/2026-12-28-periodic/limit/CLUSTER.md)、[极限态纯性与谱](../research/free-exploration/2026-12-28-periodic/limit/GNS.md)及[局部高阶响应](../research/free-exploration/2026-12-28-periodic/limit/PRESSURE.md)。Gevrey 4 阶估计未给实解析性。没有使用其他边界条件下的唯一性。

## 2026-12-28　[电能分层与逆算子的弦](../research/free-exploration/2026-12-28-periodic/kinetic/README.md)

已证。两种中间配对与原迹投影的强迫方程独立给出[410 个词的全部电能系数](../research/free-exploration/2026-12-28-periodic/pairing/README.md)，每个词均以对数内积及真空能两个矩核对。两个磁项符号的算子下界给出逆算子上界。短盒五阶和大盒七阶在 $`0\le r\le0.528`$ 得费用 $`\delta\le0.008786255002\lt0.00879`$，已验证 15 个区间的能量、热迹和无穷段。

## 2026-12-28　[双时间引理与空间传播](../research/free-exploration/2026-12-28-periodic/separate/PROOF.md)

已证。时间缺陷给出下一盒的激发热迹上界，再从同一条伸长的恒等式控制真空能差。24 条路径从两盒费用推得全体积隙，接受的最大费用为 0.00879。两套程序检验 996 次时间比较，另验证 13557 个有限周期实例及无穷段。已重算[15 个区间](../research/free-exploration/2026-12-28-periodic/separate/bounds.txt)。此前对 0.008145 门槛的排除区间仍按原门槛使用。

## 2026-12-28　[直绕行环与反向检验](../research/free-exploration/2026-12-28-periodic/fullgram/WINDING.md)

解析证明带表示指标的空间传递核正性和绕行环热迹下界。即使小盒热迹精确，单短边比较使用大盒六阶或七阶试探向量时，在 $`[0.652,1]`$ 或 $`[0.791,1]`$ 上均不能通过已列的最大门槛。另有相邻立方盒的排除区间。[48 个区间及单点见证](../research/free-exploration/2026-12-28-periodic/fullgram/README.md)经两路有理主子式及全时间下界复核。

## 2026-12-28　[自旋分块与完整热尾](../research/free-exploration/2026-12-28-periodic/recouple/README.md)

精确有限证书配合无界算子估计。短盒有 570607 个非真空低标签，合计 773551 维。独立计数和最高权多项式复核 202283 个轨道行项，52 个算子见证均经整数回代和精确 Schur 消元。小盒估计到 $`R=0.64`$。在[两盒比较](../research/free-exploration/2026-12-28-periodic/half/README.md)中，$`R=0.505`$ 时 $`\delta\le0.008087212178\lt0.0081`$，故 $`m_L\ge27/14600`$ 对 $`L\ge3`$ 一致成立。

## 2026-12-28　[消去最高范数](../research/free-exploration/2026-12-28-periodic/slope/README.md)

五个端点逐行核验 4245 行。插值用 $`h\ge3`$ 及斜率余量控制弦差的负部。由新支撑线可直接去掉 $`N_{77}`$，仍需 $`H_{77}`$，不能把二者同时忽略。

## 2026-12-28　[切面联合密度和交换公式](../research/free-exploration/2026-12-28-periodic/bridges/README.md)

解析充分条件。分别证明等长与不等长切割的热迹比恒等式，给出正定核的异号子式反例、互信息前不可直接用 1 的反例。自由模型已检查。均匀 $`r=1`$ 的乘积重叠下界仍待证明。

## 2026-12-28　[五阶短盒与全体积 0.4735](../research/free-exploration/2026-12-28-periodic/fifth/README.md)

解析比较和精确有限证书。小盒重建 13644 个连通多重集轨道及 3032 个有符号词，两种积分算法的有理输出逐字节相同。先验证整个耦合区间的五个多项式，再验证全热尾、有限层传播及无穷段。端点 $`T=24`$，$`\delta\le0.008087483575\lt0.0081`$，故 $`m_L\ge9/8000`$。

## 2026-12-28　[旋转前驱与时间伸长](../research/free-exploration/2026-12-28-periodic/rotations/README.md)

空间方向等价，时间保持独立。换轴前验证旧盒横向可装入当前截面。14 条条件下界用有理网格和 448 位球算术分别核验，含 662 步与 2642 个有限周期实例。

## 2026-12-28　[端点收缩](../research/free-exploration/2026-12-28-periodic/spinors/README.md)和[大盒奇项](../research/free-exploration/2026-12-28-periodic/odd3/README.md)

谐波乘法的上下支由行列式零锥上的限制及两次反对称微分给出。程序未假设括号表示独立。边长三的奇次压力计算到十五阶，计数按两种方法核验，普通多项式和直接收缩的 182 行有理输出完全一致。

## 2026-12-28　[短盒推进至 0.406](../research/free-exploration/2026-12-28-periodic/slab/README.md)

**证明和精确有限计算。** 412 组积分由两种内核从几何重建。中性逆算子只用在小盒，热迹保留带通量激发。两路独立验证八个区间的五项符号与传播条件。$`R=0.406`$ 时 $`m_L\ge1/150`$ 对全体 $`L\ge3`$ 成立。$`R=0.57`$ 时 $`0.0423436`$ 仅为单个 $`2\times3\times3`$ 辅助盒的下界。

## 2026-12-28　[单短边盒的投影和热尾](../research/free-exploration/2026-12-28-periodic/projections/README.md)

**算子不等式和精确投影计算。** 两条收缩路径逐字节吻合，完整表有 2,275,401 个非零元。重建 801,822 个低电投影，另以相反的矩阵乘法顺序核对 1,279,860 个高投影换基系数。端点各有 3219 行严格占优，逐行重验不依赖分组。覆盖辅助盒全部自旋与通量。单独这一步不提供立方体的真空能差。

## 2026-12-28　[单个短方向的前驱比较](../research/free-exploration/2026-12-28-periodic/thin/README.md)

**条件定理和精确有限核验。** 以 $`2\times3\times3`$ 上的实际标量替代四条边都短的起点。11 份路径由有理数和 448 位球算术交叉检查，六项篡改均被拒绝。所需热迹不等式仍依赖耦合，不能单凭路径给出 $`r=1`$ 的下界。

## 2026-12-28　[耦合端点 0.368](../research/free-exploration/2026-12-28-periodic/boost/README.md)

**证明及有限证书。** 在中性常数块外保留电能支撑线的截距，并分别对直线环和方格的磁像作 Schur 补。两种余项分解、154 个严格正主子式和 16 组路径已核对。对 $`0\le r\le0.368`$ 有 $`\inf_{L\ge3}m_L\ge0.007`$。先前 $`0.351`$ 的失败来自固定参数，已由新证书越过。$`0.369`$ 仍使新证书的最后一组固定参数失败。

## 2026-12-28　[相邻盒的首个全区间证书](../research/free-exploration/2026-12-28-periodic/overlap/README.md)

**解析证明与精确有限计算。** $`0\le r\le0.35,\ L\ge3`$ 的全物理谱隙下界 $`1/380`$ 已闭合。两套逐词重叠算法、两种多项式正性检验和两种高能尾界通过。低电壳只在边长 3 的比较中使用。未假定大体积低能态数、微扰收敛至目标耦合或自旋截断后的反射正性。

## 2026-12-28　[面乘积试探的能量损失](../research/free-exploration/2026-12-28-periodic/hinges/README.md)

**解析排除及精确有理核验。** 在条件独立的 32 条边上同时加入 128 对修正，双中心化只留下所需的局部能量项。动能估计包含所有条件均值的导数及重叠项。结果排除一个指定波函数满足给定相邻盒试探判据。全热迹比、改进态是否足够、原模型在耦合一处的体积一致隙仍待证明。

## 2026-12-28　[经典层传递的试探能量](../research/free-exploration/2026-12-28-periodic/face/LAYERS.md)

**解析估计及精确有限和。** 固定边长 4，把单面乘积波函数的全部混合动能化成一次层传递导数。两个独立程序给相同的局部积分和高阶范数上界。由变分原理可用于不同盒的热迹检验。给定试探态积分的误差与试探态距真空的误差必须分别控制。

## 2026-12-28　[缺边收益、热态熵与自旋尾部](../research/free-exploration/2026-12-28-periodic/entropy/README.md)

缺边镜像正性、归一化试探映射、顶点单态收缩、中心符号秩和局部极大值原理给出解析比较。分数和 256 位球算术独立检查参考迹和 16 组系数。误差适用于原格 $`r=1`$。它没有给出截断物理迹本身。

## 2026-12-28　[两个幂和的锐界和任意步长](../research/free-exploration/2026-12-28-periodic/ratios/STRETCH.md)

解析上证明小缺陷时最坏的单方向幂和由两个权重达到。固定 13 组端点，用分数及 416 位球算术独立检查 699 步和无穷段的进入条件。比较所用的中间盒只指定几何。$`r=1`$ 的起点热迹值未取得。单边误差仍用[完整物理空间的投影证明](../research/free-exploration/2026-12-28-periodic/THERMAL.md)。

## 2026-12-28　[完整压力的小耦合渐近与分段求和](../research/free-exploration/2026-12-28-periodic/hopping/README.md)

**解析证明。** 分段恒等式、带标记的收敛估计、双根及三维积分给出固定充分小正耦合的完整压力差。缩放极限在复紧集一致，因而对每个固定附加阶得到真实系数的大周期极限。

**部分和。** $`r=1`$ 时的全频率上界和指数率区间仅计一层至二次、两层至四次的开段。两种电传播对 12 个弯折环的分数核对是有限检验。完整压力与热迹判据仍开放。

## 2026-12-28　[所有周期的第二绕行项](../research/free-exploration/2026-12-28-periodic/frequency/README.md)

**解析及精确计算。** 三间隙核的 Hilbert–Schmidt 界、六个有理二次型和区间比较控制主谱，其余谱及高频尾由平方迹控制。$`L\ge3`$ 的符号、$`L\ge4`$ 的偏差方向及极限斜率均已覆盖。试探因子的数值选取不作为证明输入的谱估计。

## 2026-12-28　[直带与附加一对插入](../research/free-exploration/2026-12-28-periodic/defect/README.md)

**解析公式及有限算术证书。** 对 $`L\ge3`$，把下一偶次系数写成同面、纵向近邻、横向面三个迹。零频主本征态给出带负号的渐近式。[两种自旋与坐标算法](../research/free-exploration/2026-12-28-periodic/defect/CERTIFICATE.md)逐项核对，有限周期另作端点积分。该推导未交换扰动级数与无限体积极限。

## 2026-12-28　[周期表](../research/free-exploration/2026-12-28-periodic/periods/README.md)与[穿线项](../research/free-exploration/2026-12-28-periodic/periods/PLANE.md)

**逐阶精确值。** 两套几何重建全部周期轨道，最高自旋与实四元数递推核对 7219 组有向面词。**解析极限。** 穿线压力差中首个平面系数的面积指数有正极限，已给严格双侧界。固定耦合的压力差仍缺余量。

## 2026-12-28　[混合跨界网络](../research/free-exploration/2026-12-28-periodic/networks/README.md)

**解析估计及有限有理证书。** 对满足局部无圈、收缩后成树的混合多重集，控制完整联合累积量在原格 $`L\ge6,\ r=1`$ 的绝对和。小壳的提升例外、回路的密度界与全时间卷积共同给出结论。角圈反例用四元数坐标独立核验。未收录的图及一般真空读数仍待控制。

## 2026-12-28　[高自旋误差](../research/free-exploration/2026-12-28-periodic/THERMAL.md)

由中性邻居约束分出端点 Casimir，带荷热迹的单边指数在 $`L\ge4`$ 为 $`(22/15)j(j+1)`$。物理热迹与整个低能投影的压缩误差分别用两组有理不等式检查。[每面能量误差](../research/free-exploration/2026-12-28-periodic/ENERGY.md)用保迹重置，须先区分带外荷的有限空间与物理子空间。加倍盒比值仍是待证输入。

## 2026-12-28　[周期热迹及空间压力差](../research/2026-12-28-periodic.md)

**充分条件。** 四个方向的正传递、逐步递推和整数边长插值给出 $`Q\ge47/48\Rightarrow m_L\ge(\log 2)/(32T)`$。起始比值尚未在 $`r=1`$ 处验证。**无条件的系数定理。** 真空压力差的第一个非零系数出现在 $`2L`$ 阶，整环积分为正。两套时间积分与独立波函数的有限对照见研究记录。另见 [第一篇正文及证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap)，原稿保留。

## 2026-12-27　[六阶第二种计算及有限观测误差](../research/2026-12-27-independent.md)

**精确有限计算。** 新求解器重建全部 8365 行。原程序的 210478 个形式块中，210308 个非零块的自旋、Haar 平方积分和维数因子逐块相符，170 个零块逐一列出。原预算得到复核，使用逐行有理数把 $`2/9`$ 处的界提高到 $`0.056678325232`$。

**解析补充。** 原两窗的下界可用归一化的末端预测加强。全边可见的短窗、单时刻变精度方案均单独给出误差界。原稿第 7 页的平面构造应取整数 $`a`$，附录 B 末尾的算符范数应明确限制在条件中心化空间。两点均见[推导与反例](../research/free-exploration/2026-12-27-independent/OBSERVATION.md)。均匀 $`r=1`$ 的所需相关估计仍待证。

## 2026-12-27　[论文初稿](../paper/no-band-counting-2026-12-27/README.md)中的证明依赖

定理 1 使用逐边融合和物理空间最小非零电能。第一式完全解析，第二式另用附录 A 的六阶有理上界。定理 2 使用附录 B 的条件桥和两窗的物理投影，不使用定理 1 或低带计数。命题 1 直接处理整个指定方向为奇的物理空间，故推论 1 不依赖最低通量态的唯一性或直线谱权。式 (7.2) 的两个前提仍待证。第 8 节引述的独立结果和数值对照各自保留原有证据等级。

## 2026-12-27　均匀 $`r=1`$ 模型的阶段结论

单通量的[局部反号核比不等式](../research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)和[虚时间耗散判据](../research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)均无需预设中性隙。前者仍需对任意允许边界输入证明统一余量，后者需累计耗散的下尾估计。中性和单通量两个扇区都缺体积一致正下界。[局域低能模](../research/free-exploration/2026-12-26-boundary/signs/TAIL.md)是辅助二次型现象，不能据此推出规范模型无隙。

## 2026-12-27　扣除最近邻参考矩阵后的协方差

[平方余项恒等式](../research/free-exploration/2026-12-26-boundary/replica/RESIDUAL.md)将 $`\mathbb E\chi_0-1/4-\bar w^2`$ 写为条件协方差相对参考矩阵的归一化平方距离。用外部平均的一阶矩与动能分别作 Cauchy–Schwarz 可处理未知低能平方权。要约束一般奇函数，还需线性近似误差。

## 2026-12-27　有向初态的耗散与局部核比较

[虚时间耗散](../research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)将有向初态和反号初态的可辨认性写成一个密度比的梯度积分。开时间有限窗下界只需该量的负指数矩及显式起始代价。[局部核比较](../research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)给出 $`m_{100,L}\ge\lfloor L/3\rfloor\log(1/R_L(T))/T`$。两者均未证明均匀一的体积一致正隙。

## 2026-12-27　有限局部桥与定向端点

[有向端点比较](../research/free-exploration/2026-12-26-boundary/signs/LOCAL_BRIDGE.md)只需一层法向链路与两张切向平面的条件桥，物理动能比较仍用 $`\kappa`$。自由对照中记 $`B=L^2 e^{-3H/2}\asymp\log L`$，则最坏端点的调和重叠为 $`(1+o(1))\sqrt{\pi/(32B)}e^{-8B}`$。相互作用下的同类估计仍缺失。[持续未命中](../research/free-exploration/2026-12-26-boundary/signs/PERSISTENCE.md)的变分比较上界常数降到 $`4/3`$。

## 2026-12-27　无需预设中性隙的单通量判据

[多时刻检验](../research/free-exploration/2026-12-26-boundary/signs/PERSISTENCE.md)证明 $`m_{100,L}\ge(1-\rho)/(1+\kappa)`$，其中 $`\rho`$ 为每单位虚时间重新条件抽取、全部辅助层连续未命中的渐近概率根。[开闭时间比较](../research/free-exploration/2026-12-26-boundary/signs/LOOPS.md)给出只含有限时长路径积分的充分条件和显式误差。所需收缩和中性谱隙都仍未证明。

## 2026-12-27　热浴谱底的反向推论

在 $`r=1`$，以 $`b`$ 记完整物理单通量空间内所有方向的单边条件方差和的谱底。[高电谱估计](../research/free-exploration/2026-12-26-boundary/signs/REVERSE.md)证明 $`b=o((\log\log L/\log L)^2)`$ 蕴含 $`m_{100,L}\to0`$。磁面只移动一级球谐次数在证明中不可省略。辅助非局域磁势的例子有单边阶乘尾而热浴与连续谱底相差同阶对数因子。

## 2026-12-27　体积一致的局部逆核界及其局限

[小盒代价与加权能量](../research/free-exploration/2026-12-26-boundary/signs/GREEN.md)给出辅助 Green 核任意固定阶的条件矩指数衰减，允许任意非负逐站矩阵势。另一方面，[交替符号快速转动](../research/free-exploration/2026-12-26-boundary/signs/MASS.md)在原格中实现正概率历史，使所有规定小盒下界至少 $`1/20`$，真实条件法向层仍有指数慢奇信号。故该正性本身不能给出逐外场比较。

## 2026-12-27　辅助时空能量的匹配尾界

[单层 Neumann 盒与 Dirichlet 试探态](../research/free-exploration/2026-12-26-boundary/signs/TAIL.md)给出有限窗期望计数除以站时体积为 $`\exp(-\Theta(E^{-5/2}))`$，适用条件是 $`E`$ 充分小且 $`L,T\ge CE^{-1/2}`$。固定两端构型仍成立。其对象为横向平移与时间导数构成的随机二次型。

## 2026-12-27　分块对齐和树路二阶矩

[规范转动和球帽积分](../research/free-exploration/2026-12-26-boundary/signs/ALIGNMENT.md)给出事后选取的分块常方向的指数矩推论。速度比较还覆盖绝对连续慢变方向。[多尺度末段](../research/free-exploration/2026-12-26-boundary/signs/MULTISCALE.md)在有界物理动能的平方权下，对固定允许树路读数给出 $`O(L^{-2/3})`$ 条件二阶矩界。[连续对偶权](../research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md)在非负偶最优权中唯一，压缩最优权强收敛。

## 2026-12-27　非线性树路读数与低能平方权

[短窗尾界](../research/free-exploration/2026-12-26-boundary/signs/TREE.md)对预选树和逐站有界、Haar 中心化的单条路径函数，控制条件二阶矩达到固定正数的外场。固定多项式大小字典时，归一化 $`f`$ 的平方权在该集合至多 $`C_p[L^{-p}+\sqrt{\log L}\,\mathcal E(f)/L]`$。选择规则须避开被释放平面的短窗，允许使用另一平面和法向资料。该结果无需中性隙。

## 2026-12-27　非负最优权与有限切片障碍

[逐构型非负权](../research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md)给出 $`\lambda\ge J_L/(2/\delta+\kappa+2\sqrt{\kappa(2-J_L)/\delta})`$。另由[受限符号更新](../research/free-exploration/2026-12-26-boundary/signs/RESERVE.md)分离有低能偶延拓的慢模。充分大偶格上，[任意有限张切向时间片](../research/free-exploration/2026-12-26-boundary/signs/CYLINDER.md)仍与全层奇费用指数小的连续历史相容。这族构造在给定完整初值后概率指数小。典型真空下的一致代价和中性隙仍未证。

## 2026-12-27　条件相关的矩阵界与固定表失效

[平方相关](../research/free-exploration/2026-12-26-boundary/replica/OBSERVABLES.md)给出线性和逐站相加奇谐波的受限 Rayleigh 商下界。成组三元信号在两站独立时仍可指数慢。给定完整切向历史和共同初值，有限深度读数的平稳期望有[非负余项](../research/free-exploration/2026-12-26-boundary/replica/KERNEL.md)。固定接触表的全奇近邻核正部期望发散，远距核二阶矩发散。分别重抽时，固定有限格的非对角核二阶矩有限。

## 2026-12-27　全层代价和夹层投影

[乘积估计](../research/free-exploration/2026-12-26-boundary/signs/PRODUCT.md)给出 $`\lambda\ge (1-e^{-1})(1-e^{-1/2})J_L/(\delta^{-1}+\kappa)`$。$`J_L\to0`$ 等价于允许观察全部切向历史时，存在每层分别为奇、一步翻转概率趋零的标量符号。[投影定理](../research/free-exploration/2026-12-26-boundary/signs/STITCH.md)式 (21) 证明整块重抽对数厚夹层的相对中心取向后，有界动能的单通量态相关趋零。局部混合、真实 $`J_L`$ 及中性隙的一致下界仍开放。

## 2026-12-27　最低接触强度与给定零时刻行的障碍

[时间线定理](../research/free-exploration/2026-12-26-boundary/signs/COLUMN.md)对 $`1\le b\le2`$ 证明 $`\mathbb E[w\mid U(0)]\le C e^{3.018H}/L^2`$。在 $`H\le a\log L,\ a\lt500/1509`$ 时，含未知本征态平方权的割重下界也趋零。任意窗长的内部连通在 $`b=1`$ 仍无证明。[观测代码与开时间样本](../research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)不用于这一推导。

## 2026-12-27　长时重抽与静态奇函数

[长时重抽](../research/free-exploration/2026-12-26-boundary/signs/LONG.md)给出单通量比较、随机正反扫描的双向二次型界、半程信息的必要增长、连续分格的双侧误差和冻结场邻域的指数判错界。式 (5a) 的下界对静态费用平均值为一次。实际平均值的一致正下界未得。

[独立三球块](../research/free-exploration/2026-12-26-boundary/signs/AMPLIFY.md)严格展示另一种判别饱和机制。该反例针对推理，使用独立分块和每块一个线性高斯记录。

## 2026-12-27　切向链路动态产生的收缩

[分部积分和配方](../research/free-exploration/2026-12-26-boundary/rotor/TRANSPORT.md)对原真空中的辅助算符 $`D+\gamma(4I\pm M)`$ 给出与体积无关的正下界，覆盖全部非平凡球谐。两张活动面可减少梯度代价。对同一条外场作[张量平方与距离加权](../research/free-exploration/2026-12-26-boundary/rotor/MOVING_WALK.md)，逐对站点取范数后仍可指数衰减。原物理问题不能直接去掉中间的平行移动换成这一估计。

## 2026-12-27　中性低谱避开大块近中心磁面

[筛查定理](../research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)证明两种指定磁面事件的局部动能代价、低谱投影范数、截断变分误差以及整段路径传递误差。在双副本中共享链路的似然分母参与二阶导。局部误差可按随机切口求和。有限读数的中性判据为充要条件，逐盒判据为充分条件，所需相关上界仍缺。

[远端条件化](../research/free-exploration/2026-12-26-boundary/reveal/DISTANT.md)对 $`t\ge4`$ 再证整段误差，允许用距离至少 2 的资料作条件并控制多段重复访问。

## 2026-12-27　一个整层符号的恢复率

[判据、重抽及异常方向](../research/free-exploration/2026-12-26-boundary/signs/MODES.md)给出能量比较。预定方向的规范平均有反向限制，冻结场邻域上四个实方向即使经过平均每站 $`L`$ 次重抽仍保留对数级积分响应。邻域概率可随体积下降。

[单面反演](../research/free-exploration/2026-12-26-boundary/signs/LABEL.md)与[奇球谐外推](../research/free-exploration/2026-12-26-boundary/signs/UNIFORM.md)证明独立钟在 $`\tau\le a\log(L^2)`$、$`a\lt1/3`$ 时的判别饱和，后者覆盖任意连续外部。该结论不覆盖 $`\tau\asymp L`$ 或遍历每一站的确定顺序。获得单通量一致正隙仍缺正向估计。

## 2026-12-27　有向高斯观测和细网格的障碍

[正配方](../research/free-exploration/2026-12-26-boundary/signs/THIN.md)、[割重失效](../research/free-exploration/2026-12-26-boundary/signs/SLAB.md)、[任意单时刻信号的方差损失](../research/free-exploration/2026-12-26-boundary/signs/GAUSS.md)与[全观测的窗端误差](../research/free-exploration/2026-12-26-boundary/signs/ENDPOINT.md)均有解析证明。细网格障碍在给定当前构型后成立，覆盖两种真空权重。适用对象是未先合并因子的逐表常数删减与原振幅割重。

原层的奇通道下界仍是条件命题。普通真空的响应矩输入给出与中性隙的比较，给定当前构型的响应矩输入可不依赖中性隙。两类矩均尚未得到所需的体积控制。

## 2026-12-27　磁能和动作中的动能损失

* [单层估计](../research/free-exploration/2026-12-26-boundary/rotor/MAGNETIC.md)用标量回返概率下界平方根对角块，单球全谐波有两套有理核验。无须冻结桥的时间变化，任意条件密度适用。
* [单通量](../research/free-exploration/2026-12-26-boundary/rotor/STATIC.md)、[时变奇相关](../research/free-exploration/2026-12-26-boundary/rotor/MOVING.md)及[全隙](../research/free-exploration/2026-12-26-boundary/rotor/VOLUME.md)有解析推导和区间证书。一般正耦合行分段估计逆 Fisher 信息。不使用低能带数，仍有面积或体积损失，未证 $`r=1`$ 的体积一致正隙。

## 2026-12-27　符号图与原格连通性

* [割重比较](../research/free-exploration/2026-12-26-boundary/signs/GRAPH.md)及双份交换有解析证明稿。[平面穿越](../research/free-exploration/2026-12-26-boundary/signs/STAR.md)证明强度 $`b+W`$、$`b\ge2`$ 的单份图从普通真空得到的式 (14) 右端至多 $`O(L^{-1})`$。该障碍适用于任意半窗长、剪枝及保留平行分支的二度链消去。
* [联合代价](../research/free-exploration/2026-12-26-boundary/signs/COST.md)使用既有删面与动能不等式。纬度配方和正多项式独立核验局部动能输入。真实加权式 (12)、双份图或先相消后取绝对值的算法不由上述结论排除。

## 2026-12-27　局部重合与磁能

* [特征线比较](../research/free-exploration/2026-12-26-boundary/patch/WALL.md)对任意传播时长控制本征态两支的磁能下尾。[逐支作用量](../research/free-exploration/2026-12-26-boundary/patch/LOCAL.md)在文中给出的时长和选面条件下有面积下限。二者都只限制证明方法。
* [两支密度改造](../research/free-exploration/2026-12-26-boundary/patch/PAIR.md)沿用镜面核的严格正性，给出逐掩码的必要条件。几何枚举同时检验奇、偶周期并区分掩码自身及与其镜像的并集。一般条件重抽的作用量和最小奇割的实际下界仍未证。

## 2026-12-27　全格去真空能量

[正负部比较](../research/free-exploration/2026-12-26-boundary/heat/FULL.md)和[球面混合配方](../research/free-exploration/2026-12-26-boundary/heat/SPHERE.md)有解析证明稿。一般正耦合两行只用基本磁势界。$`r=1`$ 的加强行使用 $`P(29/20)\le0.28704`$。[独立重建](../research/free-exploration/2026-12-26-boundary/heat/comparison.py)重新生成 47740 项及 23716 个 Schur 补条目，并用整数消元核对全部 154 个顺序主子式。结果保留体积指数，不替代强耦合的一致界。

## 2026-12-27　时变双层

[热桥作用量](../research/free-exploration/2026-12-26-boundary/heat/BRIDGE.md)和[微分 Gauss 下的速度](../research/free-exploration/2026-12-26-boundary/heat/SPEED.md)给出时变条件奇收缩。正反向路径律、任意非负端权下磁势的上界和非单态的正交分解有解析证明稿。费用有[单向有理积分](../research/free-exploration/2026-12-26-boundary/heat/bridge.txt)，另有一套[浮点交叉检查](../research/free-exploration/2026-12-26-boundary/heat/crosscheck.txt)。固定窗收缩尚不能给出瞬时 Poincaré 常数的同等改进。

## 2026-12-27　热平均与微分 Gauss

* [两份密度的重叠](../research/free-exploration/2026-12-26-boundary/heat/BASE.md)、[逐行耗散](../research/free-exploration/2026-12-26-boundary/heat/DISSIPATION.md)、[识别截面](../research/free-exploration/2026-12-26-boundary/heat/LABEL.md)和[有限体积下界](../research/free-exploration/2026-12-26-boundary/heat/ACTION.md)有解析证明稿。单通量结论使用原均匀格。给定外场的静态层隙与时变路径收缩分开证明。
* 几何和时间常数有[精确计算](../research/free-exploration/2026-12-26-boundary/heat/README.md)。面积系数 1.33260 用到[定向星](../research/free-exploration/2026-12-26-boundary/membrane/STAR.md)，1.31455 用到[大格压力](../research/free-exploration/2026-12-26-boundary/electric/PRESSURE.md)。两者都不能推出体积一致正隙。

## 2026-12-27　随机揭示与真实坏块

* [方差导数](../research/free-exploration/2026-12-26-boundary/reveal/RANDOM.md)与[分割递推](../research/free-exploration/2026-12-26-boundary/reveal/PLANES.md)有解析证明。[离散例子](../research/free-exploration/2026-12-26-boundary/reveal/masks.txt)核对掩码恒等式和切口算术。
* [反例](../research/free-exploration/2026-12-26-boundary/reveal/RARE.md)排除最大预测指标的体积一致指数矩、统一分位控制和二维根盒的固定最坏上界。允许 $`\log L`$ 量级损失的单通量判据仍待验证。

## 2026-12-27　有限读数与通量激发

* **解析证明。** [条件桥](../research/free-exploration/2026-12-26-boundary/reveal/BRIDGE.md)用整组重抽和固定读数的可见边收缩，给两端最大相关上界。[有限窗口](../research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md)将它转换为等价判据。[第二能量](../research/free-exploration/2026-12-26-boundary/reveal/SECOND.md)和[三符号模型](../research/free-exploration/2026-12-26-boundary/reveal/SIGNS.md)不假定强耦合带计数。
* **范围与反例。** [改变时间步长](../research/free-exploration/2026-12-26-boundary/reveal/SCALE.md)得到任意固定 $`r\ge0`$ 的版本。任意端权下一般无法去掉对数窗长，自由真空不受这个反例限制。
* **精确有限核对。** [常数、字符和十二张图](../research/free-exploration/2026-12-26-boundary/reveal/check.txt)以及[四态反射](../research/free-exploration/2026-12-26-boundary/reveal/chain.txt)。有噪声的试验未通过预设的条件相关门槛，保留失败。
* **未完成。** 尚无 $`r=1`$ 下两份记录间所需的最大相关上界。低八态结论以单通量相对中性隙趋零为前提。

## 2026-12-27　开口截面和量子侧信息

* **解析证明。** [删面代价](../research/free-exploration/2026-12-26-boundary/disorder/DELETE.md)和[短虚时间插入](../research/free-exploration/2026-12-26-boundary/disorder/PULSE.md)给出中心翻转的低能谱权上界。物理纯态的[二元标签](../research/free-exploration/2026-12-26-boundary/disorder/LABELS.md)及[连续规范转动](../research/free-exploration/2026-12-26-boundary/disorder/FOREST.md)都给出完整链路张量积内的纠缠下界。
* **精确计算。** [两套星矩阵](../research/free-exploration/2026-12-26-boundary/disorder/check.txt)逐项核对 21218 项。[独立方格检验](../research/free-exploration/2026-12-26-boundary/disorder/SQUARE.md)保留初算的符号错误和扩大精度后的整数残差。
* **适用边界。** 整截面的拓扑标签可以完全确定。开口插入所得的长时间上界会饱和。三维谱隙的一致正性仍待证明。

## 2026-12-27　通量、低能路径与带谱

* **解析证明稿。** [整层翻转](../research/free-exploration/2026-12-26-boundary/membrane/FRAME.md)用端点规范不变性和有向条件符号。保留压力与辅助转动的全部代价，只得到固定体积非零通量下界。[电自旋尾](../research/free-exploration/2026-12-26-boundary/electric/TILT.md)依赖三轴的两侧重复、动能权重和单面带宽。大尺寸改进另用对角周期盒的压力极限。两者都在原均匀一上。
* **条件命题与反例。** [真空符号检验](../research/free-exploration/2026-12-26-boundary/membrane/SIGN.md)中的单层条件奇相关是充分条件，另需中性下界。固定时窗的双端点判别在自由点也会趋于完全可预测。
* **较小耦合的解析证明稿。** [五阶高壳列](../research/free-exploration/2026-12-26-boundary/pole/ROOTED.md)与[十二步传播](../research/free-exploration/2026-12-26-boundary/pole/POWERS.md)分别控制短前缀与任意长传播。[全阶求和](../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)给出 0.15 的构造半径、0.1226 的纯绝对连续区间端点、0.1017 的标量最低端点。更大的低带切口只沿用下面较小半径的旧证明。
* **精确有限核验。** [定向磁面](../research/free-exploration/2026-12-26-boundary/membrane/star_check.txt)和[电能扰动](../research/free-exploration/2026-12-26-boundary/electric/tilted_check.txt)分别对 155236、620944 个元素比较。位置表[对比两套生成程序](../research/free-exploration/2026-12-26-boundary/pole/CHECKS.md)，包括十四阶的 6051 组。旧版和新版均使用相同空间几何输入。
* **未完成。** 未控制全部密集弯折的绕行路径。中性去真空的慢方向仍未排除。小耦合的谱序不能外推至均匀一。

## 2026-12-26　虚时间跨界

[总览](../research/2026-12-26-boundary.md) · [全套复算](../REPLAY.md)

* **解析证明稿。** [原格条件方差](../research/free-exploration/2026-12-26-boundary/neutral/README.md)只对指定观测归一化。[整层谱隙](../research/free-exploration/2026-12-26-boundary/curtain/README.md)依赖切向边只属于一张打开的面、离散增量逼近、带权条件方差和共轭不变性。[原格拼接](../research/free-exploration/2026-12-26-boundary/curtain/BRIDGE.md)另依赖接触几何、双荷代价、选树及时间积分。
* **长圈的解析证明稿。** [观测漂移](../research/free-exploration/2026-12-26-boundary/holonomy/FILTER.md)使用条件二阶导数及共同转动。[多圈熵](../research/free-exploration/2026-12-26-boundary/holonomy/JOINT.md)按互不共边的分段累计。[短时桥](../research/free-exploration/2026-12-26-boundary/holonomy/BRIDGE.md)按实际端点律回收。结合真实真空矩与通量严格正性，可证[直线上的最低谱权指数趋零](../research/free-exploration/2026-12-26-boundary/holonomy/WINDING.md)。[有限核验](../research/free-exploration/2026-12-26-boundary/holonomy/CHECKS.md)覆盖系数、负对照和几何。全谱下界仍缺。
* **闭合基本面的解析证明稿。** [有限格精确响应](../research/free-exploration/2026-12-26-boundary/diagonal/AXIS.md)对所有取向和时间权同时成立。[压力比较](../research/free-exploration/2026-12-26-boundary/diagonal/MIRROR.md)先取能量密度极限。[几乎处处的角度界](../research/free-exploration/2026-12-26-boundary/diagonal/ANGLE.md)限于周期真空的局域极限和一侧线性基本面，不保证指定 $`r=1`$。
* **原均匀格带荷路径的解析证明稿。** [整段路径](../research/free-exploration/2026-12-26-boundary/gauge/README.md)用共同转动的热核梯度、Gaussian 投影及条件独立。[双窗](../research/free-exploration/2026-12-26-boundary/gauge/WINDOWS.md)要求后窗旋转有指定表示或后窗 Haar 平均为零。辅助重抽估计不控制任意闭圈单态。
* **分层全格解析证明稿。** [定理](../research/free-exploration/2026-12-26-boundary/stack/README.md)用强穿界层的单元传播、局部对数方程、两个角速度变分与条件方差，覆盖未截断的物理端态。余下面允许任意接触，但每面强度受统一小常数限制。[脚本](../research/free-exploration/2026-12-26-boundary/stack/CHECKS.md)独立核对有限转动、四圈代数及有理数不等式。
* **未指定接触位置的估计。** [两根荷](../research/free-exploration/2026-12-26-boundary/curtain/TWO_CHARGES.md)及[四边求和](../research/free-exploration/2026-12-26-boundary/curtain/ALL_SIDES.md)用分数主元和全长度区间比较。[多点证明](../research/free-exploration/2026-12-26-boundary/curtain/TILT.md)依赖给定增量后的私边分离、真空切口及带权 Poisson 方程。[接回原格](../research/free-exploration/2026-12-26-boundary/curtain/MANY.md)还需接触分拆和稀疏条件。[独立有限枚举](../research/free-exploration/2026-12-26-boundary/curtain/incidence.txt)验证小规模分拆恒等式。
* **原格小耦合谱。** [图空间及补空间排除](../research/free-exploration/2026-12-26-boundary/pole/BOUND.md)使用真空漂移、六边返回和空间卷积的有理主控。[无限体积](../research/free-exploration/2026-12-26-boundary/pole/BAND.md)另需局域物理谱测度收敛和磁探针一致可逆。带的位置、最低支的排序、纯绝对连续性的参数域各不相同。
* **有限计算。** 球谐和普通坐标两种递推在相同几何词上比较，保留[十四阶压力](../research/free-exploration/2026-12-26-boundary/bulk/FOURTEEN.md)、[直绕行线](../research/free-exploration/2026-12-26-boundary/string/README.md)、[单侧预解式对照](../research/free-exploration/2026-12-26-boundary/pole/consensus.txt)。[路径样本](../research/free-exploration/2026-12-26-boundary/paths/README.md)只作诊断。
* **未完成。** 在 $`r=1`$，三维均匀格需要未受观测限制的衰减或能探测整个谱的充分族，同一层稠密接触、共享私边、多时刻非线性关联和相交高重支撑仍有缺口。[错误的单端计费](../research/free-exploration/2026-12-26-boundary/curtain/unselected-invalid.txt)已排除，修正的双荷结果只用于所述几何。

## 2026-12-26　去掉低能带秩输入

| 项目 | 当前状态 |
| --- | --- |
| [均匀模型六阶下界与必要条件](../research/free-exploration/2026-12-26-gap/DRIFT.md) | 解析证明稿加有限有理计算。依赖旧顶点范数、返回引理及局域谱测度传递。到 $`r=2/9`$，不依赖第一带态数。小漂移条件必要求 $`r\lt13/40`$。 |
| [有限体积热核比较](../research/free-exploration/2026-12-26-gap/TIME.md) | 任意正参数。体积增大时此下界趋零。 |
| [时空条件方差](../research/free-exploration/2026-12-26-gap/TIME.md) | 局部假设推出全谱下界的条件证明。大参数未验证该假设。 |
| [开块和非均匀全格](../research/free-exploration/2026-12-26-gap/TILES.md) | 角向单态、带荷谱及跨块小扰动均纳入。均匀大参数超出范围。 |
| [有限核验](../research/free-exploration/2026-12-26-gap/full.txt) | 六阶账本重建、环面枚举、双面区间与投影常数。独立行列式和四元数检查不替代分析证明。 |

## 2026-12-25 局域奇矩和消元

[审查与反例](../research/2026-12-25-local-gap.md) · [修订稿](../research/free-exploration/2026-12-25-local-gap/PROOF.md) · [独立分数复核](../research/free-exploration/2026-12-25-local-gap/check.json)

| 命题 | 审查结论与依赖 |
| --- | --- |
| A 有限体积下界 | 成立。式 (9) 的切口计数独立于负惯性。式 (18) 控制单射，式 (21) 保留列空间外误差。 |
| A 有限体积上界 | 成立。常系数方向的奇矩商只用探针谱权和完整残差。 |
| B 有限体积下界 | 保留 $`PR,QR`$ 的式 (26) 成立。仅消除高块的旧推导失效。与 A 共用真空、顶点范数和返回界。 |
| 下界的极限传递 | 周期真空任一局域极限的物理 GNS 中成立。无界项只在单边，另估周期缝。 |
| 上界的极限传递 | 同一范围成立。固定支撑波包先取体积极限，五阶矩控制低矩尾，再放大支撑。 |
| 数值和范围 | 六组精确预算逐项通过。程序检查有限代数，不承担上述分析证明。尚未显式生成高阶列。 |

本次只审查该稿的证明链。下列历史 note 的谱流、任意精度终止等独立命题保留原有状态。

## 1. 命题到证据的对应

| 项目 | 已有内容 | 本轮可确认的范围 | 后续核查入口 |
| --- | --- | --- | --- |
| 完整二维物理窗 | 63 维有理 Gram、Hamiltonian、对偶及窗外误差 | 重新构造和核对 3969 个位置；准确惯性和分支预算通过 | [完整后端](../legacy/full_backend/README.md) |
| 三维有限受限对偶 | 两变量、三标量约束；真空试探能和电尾 | 全部有理量、分母、目标及约束通过 | [独立验证器](../legacy/note_20261119/verify_dual_entries.py)；[对偶证明](../legacy/note_20261119/source/certificates.tex) |
| 低能谱投影尾与压缩 | Sylvester 方程、全窗耦合、两分支 | 审查了空间比较、量词和上下界方向；预算可重算 | [尾界审读](../legacy/note_20261119/audit_tail_dual.md) |
| 统一强耦合 gap | 带根 Fourier 范数、真空级数与完整补空间逆的证明稿 | 有限常数及代数检查通过；未从零重证每个函数空间估计 | [vacuum.tex](../legacy/note_20261119/source/vacuum.tex)；[基础审读](../legacy/note_20261119/audit_foundations.md) |
| 二、四阶系数和六阶余项 | 有理群积分、连通几何、动量比较与全阶主控 | 20 项有限重放通过，11 月原算法未算出完整六阶系数 | [Schur 证明](../legacy/note_20261119/source/schur.tex)；[六阶记录](../legacy/stage15/sixth/独立复核.md) |
| 极窄谱窗 | 系数、补空间余项、所有动量和体积移植的合成 | 端点与宽度算术可复算；谱含义依赖整条分析链 | [precision.tex](../legacy/note_20261119/source/precision.tex) |
| 同一真空的 GNS 谱底 | 局域动力学、谱流、谱测度与第一带识别 | 有证明稿；本轮未重做全部谱流常数和收敛模 | [infinite.tex](../legacy/note_20261119/source/infinite.tex) |
| 所有大体积的任意精度生成 | 公平枚举、有限阶系数和严格余项的终止论证 | 低阶见证已实跑；高阶矩阵及一般高阶试探能未展开 | [连通后端](../legacy/linked_supplement/README.md) |
| Lin 式真空矩接口 | 单方格精确恒等式与物理 Rayleigh 上界 | 短推导和代数检查完成；新增矩 SDP 未运行 | [上界推导](MOMENT_GAP_UPPER_BOUND.md) |

## 2. 全体积证书最关键的待审读输入

有限尾界和 Ky Fan 转换本身不提供新的物理 gap。对现有生成规则，关键输入可以集中表述为：对规则选择的有限阶 log 真空 $`F_M`$，在声明的全部体积、耦合与完整物理空间上证明

```math
G_L=J_{F_M}+c_M+R_M,\qquad
\|R_M\|\le\eta,\qquad
J_{F_M}\ge\tau(r)(I-P_{F_M}),
```

其中 $`\tau(r)\gt 0`$ 和允许的误差预算不随体积恶化。还须证明有限试探态在能量和真空投影距离上的估计，才能转为原两能级证书。note 提供了这组估计的解析推导；下一轮数学审读应逐条核对其中的范数、Gauss 收费、连续小根和完整补空间的逆，而不是增加同一预算的浮点测试次数。

极窄区间额外要求全动量的 Schur 排除及最低支识别。把有限体积结果传入 GNS 又要求同一真空状态、合法动力学和谱测度控制。谱流所需的有限体积隔离应在使用谱流之前独立建立。

## 3. 证据边界

- 二维矩阵有独立 Haar 重建和第二套不变配对基底；两套检查共用准确惯性消元例程，因此不称为完全独立的两套端到端软件。
- 三维两变量问题的“准确最优”只针对该受限对偶族；不是原巨大 SDP 的准确最优。
- 精确四阶系数与全阶余项常数是不同对象。11 月脚本保留 `full_sixth_coefficient: null`。后来用磁响应提取的[零动量标量能量表](../research/free-exploration/2026-12-26-boundary/pole/scalar.csv)另列，有限系数的一致性与[全阶尾和谱排序](../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)需要分别核查。
- 一阶电能有界及局部 trace-norm 收敛不保证高阶电矩收敛。尾矩、算符词定义域、二次型核心与图范数核心的论证分别保留在 [电矩补篇](../legacy/note_20261119/source/electric_moments.tex)。
- 有限体积统一 gap 的 GNS 传递可通过有界局部谱测度进行；直接无界词矩方案仍需要自己的核心完备性。
- 早期重叠块/条件谱与 T25–T38 的原始文件不在本次恢复的快照中。本发布只记录后文回顾，不把早期预算列为本轮重新审计完成的结果。

## 4. 原稿排版勘误

`legacy/note_20261119/source/certificates.tex` 的 `Taylorchoice` 式有两处字面 `qquad` 缺少反斜杠。原归档保持不动；重新编译编辑版时应改为 `\qquad`。这是排版勘误，不改变该式的指数或不等式。

本轮没有发现尾界、两分支和秩一对偶的方向性错误。未完成的是全套模型特有分析证明的从零独立审读，不能据此宣称某个具体解析命题已被反驳。
