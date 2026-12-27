# SU(2) 激发谱研究导读

[论文初稿](../paper/no-band-counting-2026-12-27/manuscript.pdf) · [首页](../README.md) · [按问题查证明](TOPIC_INDEX.md) · [证明状态](PROOF_STATUS.md) · [参数和原始数据](RESULTS.md) · [复现](../REPLAY.md)

**怎样知道一个比已测激发更低的态没有被漏掉？** 这是从早期两能级 Bootstrap 到现在虚时间研究的共同问题。在强耦合区，用一个方格激发真空，能找到能量接近 3 的试探态。要把这个能量当成谱底，还得排除探针没有覆盖的低能方向。体积增大时，这个排除过程付出的误差也必须受控。

目前，原三维均匀格在 $`0\le r\le 2/9`$ 已有与体积无关的全物理隙下界。在 $`r=1`$，已把完整问题分成**中性激发**和**单通量激发**两个问题，并给出能覆盖全部物理态的检验。两类激发都还缺一致正下界。下文的解析结论按仓库证明稿陈述，有限计算、统计观测与待证条件分别列出。

## 1　从一个方格到整个物理空间

固定格距，时间连续，空间取 $`L^3`$ 周期立方格，通常 $`L\ge6`$。每条边保留 $`L^2(SU(2))`$ 的全部自旋，每个顶点满足无外荷 Gauss 约束。取

```math
G_L=\frac{H_L}{\kappa}=h-rW,\qquad
h=\sum_e C_e,\quad C_e|_j=j(j+1),\qquad
W=\sum_p W_p,\quad W_p=\tfrac12\operatorname{Tr}U_p .
```

记 $`E_{0,L},E_{1,L}`$ 为 $`G_L`$ 的前两个物理能级，$`m_L=E_{1,L}-E_{0,L}`$。物理能量差为 $`\kappa m_L`$。这里 $`r`$ 是磁项与电项的相对强度，强耦合展开从 $`r=0`$ 出发。当前目标是在 $`r=1`$ 找到与体积无关的常数 $`m_*\gt0`$，使所有充分大的 $`L`$ 都满足 $`m_L\ge m_*`$。

在 $`r=0`$，常函数是真空。Gauss 约束不允许一根非平凡电通量线孤立地终止。最小闭圈是一个方格，四条边各带 $`j=1/2`$，成本为 $`4\times3/4=3`$。每个动量有三种方格朝向，这就是后来三支低能谱的起点。另有绕周期方向一周的线，最短长度为 $`L`$，单通量的自由能量为 $`3L/4`$。打开磁项后，真空和这些线都会混合进更多自旋网络，必须重新证明谱的排序。

## 2　怎样从真空信息走到激发能

**先看上界。** 在真实真空 $`\Omega`$ 中，用 $`(W_p-w)\Omega`$ 作试探态，记 $`w=\langle W_p\rangle`$、$`q_p=\langle W_p^2\rangle`$。由双对易子恒等式，在方差非零时有

```math
m_L\le
\frac{\langle [W_p,[G_L,W_p]]\rangle}{2(q_p-w^2)}
=\frac{1-q_p}{q_p-w^2}.
```

自由点 $`w=0,q_p=1/4`$ 恰给 3。相互作用时，右端是这个探针看得见的激发能的加权平均。扩大试探空间可以压低上界。[真空矩接口](MOMENT_GAP_UPPER_BOUND.md)还需要对原相互作用全格的矩和方差作独立认证。[单方格扩基](../research/free-exploration/2026-12-24-collected/fixed-support-polynomial/REPORT.github.md)已验证算法的作用。

有限时间矩有什么盲区？[转移谱反例](../research/free-exploration/2026-12-24-collected/transfer-contraction-regression/README.md)给出两种正测度，零至五阶矩完全相同。把 $`x=e^{-aE}`$ 当作转移本征值，一种最大只到 0.6，另一种在 0.9 还藏着 $`1/6000`$ 的权重。后一种的最低可见能量更低。这个简单例子解释了为何高精度矩数据仍需要补空间估计。

**下界从两份占据入手。** 在保留 $`2j_e\le N`$ 和全部交织子的物理窗口里，记压缩算符为 $`A`$，最低两级为 $`a_0,a_1`$。Ky Fan 原理给出

```math
a_0+a_1=\min_{0\preceq\gamma\preceq I,\ \operatorname{Tr}\gamma=2}
\operatorname{Tr}(A\gamma).
```

每个态最多占一份，所以第二份必须离开真空。若 $`A+zP_\phi\succeq yI`$，其中 $`z\ge0`$，$`P_\phi`$ 为秩一正交投影，则 $`\operatorname{Tr}(P_\phi\gamma)\le1`$，立刻得到 $`a_0+a_1\ge2y-z`$。

接着要[扣除高自旋尾和返回误差](CERTIFICATE_INTERFACE.md)。对低能投影整体作估计，并按真实能隙是否落在选定窗口内分别处理，才得到原空间的 $`s_L\le E_{0,L}+E_{1,L}`$。再取试探真空上界 $`U_L\ge E_{0,L}`$，就有

```math
\begin{aligned}
B_L&=s_L-2U_L\le m_L,\\ m_L-B_L&=(E_{0,L}+E_{1,L}-s_L)+2(U_L-E_{0,L}).
\end{aligned}
```

右边两项都非负。即使能量密度误差很小，乘上体积也可能盖过整个能隙。这是转向直接研究相对能量的原因。

[有限证书账本](../results/finite_certificates.md)有 16 项，12 项给出正下界。二维 $`L=2,N=1,r=1/200`$ 完整构造了 63 维物理矩阵，恢复电尾后 $`B_L\simeq1.49373869245`$，这里两边绕行使自由隙为 $`3/2`$。三维有 6 项受限对偶最优值和 9 项固定参数见证。三维 $`r=1/64`$ 的两项受限对偶未给出正值，第 3 节的解析下界却覆盖这个参数。这个对照把证书失效与物理失隙区分开了。

[11 月稿件](../paper/research-note-2026-11-19.pdf)还给出随体积调整窗口和精度的生成规则。例如 $`r=1/2500,L=69`$ 的计划电截止为 $`N=577770`$。程序核了系数与误差预算，该尺寸的完整矩阵并未展开。[证明依赖表](PROOF_STATUS.md)列出补空间可逆性和极限识别等解析输入。

## 3　强耦合区有两种不同的收获

### 定位最低激发

[局域奇矩法](../research/2026-12-25-local-gap.md)先用独立的谱切口证明每个动量在 $`(0,33/10)`$ 有三个态，再用三列修正探针和最高五阶的谱矩把三者夹进更窄的窗口。关键是前后两个“三”匹配。只有探针的负方向数，还可能漏掉与三列都正交的低态。对 $`L\ge6`$ 和周期真空局域极限，得到

```math
\left|m^2-\left(9-\frac{71}{70}r^2\right)\right|
\le2570r^4,\qquad 0\le r\le3/40 .
```

同一轮的三阶消元还给出不依赖态数的 $`m\ge2.9874719507`$，范围是 $`0\le r\le1/16`$。修订保留了返回低壳的残差，原值 2.9950262844 已撤回，见[审查记录 R12](../research/2026-12-25-local-gap.md)。

[磁响应与三支谱](../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)进一步从三个基本面方向构造不变子空间，估计高壳返回并排除补空间中的谱。对 $`L\ge8`$，不同主张有不同的覆盖范围。

| 耦合范围 | 解析结论 |
| --- | --- |
| $`0\le r\le0.15`$ | $`(0,3.04]`$ 内恰有三支动量谱，全部落在 $`3\pm0.025(r/0.15)^2`$ 内 |
| $`0\lt r\le0.1226`$ | 相应无限体积低带纯绝对连续 |
| $`0\lt r\le0.1017`$ | 有限格最低点是零动量立方标量，极限谱底由此支给出 |

例如 $`r=0.1017`$ 时，[有理余项包围](../research/free-exploration/2026-12-26-boundary/pole/refined.txt)给出 $`2.9982171035392855\le m_L\le2.9982454282774032`$。无限格点的动量极小值给出谱底，单个动量点未必有可归一化的本征态。

[零动量标量能量表](../research/free-exploration/2026-12-26-boundary/pole/scalar.csv)已经算到十二阶。前两项为 $`3-(71/420)r^2`$，平方后正好给出上面奇矩法的二阶系数。十二阶截断代入 $`r=1`$ 得约 2.69645，那里尚缺余项控制和最低支排序。[旧稿的六阶余项常数](../legacy/stage15/sixth/独立复核.md)、[真空压力的十四阶系数](../research/free-exploration/2026-12-26-boundary/bulk/FOURTEEN.md)和激发能系数各有用途，不能混用。

### 排除任何过低的态

若只求正下界，可以绕过低带计数。写真空为 $`\Omega\propto e^F`$，取 $`F`$ 的 Haar 平均为零。记 $`\Pi`$ 去掉 Haar 常数，定义 $`2\Gamma(F,u)=(hF)u+Fhu-h(Fu)`$。任意满足 $`G_L\psi=(E_{0,L}+\lambda)\psi`$、$`\lambda\gt0`$ 的物理本征函数都给出非零 $`u=\Pi(\psi/\Omega)`$，满足

```math
(h-\lambda)u=2\Pi\Gamma(F,u).
```

这是把真空能精确消去后的方程。用[自旋网络的顶点范数](../research/free-exploration/2026-12-26-gap/DRIFT.md)度量各个自旋块，用 $`q(F)`$ 表示按边归一的加权范数。若 $`q(F)\le b\lt1/2`$，右端范数至多 $`2b\lVert hu\rVert_v`$。左端的每个非常数物理标记电能至少为 3。对 $`0\lt\lambda\lt3`$ 便有

```math
(1-\lambda/3)\lVert hu\rVert_v
\le\lVert(h-\lambda)u\rVert_v
\le2b\lVert hu\rVert_v .
```

所以 $`m_L\ge3(1-2b)`$。只有真空使用了平移平均，激发可以集中在任意位置。通过[六阶连通簇及高阶尾的统一估计](../research/free-exploration/2026-12-26-gap/full.txt)，得到以下区间，每一列从零开始，对 $`L\ge6`$ 和周期真空任一局域极限的物理 GNS 表示都成立。

| $`r`$ 的上端点 | 0.20 | 0.21 | 0.22 | $`2/9`$ |
| --- | ---: | ---: | ---: | ---: |
| $`b`$ | 0.370 | 0.406 | 0.460 | 0.491 |
| 隙下界 | 0.780 | 0.564 | 0.240 | 0.054 |

最后一列就是 $`3(1-2\times0.491)=0.054`$。[用全表有理数求余项的小根](../research/free-exploration/2026-12-27-independent/CERTIFICATE.md)后，最后一列可提高到 $`0.056678325232`$。下界变小说明估计余量变小。不能从这张表断言真实能隙正在关闭。

**为什么转向虚时间？** 六阶估计在 0.223 未通过，增加阶数或许能改善这一点。更深的限制来自[精确真空方程反推的必要条件](../research/free-exploration/2026-12-26-gap/DRIFT.md)。沿用这个范数，$`q(F)\lt1/2`$ 必须有 $`r\lt4071/12544\lt13/40`$。即使高阶项全部已知，这条充分条件也到不了 $`r=1`$。

## 4　用虚时间读出全谱，先解决漏态问题

记 $`K=G_L-E_{0,L}`$。对中心化物理向量 $`v\perp\Omega`$，虚时间关联为

```math
\langle v,e^{-tK}v\rangle
=\sum_{j\ge1}|\langle\psi_j,v\rangle|^2e^{-t(E_{j,L}-E_{0,L})}.
```

长时间留下有非零权重的最低能级。于是要做两件事。第一，保证最慢的物理态一定出现在所选关联中。第二，证明这些关联的衰减率不会随体积趋于零。

在周期格上，可以把穿过一个完整截面的法向链路同时乘以 $`-I`$。每个磁面有零条或两条边反号，电能也保持不变，故操作与 Hamiltonian 对易。在每个方向用 0 表示偶、1 表示奇，三个方向共给出八个中心通量扇区。移动截面只差顶点规范变换。这种非零中心通量也满足无外荷 Gauss 约束，和[四静态外荷](../research/free-exploration/2026-12-24-collected/four-static-sources/README.md)分属不同的问题。

[通量排序](../research/free-exploration/2026-12-26-boundary/flux/README.md)用反射切口上的正核证明，对 $`r\gt0`$，沿第一轴为奇的最低态唯一，并且与直绕行线半迹作用于真空所得向量严格重叠。这条线在另外两轴为偶，因此最低态属于 $`100`$。结合立方对称性，所有扇区的比较化为

```math
\boxed{m_L=\min\{\delta_L,\lambda_L\}},\qquad
\delta_L=m_{0,L},\qquad \lambda_L=m_{100,L}.
```

* **中性去真空谱底 $`\delta_L`$** 从一条沿 $`x,y,z`$ 各走一步的开放线读取。保留完整群矩阵在任意固定正时长内的历史，对整窗共用同一组端点规范转动。用[中心化指数核](../research/free-exploration/2026-12-26-boundary/probe/README.md)把所有阶、所有时刻的张量测试以正权相加，记结果为 $`C_L(t)`$。稠密性来自这些历史测试的整体，单时刻开放线做端点平均会消失。
* **单通量能量 $`\lambda_L`$** 只需一条固定直绕行线的半迹 $`P`$。其真空均值为零，记 $`Q_L(t)=\langle P\Omega,e^{-tK}P\Omega\rangle`$。

两者的谱权非负，最低项均非零。在每个固定体积先取长时间极限，

```math
m_L=-\lim_{t\to\infty}\frac1t\log\big(C_L(t)+Q_L(t)\big).
```

因此只要对所有充分大 $`L`$ 证明 $`C_L(t)+Q_L(t)\le D_L e^{-at}`$，其中 $`a\gt0`$ 与体积无关，就得到目标。前因子 $`D_L`$ 可以依赖体积。[一个警示](../research/free-exploration/2026-12-26-boundary/holonomy/WINDING.md)是 $`r=1,L\ge58`$ 时，未归一化直线态上的最低谱权虽严格为正，却至多为 $`e^{-3L/200000}`$。这解释了为什么有限时间拟合容易漏掉最低能级。

## 5　均匀 $`r=1`$ 模型的跨界关联要控制到什么程度

**已知底线。** [热平均比较](../research/free-exploration/2026-12-26-boundary/rotor/README.md)在原均匀 $`r=1,L\ge6`$ 给出

```math
2.204\,m_L e^{4.408m_L}\ge e^{-1.364L^3},\qquad
2.126\,\lambda_L e^{4.252\lambda_L}\ge e^{-1.098L^2}.
```

第一式覆盖所有物理态，第二式用单通量的整层反号对称性把成本降到面积阶。两式给出的下界都随体积趋零。[任意正耦合的有限格版本](../research/free-exploration/2026-12-26-boundary/rotor/VOLUME.md)也有这个限制。要消掉体积损失，有两条可选路线。

### 路线一　同时控制全部扇区

[时空盒判据](../research/free-exploration/2026-12-26-gap/TIME.md)把连续路径拆为时间片上的群元和片间的 Brownian 桥。每个跨界方格的磁权都保留在条件测度中。对边长为 $`n`$ 的四维盒 $`B`$ 固定外部变量，设 $`E_i`$ 是给定其余变量后对第 $`i`$ 个变量的条件平均，要求

```math
\sum_{i\in B}\lVert f-E_i f\rVert_2^2\ge g_n\operatorname{Var}(f).
```

若同一个 $`g_n`$ 对几乎所有外部、所有平方可积函数成立，且超过由重叠计数给出的阈值 $`d_n`$，就能拼成全格收缩。以时间片宽 $`\tau`$、$`n=160`$ 为例，$`d_n=509843/1024000`$。当 $`L\ge2n+1`$ 时，结论为

```math
m_L\ge \frac{1}{78\tau}\log\!\left(1+\frac{g_n-d_n}{38^2}\right).
```

这是充分条件。外部会改变条件分布，周期小盒的能隙不能直接充当 $`g_n`$。

另一个[等价检验](../research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md)就在真实平稳真空中进行。按证明指定的稀疏网格和有限字母表记录两个长度 $`R\asymp\log L`$、间隔 $`2R`$ 的窗口。设 $`\rho_L`$ 是两份记录的**所有非线性函数**间的最大相关。若能证明 $`\rho_L\le L^{-c}`$，其中 $`c\gt0`$ 固定，则

```math
e^{-m_L R}\le \frac1{100L}+\rho_L^{1/4}
```

给出一致正隙。反向也成立。[保留末端预测的范数](../research/free-exploration/2026-12-27-independent/OBSERVATION.md)可把四次根换为三次根。字母表有限，记录的总长度却随格子增长，这正是与固定几阶时间矩的区别。

### 路线二　分别利用两个扇区的对称性

**中性扇区。** [异常磁面筛查](../research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)对两个窗口各做规范与中心平均，在中间时段去掉文中指定的大块近中心磁面事件。大小阈值取足够大的常数乘 $`\log L`$，删除造成的算子误差可小于任意预先指定的体积负幂。这里保留原来的概率权重，不对剩余历史重新归一化。按原词频标准化，在联合矩阵两侧投影掉常数，记所得范数为 $`r_L^{\rm keep}`$。同文式 (18)–(20) 给出

```math
\inf_{L\ge6}\delta_L\gt 0
\quad\Longleftrightarrow\quad
\exists\alpha\gt 0,\quad r_L^{\rm keep}\le L^{-\alpha}\quad (L\ge L_0).
```

为什么幂衰减就够了？令 $`z=e^{-R\delta_L}`$。两窗比较给出 $`z\le(100L)^{-1}+(r_L^{\rm keep}+\varepsilon_L)^{1/4}`$，其中 $`\varepsilon_L`$ 是删除误差。只要右端按负幂下降，取对数再除以 $`R\asymp\log L`$ 就留下正常数。现在缺的是对剩余历史的估计，特别是许多局部读数联合起来携带的中性信息。

**单通量扇区。** 取一整层法向链路和相邻两张切向平面。把块外影响写成逐边满足 $`|b_e(t)|\le1`$ 的连续线性场 $`b`$，保留块内全部磁面，先积分内部历史。记传播核为 $`K_b^T(x,y)`$，$`S`$ 只把末端全部法向链路反号。[局部核比](../research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)定义为

```math
R_L(T)=\sup_{b,x,y}
\frac{|K_b^T(x,y)-K_b^T(x,Sy)|}{K_b^T(x,y)+K_b^T(x,Sy)} .
```

单通量态在每一层分别为奇。每隔三层取一个块，没有磁面同时连接两个所选块。固定其余历史后，各块的奇核绝对值至多为偶核的 $`R_L(T)`$ 倍。对两个端点的波函数取绝对值后，偶核可换回原核，剩下的矩阵元由真空能控制。因此

```math
e^{-T\lambda_L}\le R_L(T)^{\lfloor L/3\rfloor},\qquad
\lambda_L\ge \frac{\lfloor L/3\rfloor}{T}\log\frac1{R_L(T)} .
```

这一步说明为什么允许传播时间随 $`L`$ 线性增长。若能取统一的 $`c\gt 0`$ 和 $`0\lt \epsilon\lt 1`$ 使 $`R_L(cL)\le1-\epsilon`$，就有 $`\lambda_L\ge\log(1/(1-\epsilon))/(4c)`$，因为 $`L\ge6`$ 时 $`\lfloor L/3\rfloor\ge L/4`$。目前只能保证固定格上核比小于一，缺少统一余量。

**若最坏外场太苛刻，可以改看路径的实际权重。** [虚时间耗散](../research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)在两端自由的开时间测度中，给定切向历史，比较同一法向初态与其反号传播到 $`s`$ 的两份条件密度 $`p_s^\pm`$。两者都保留从 $`s`$ 到自由末端的未来权重。令 $`\nu_s=(p_s^++p_s^-)/2`$，$`u_s=(p_s^+-p_s^-)/(p_s^++p_s^-)`$，则 $`v_s=\nu_s(u_s^2)`$ 衡量初端符号还剩多少信息。取

```math
I_s=\frac{\nu_s(|\nabla u_s|^2)}{4v_s(1-v_s)},\qquad
\frac{d}{ds}\log\frac{v_s}{1-v_s}=-2I_s
\quad(0\lt v_s\lt 1).
```

把各层从 4 到 $`T`$ 的耗散积分相加得到 $`A_T`$。当 $`T`$ 为边数 $`3L^3`$ 的充分大常数倍时，只要对固定 $`a,b\gt 0`$ 有 $`\Pr_{\rm op}(A_T\le aT)\le e^{-bT}`$，便能压过初端的体积代价。证明用到 $`\mathbb E_{\rm op}e^{-A_T}`$，所以关键是耗散过小的概率，单看平均耗散会遗漏这些路径。两种单通量方案都无需先知道中性隙。

## 6　已有跨界结果排除了哪些困难

把结论按“允许改变哪些输入”排列，就能看出还缺哪一步。

| 已控制的对象 | 已有结果 | 向均匀全谱推广时还缺什么 |
| --- | --- | --- |
| [只开一层穿界磁面](../research/free-exploration/2026-12-26-boundary/curtain/INVARIANT.md) | 穿界强度至多 1，物理隙至少 0.85，截面面积任意 | 平行面和相邻层会共享链路 |
| [多对平面及所有余面](../research/free-exploration/2026-12-26-boundary/stack/README.md) | 配对间穿界强度至多 1，其余面至多 0.001 时下界 0.22 | 要把余面强度也推到 1 |
| [互不共边的双面块](../research/free-exploration/2026-12-26-gap/TILES.md) | 每块内可取任意大的相同耦合，余面至多 $`1/9600`$ 时下界 $`17/80`$ | 块间强度受限 |
| [原格单面](../research/free-exploration/2026-12-26-boundary/neutral/README.md)与[带荷路径](../research/free-exploration/2026-12-26-boundary/gauge/README.md) | 单时刻方格半迹对其余边历史的最大相关至多 0.83507185，去掉顶点单态的路径观测对不交边历史至多 $`384/385`$ | 多时刻中性闭圈的非线性组合仍未覆盖 |
| [原格电通量](../research/free-exploration/2026-12-26-boundary/electric/PATHS.md) | 在能量至多 $`L/100`$ 的谱窗里，指定方向存在长度至多 $`1.025L`$ 的半整数自旋绕行的概率至多 $`L^2e^{-0.0038L}`$ | 弯折很多的长绕行仍可能携带通量 |

最后两行取原均匀 $`r=1`$。单个方向受控时，许多方向联合起来仍可能保留一个慢信号。[逐邻居取最坏边界再相加](../research/free-exploration/2026-12-26-boundary/stars/README.md)和[把共同端点当成内部连通](../research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)分别会损失方向信息和连通来源。

还有一条重要的反例。对允许振幅集中的辅助时空协变梯度，$`T=L`$ 时[最低商](../research/free-exploration/2026-12-26-boundary/signs/TAIL.md)以高概率为 $`(\log L)^{-2/5}`$ 量级，同时[局部逆核的条件矩](../research/free-exploration/2026-12-26-boundary/signs/GREEN.md)仍指数衰减。即使选出辅助算符有正下界的外场，[真实球面条件层也可能磁化](../research/free-exploration/2026-12-26-boundary/signs/MASS.md)。因此用辅助场推断物理关联时必须保留单位长度约束，并控制这类外场在实际路径律中的权重。

## 7　数值记录怎样帮助选择下一步

两批正式记录都用连续虚时间、两端自由的有限窗。行数包含共享外层样本的不同层、窗口或更新深度。

* [接触图](../research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)有 10 条链、160128 行。取 $`L=10,T=8`$、接触强度 $`1+W_p`$、硬标记和半窗长 1。去掉公共端点时，内部全连通为 169/1344，接回后为 1288/1344。换成半窗长 4，内部已达 1227/1344。前者主要受端点影响，后者显示图本身就很难分割。
* [双副本](../research/free-exploration/2026-12-26-boundary/replica/README.md)有 18 条链、168000 行。两份法向层从共同初值出发，在同一切向历史下独立更新。在 $`L=6,T=8`$、同为 32 轮更新时，两条 8 粒子链的每站重合为 $`0.020252\pm0.000941`$、$`0.020333\pm0.000861`$，一条 16 粒子链为 $`0.000052\pm0.000752`$。这里的误差是分块标准误。各链的随机流、样本数及保留间隔不同，无法据此给出收敛误差界。

[独立汇总](../research/free-exploration/2026-12-26-boundary/replica/row_audit.txt)核对了 1090 组均值与标准误。固定接触表下，[`oddNear` 的正部期望与 `oddFar` 的二阶矩发散](../research/free-exploration/2026-12-26-boundary/replica/KERNEL.md)，这两列保留在原始记录中，从对应的统计汇总中排除。共同初值的记忆对算法深度敏感。要检验第 5 节的耗散判据，需要改成比较**两个相反初端在物理虚时间中的传播**。增加算法更新轮数无法代替延长虚时间。

## 8　怎样判断下一步真正推进了目标

| 路线 | 需要证明的量 | 成功后得到什么 |
| --- | --- | --- |
| 直接控制全谱 | [盒内方差常数超过阈值](../research/free-exploration/2026-12-26-gap/TIME.md)，或[两窗最大相关按幂衰减](../research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md) | 完整物理隙的一致正下界 |
| 分扇区控制中性激发 | [中性记录矩阵范数按幂衰减](../research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)，或同文第 7 节的逐尺度预测系数可求和 | $`\inf_L\delta_L\gt 0`$ |
| 分扇区控制单通量 | [局部核比有统一余量](../research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)，或[累计耗散过小的概率指数下降](../research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md) | $`\inf_L\lambda_L\gt 0`$ |

第一行单独足够。走分扇区路线则要同时完成后两行。当前最直接的单通量问题是两张切向平面在时间内部共同波动后，能否对所有允许的边界场抹掉固定比例的初端符号信息。另一个独立的中性问题是筛除大块异常磁面后，普通历史上是否还会形成跨窗的集体信号。

**最后区分两次极限。** 固定格距先送 $`L\to\infty`$。一致下界可以通过中心化局域谱测度传给周期真空局域极限的物理 GNS 生成元，也就是在该极限真空上用局域规范不变算符构造的 Hilbert 空间中的时间演化生成元。要确定谱底的具体值，还要在极限中给出靠近它的非零谱权或试探态，见[极限传递](../research/2026-12-25-local-gap.md)与[低带识别](../research/free-exploration/2026-12-26-boundary/pole/BAND.md)。连续极限另需沿格距变化控制耦合、物理能量单位和极限理论。即便完成固定 $`r=1`$，也只完成了固定格距问题的一步。

[按问题查原始推导和数据](TOPIC_INDEX.md) · [下一步研究计划](../RESEARCH_PLAN.md) · [失败与修订记录](../HISTORY.md)
