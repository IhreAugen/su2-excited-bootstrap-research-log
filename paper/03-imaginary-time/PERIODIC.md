# 第三篇　从两个周期盒的物理热迹到无限格点谱隙

[三篇分工](../README.md) · [有限读数与反例](README.md) · [四向递推的整数核验](four_axes.py) · [模型输入及证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/sixth/README.md)

## 1　问题和结果

在三维周期格上取每条正向链路一个 SU(2) 群元，反向取逆。令
```math
G=H/\kappa=h-rW,\qquad
h=-\tfrac14\sum_e\Delta_{S^3,e},\qquad
W=\tfrac12\sum_p\operatorname{Tr}U_p.
```
空间格距固定，时间连续，$`r\ge0`$。每个顶点施加 Gauss 约束，保留全部中心通量。空间盒 $`X`$ 的负真空能记为 $`B_X=-\min G_X`$，物理热迹和其对数记为 $`Z_X(T),F_X(T)`$。$`m_L`$ 是边长 $`L`$ 的立方体上最低物理激发与真空的能量差。短边长为 2 时，同一对顶点之间两条正向边是两个变量。

虚时间的衰减必须照顾到探针可能漏掉的态。这里把求和对象换成完整的物理迹。用空间上的一次伸长把短盒与立方盒比较，再把三个空间方向和一个时间方向轮流加倍。这样可以留在周期几何上，避免估计打开边界后会出现哪些低能态。

**定理 1（一个可手核的传播条件）。** 取 $`A=(2,3,3), B=(3,3,3)`$。若某个 $`T\gt0`$ 满足
```math
\delta(T)=\tfrac32 F_A(T)-T B_B\le\frac9{2000},
\tag{1}
```
则 $`\inf_{L\ge3}m_L\ge(\log5)/(8T)`$。证明只用正传递核和三条空间轴的等价性。第 3 节给出全部舍入所需的整数。

**定理 2（原模型的计算辅助结果）。** 对整个 $`0\le r\le0.576`$，所有 $`L\ge3`$ 有 $`m_L\ge3/2480`$。对 $`0\le r\le0.575`$ 有 $`m_L\ge1/123`$，对 $`0\le r\le1/2`$ 有 $`m_L\ge5/27`$。在最宽区间中，周期真空在每个固定区域指数收敛到局域正规纯态，物理 GNS 谱保留同一隙。这里采用第 4 节的双时间推导和[有限有理证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/sixth/table.csv)。

**[定理 3（更新的模型输入）](ENERGY.md)。** 采用下文的同一递推，最短周期的压力比较和分层热尾可将定理 1 的适用范围推至 $`0\le r\le0.62`$。双时间版本给出 $`0\le r\le0.66069`$ 时 $`m_L\ge5/4026`$，适用于 $`L\ge3`$ 及无限体积物理 GNS 谱。

**[定理 4（半周期平移）](HALF.md)。** 空间伸长时沿接缝平移半个时间周期，用次权重的奇偶限制改进双时间递推。由此 $`L\ge3,\ 0\le r\le0.69154`$ 时 $`m_L\ge2/1765`$。无限体积物理 GNS 谱隙同样适用。

第 5 节保留初始证书，说明前两个定理之间的数值差别。特别是，定理 1 已覆盖到 $`r=0.55`$，无需读取双时间路径表。两种途径都还没有在 $`r=1`$ 验证所需的短盒输入。

## 2　四个方向上的非负权重

时间方向的正性来自 $`e^{-TG}`$。对空间方向，先用时间步长 $`\tau=T/M`$，在每个接合处插入顶点 Haar 投影。每条时间边带一份群积分。沿一条空间轴切层，层变量 $`a`$ 包括横向空间边和时间边。若层内权为 $`w(a)`$，相邻层间的核为
```math
K(a,b)=\sqrt{w(a)w(b)}
\int\prod_{e=(v,v')} k_e\!\left(a_e(g_v b_e g_{v'}^{-1})^{-1}\right)\,dg .
```
沿时间边，$`k_e`$ 是电热核，沿横向空间边则为 $`\exp(\tau r\operatorname{Tr}U/2)`$。两者的特征标系数都非负，后者可展开为基本表示的张量幂。每组表示矩阵元给出一个 Gram 核，顶点平均插入正交投影，故 $`K\ge0`$。固定切分下核有界且 Hilbert–Schmidt，沿该轴长度 $`l\ge2`$ 的迹为 $`\operatorname{Tr}K^l`$。$`K`$ 与 $`l`$ 无关。连续时间极限可把所有顶点变换合并到一个接合处，对自由热桥上连续有界磁势的 Riemann 和用支配收敛。详见[核的构造](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/PURITY.md)。

记时空盒为 $`U`$，$`|U|`$ 为时间长度乘空间顶点数，$`F(U)=\log Z(U)`$，$`f=F/|U|`$。只沿一轴伸长 $`p`$ 倍得到 $`V`$。设伸长前该方向的幂迹归一化权重为 $`\pi_i`$。于是
```math
D(U,V)=|V|(f(U)-f(V))=pF(U)-F(V)=-\log\sum_i\pi_i^p\ge0 .
\tag{2}
```
伸长后权重与 $`\pi_i^p`$ 成正比。空间中的比较先在同一切分下使用，最后对标量取极限即可。对多轴逐步增加，仍用 (2) 中的密度差定义 $`D`$。若 $`U\le V\le W'`$，则
```math
D(U,W')=\frac{|W'|}{|V|}D(U,V)+D(V,W').
\tag{3}
```

## 3　定理 1 的证明

从 $`U_0=(T,3,3,3)`$ 出发，每次按时间、第一轴、第二轴、第三轴的循环次序加倍一个方向，得到 $`U_1,U_2,\ldots`$。令
```math
d_i=D(U_i,U_{i+1}),\qquad
S_i=D(U_i,U_{i+4})=8d_i+4d_{i+1}+2d_{i+2}+d_{i+3}.
```

**前三次空间加倍。** 由 (2)，$`0\le F_B(T)-TB_B\le\delta(T)`$，故 $`d_0\le2\delta(T)`$。在时间 $`2T`$ 上，先把即将加倍的轴从 2 伸至 3，称这一步的缺陷为 $`C`$。第一次
```math
C_1=\tfrac32 F_A(2T)-F_B(2T)\le2\delta(T).
```
对第二次及第三次，转动前驱盒，使其短边对准待伸长方向。已变长的一个横向长度在前驱也变长，$`f`$ 的单调性给 $`C_{i+1}\le2C_i+d_i`$。具体说，前驱的 $`F`$ 至多乘 2，末端的 $`F`$ 恰好乘 2 再减 $`d_i`$。

若 $`C\le c\lt1/4`$，伸长前的最大权重满足 $`\pi_0\ge e^{-2c}\gt1/2`$，因为 $`\sum\pi_i^{3/2}\le\sqrt{\pi_0}`$。取 $`0\lt a\lt1/2`$ 使
```math
(1-a)^{3/2}+a^{3/2}\lt1-c .
```
把次权重全部并到一起，只会增大幂和。由 $`1-c\le e^{-C}`$ 和单调性，得 $`1-\pi_0\le a`$。从 3 加倍至 6 的缺陷至多为
```math
-2\log\frac{\pi_0^{3/2}}{\sum_i\pi_i^{3/2}}
\le 2\left(\frac{a}{1-a}\right)^{3/2}.
```
下表所有整数以百万分之一为单位。判断第一式可直接令 $`b=(1-c)^2-(1-a)^3-a^3`$，检验 $`b\gt0,\ b^2\gt4a^3(1-a)^3`$。每个比较均留严格余量，故可用于足够细的时间切分。

| $`i`$ | $`c`$ 上界 | $`a`$ | $`d_i`$ 上界 |
| ---: | ---: | ---: | ---: |
| 1 | 9000 | 6348 | 1022 |
| 2 | 19022 | 13812 | 3315 |
| 3 | 41359 | 31561 | 11767 |

**后续的加倍。** 对任一方向，若第一次加倍缺陷为 $`d`$，令 $`P=\sum\pi_i^2=e^{-d}`$。第二次的纯度损失至多为
```math
\frac{2\sum_{i\lt j}\pi_i^2\pi_j^2}{P^2}
\le\frac{(1-P)^2}{2P^2}.
```
把下一个要加倍的方向排到此前四步的最后，终点仍为 $`U_{i+4}=2U_i`$，最后一步缺陷不超过 $`S_i`$。用 $`e^s-1\le s/(1-s)`$ 和 $`-\log(1-x)\le x/(1-x)`$ 得
```math
d_{i+4}\le\Psi(S_i),\qquad
\Psi(s)=\frac{s^2}{2(1-s)^2-s^2}\quad(0\le s\le1/4).
\tag{4}
```
从 $`10^6(d_0,d_1,d_2,d_3)\le(9000,1022,3315,11767)`$ 开始，用 (4) 每次对 $`d`$ 向上舍入到百万分之一，得到 $`10^6 S_i`$ 的上界。所有整数均可用[独立脚本](four_axes.py)重算，[明细](four_axes.txt)包括每一步新产生的 $`d`$。

| $`j`$ | $`i=4j`$ | $`4j+1`$ | $`4j+2`$ | $`4j+3`$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 94485 | 50444 | 85950 | 123301 |
| 1 | 68319 | 51750 | 82368 | 97725 |
| 2 | 41527 | 40858 | 58753 | 54738 |
| 3 | 16740 | 18585 | 22806 | 14653 |

取 $`M_j=\max_{0\le a\le3}S_{4j+a}`$。当 $`M_j\le1/32`$ 时，新的首窗费用至多 $`15\Psi(M_j)\le8M_j^2\le M_j`$。逐次右移仍用同一个上界，因此 $`M_{j+1}\le8M_j^2`$。表末行给 $`8M_3\lt1/5`$。

**夹住全部周期。** 取 $`3\cdot2^j\le L\le 3\cdot2^{j+1}`$。在边长 $`L`$ 的立方体将时间 $`2^jT`$ 加倍，两端同时夹在 $`U_{4j}`$ 和 $`U_{4j+4}`$ 之间。密度单调和体积比给出时间缺陷至多 $`S_{4j}`$。最大物理热权重至少为纯度，故
```math
e^{-2^jTm_L}\le e^{S_{4j}}-1.
```
$`j\lt3`$ 时右端不超过 $`S_{4j}/(1-S_{4j})\lt1/5`$。$`j\ge3`$ 时它至多为 $`2M_j\le(1/5)^{2^{j-3}}`$。两段合并即得定理 1。

## 4　分开控制真空能差和激发热迹

定理 1 的第一步把 $`F_B(T)-TB_B`$ 和空间缺陷合并到同一个预算中。时间变长时，前者衰减，后者可能因体积间的真空能差而增长。要提高允许的初始费用，可以把它们分开。

从 $`B`$ 出发，按表中指定的边长依次伸长各向。令 $`X_k`$ 为第 $`k`$ 个空间盒，$`q=|X_{k+1}|/|X_k|`$ 为这一步的空间体积比，记
```math
E_k=T B_{X_k},\qquad H_k(t)=F_{X_k}(tT)-tE_k,\qquad
K(t)=qF_{X_k}(tT)-F_{X_{k+1}}(tT).
```
由 (2) 及其长时间极限，$`K(t)\ge0,\ \Delta=qE_k-E_{k+1}\ge0`$。恒等式
```math
H_{k+1}(t)=qH_k(t)+t\Delta-K(t)
\tag{5}
```
表明只掌握 $`K(t)`$ 的上界时还少一项新盒激发热迹的估计。

取 $`1\le u\lt t,\ \lambda=t/u`$，写 $`\ell(a)=\log(1+e^{-a}),\ D_\lambda(a)=\lambda\ell(a)-\ell(\lambda a)`$。在 $`uT`$ 把新盒热权重归一化。若已知 $`H_k(u)\le U,\ K(t)\le C`$，则
```math
\lambda F_{X_{k+1}}(uT)-F_{X_{k+1}}(tT)
\le\lambda q U+C .
```
只需展开并丢掉 $`-\lambda K(u)-qH_k(t)`$。若右端小于 $`D_\lambda(z)`$，$`z\gt0`$，则新盒的最大权重超过 $`1/2`$，因为 $`D_\lambda(z)\lt(\lambda-1)\log2`$。再把全部次权重合并到一项，得最大权重至少为 $`(1+e^{-z})^{-1}`$。各激发的相对权重从 $`uT`$ 到 $`tT`$ 取 $`\lambda`$ 次幂，故其和至多为 $`e^{-\lambda z}`$。于是
```math
H_{k+1}(t)\le\ell(\lambda z),\qquad
\Delta\le\frac{C+\ell(\lambda z)}{t}.
\tag{6}
```
这一过程没有把待证的真空能差用作前提。此后可将 (6) 代回 (5)，在任一时刻得到激发上界。

空间上，若沿同一方向先伸长 $`p`$ 倍，缺陷小于 $`D_p(w)`$，则再伸长 $`q`$ 倍的缺陷至多为 $`D_q(pw)`$。此处需要同时约束两次幂的[两点极值引理](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/ratios/STRETCH.md)，单独合并次权重不足以推出第二次伸长的上界。其输入由此前空间步的缺陷、(5) 与 (6) 累计，初始前驱只用 $`A`$ 的旋转与 (1) 左端的已知上界。具体选择和每个依赖关系见[空间比较式 (6) 至 (8)](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/separate/PROOF.md)。

在 $`0.576`$ 一行，路径允许初始费用 $`0.00878`$。先在每轮起止立方体之间用热迹密度和真空能密度的单调性逐个夹住 $`3\le L\lt1992`$，再在边长 1992 处转入加倍。终段开始的时间为 $`891.87955\,T`$。第一个四步窗口上界 $`w_0`$ 满足
```math
w_0\lt1/512,\qquad 72w_0\lt\exp(-0.03\cdot891.87955).
```
由 (3)、(4)，头三次右移每次至多乘 $`2+1/60`$，故头四窗均不超过 $`9w_0`$。此后同第 3 节。全体积得到 $`Tm_L\ge0.03`$。有限段用[有理包围](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/separate/prove.py)和[球算术的概率积](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/separate/products.py)分别验证，原始[路径表](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/separate/paths.json)就是所需计算证书的一部分。

## 5　两个小盒怎样提供模型输入

写 $`\psi_i`$ 为逐阶真空列，$`\psi_0=1`$，其余垂直常数。大盒只用七阶列的变分下界 $`B_B\ge c`$。短盒需要相反方向的估计 $`B_A\le b`$ 和完整热迹。后两项都要处理所有更高的表示。

* 在短盒中性非常数空间 $`Q`$，由相邻链路自旋标签块的角动量合成与高能星形分解，给出 $`D=h^{-1/2}Q(G_A+b)Qh^{-1/2}\in[t_0 I,M I]`$。同一[块比较](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/recouple/README.md)对各中心通量还给出带重数的[热尾](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/recouple/HEAT.md)。$`t_0`$ 是动能斜率。
* 令 $`v`$ 是第零列系数为 1 的六阶试探态，$`q=h^{-1/2}Q(G_A+b)v`$。完成平方后，只需 $`\langle v,(G_A+b)v\rangle\ge\langle q,D^{-1}q\rangle`$。用 $`1/x`$ 在 $`[t_0,M]`$ 的弦上估，并用另一个显式向量估计正的改进项。此时只需[分层逆动能矩](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/pairing/TWELFTH.md)、[真空能至十五阶](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/longer/README.md)和第七列范数的单侧估计。由于 $`\psi_7`$ 上每条边至多 7 个基本表示槽、全格至多 28 个，$`h\le63`$，故 $`\|\psi_7\|^2\ge\langle\psi_7,h\psi_7\rangle/63`$。该项只以正号进入改进项。
* [六个有理多项式](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/sixth/README.md)保证 $`0\le r\le R`$ 上有 $`3b/2-c\le\epsilon`$ 及所需的正性。由 $`Z_A(T)\le e^{Tb}(1+u)`$ 得 $`\delta(T)\le T\epsilon+3u/2`$。使用的有限列只产生试探态与可检验的矩阵元，未假设一个有限能带穷尽全部低态。

| $`R`$ | $`T`$ | $`\delta`$ 上界 | 短证明给出的隙 | 双时间给出的隙 |
| ---: | ---: | ---: | ---: | ---: |
| 0.50 | 13.5 | 0.001908391025 | $`(\log5)/108`$ | $`5/27`$ |
| 0.55 | 19 | 0.004457194798 | $`(\log5)/152`$ | $`29/380`$ |
| 0.57 | 22.8 | 0.007473449486 | 超过门槛 | $`7/285`$ |
| 0.575 | 24.6 | 0.008492425558 | 超过门槛 | $`1/123`$ |
| 0.576 | 24.8 | 0.008767225943 | 超过门槛 | $`3/2480`$ |

定理 2 的有限体积部分由此成立。

## 6　从周期盒到同一无限体积态

上面的递推也控制局部算符单位球上的误差。在空间方向固定两张相距 $`d`$ 层的切面，取任意有界算符 $`O`$ 支撑在带内部、$`\|O\|\le1`$。在一个时间接合处将其规范平均后夹在两个半步电热核之间。积分空间带内部变量得到带核 $`J_O`$。该核两侧与原空间传递核 $`K`$ 接合。把这个带沿空间法向反射，在另一半用构型表象的复共轭，保持时间次序。两带拼起来给出
```math
\|J_O\|_{\rm HS}^2\le\operatorname{Tr}K^{2d}.
```
理由是从时间方向看，右侧的无插入热迹中多出一个范数至多 1 的同一时刻乘积。空间反射时若将复共轭换成伴随，[一个非自伴例子](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/limit/TEST.md)已能区分两者。

设 $`k_0`$ 为 $`K`$ 的最大特征值，$`q=\sum_{i\ge1}(k_i/k_0)^d`$。最大归一权重至少为纯度给 $`q\le e^{D_x}-1`$，其中 $`D_x`$ 为从 $`d`$ 到 $`2d`$ 的空间缺陷。总长至少为 $`2d`$ 时，除 $`K`$ 的一个最高向量外，其余项对归一插入的影响至多 $`q(1+q)^2`$。比较不同长度时同一最高向量的项消去。再用时间纯度把热态换回真空，沿四向窗口求和。由[逐步估计](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/limit/README.md)和[末行常数](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/sixth/local.txt)，$`L\ge3984`$，支撑 $`X`$ 的端点在各向均能装进 $`\lfloor L/4\rfloor-1`$ 层时有
```math
\|\rho_{L,X}-\rho_{\infty,X}\|_1\le8e^{-L/300}.
```
因此不需抽子列。沿开放盒构造无限体积动力学，再用 Lieb–Robinson 估计控制移除跨缝面的影响。对中心化的局部规范不变向量，有限体积谱测度的 Fourier 变换收敛，支撑在隙以下的光滑测试函数的积分始终为零。由循环稠密性，极限生成元在真空正交补上仍至少为 $`3/2480`$。交换子代数中任意算符作用于真空后，矩阵元的时间谱同时非正和非负，因此向量仍在一维真空空间。由此得纯性。[完整 GNS 证明](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/limit/GNS.md)还处理全部链路代数。这就完成了定理 2。

## 7　与有限精度窗口的关系及复算

[原窗口方法](README.md)用两段有限读数捕获慢态。这里从物理迹直接推出隙，然后由 Markov 性对两段规范平均后的记录条件到各自内端点。若两段相隔 $`2R_0`$，中心化的最大相关便不超过 $`e^{-2R_0m_L}`$。这种推理的方向很重要，单靠隙不能控制有多少态向热迹贡献权重。

空间正传递的背景参见 [Lüscher](https://doi.org/10.1007/BF01614090)。多方向纯度判据和已有阈值的逐项对比见[研究记录第 6 节](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/PURITY.md)。本稿所用的短盒输入、错开四步窗口和真空能的时间比较分别解决三件事，即怎样取得有限输入、怎样从一个周期传到所有周期、怎样让冷却时刻和控制真空能的时刻各自选取。

本目录可独立运行 `python3 -BOS four_axes.py` 复算定理 1 的算术。定理 2 的数值版本固定在 [主分支提交 87229fd](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/sixth)。在该提交的项目根目录运行
```sh
cd research/free-exploration/2026-12-28-periodic/sixth
python3 -BOS replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --alternate --upstream --design
```
上述指令核对存档和两条运算路线。原始逐词计算需要额外时间，单列于[能量重建](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/longer/README.md)及[热幂次重建](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/87229fda9a9c73dece35bd9843233c0d6b6c81e2/research/free-exploration/2026-12-28-periodic/pairing/TWELFTH.md)。这份分稿保留计算证明的外部附件索引，尚未制作独立投递包。
