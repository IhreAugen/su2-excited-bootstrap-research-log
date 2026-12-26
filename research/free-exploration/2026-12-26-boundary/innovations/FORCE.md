# 先积分法向边，再估计穿界磁力

[研究记录](../../../2026-12-26-boundary.md) · [虚时间得分](../neutral/CAUSAL.md) · [法向积分](../INTERFACE.md) · [另一条滤波判据](FILTER.md) · [首项常数](force.py)

## 1. 一个不截断路径函数的充分条件

在[三类盒](../BLOCKS.md)之一，取两个相邻的内部切向平面 $`X,C`$。保留所有磁耦合，空间外部任意给定，开时间 $`[0,T]`$，独立 Haar 初态和自由末端。法向边及其他平面积掉以后，平面对的联合密度正比于

```math
L_r(X) \,K_r(X,C)\, R_r(C),\qquad
K_r=\mathbb E_N\exp\left(r\int_0^T\sum_e W_e(X,N,C)\,dt\right)
```

相对两组独立平面的自由 Brownian 路径。$`N`$ 是被夹在两平面之间的全部法向路径。定义

```math
G_r(t;X,C)=r\ \mathbb E\left[\sum_e\nabla_X W_e(t)\mid X,C\right].
\tag{1}
```

梯度采用左乘标架，作用于当时的切向链路。右边只需用给定两平面时的法向条件律，即指数权归一化后的积分。令 $`\bar G_{\rm all}(t;X)`$ 为所有接触 $`X`$ 的磁力作 $`\nabla_X`$ 导数后对 $`X`$ 整条路径条件平均，含 $`r`$。它还包括平面内和另一侧的磁力。于是 $`G_r`$ 是 $`\log K_r`$ 的时间积分梯度，$`\bar G_{\rm all}`$ 是 $`X`$ 边缘对数密度的时间积分梯度。

把 $`X`$ 的自由准备期延至负无穷，0 以前无磁项。以 $`B`$ 表示各条 $`X`$ 链路的右对数微分积分，参考过程有 $`d[B^i,B^j]_t=\delta_{ij}dt/2`$。控制 $`k`$ 任取有界、适应 $`X`$ 过去、在某个有限时刻以前为零的过程。对各边的三维左乘方向解如下 Itô 方程，初值在控制启动前为零，

```math
dy_e=dB_e\times y_e+(k_e-y_e)\,dt .
\tag{2}
```

叉积按虚四元数分量计算。定义只看本平面的随机变量

```math
Z_X(k)=2\int_{-\infty}^T k\cdot dB-
\int_0^T y\cdot\bar G_{\rm all}\,dt .
```

**判据。** 如对全部这类 $`k`$ 有

```math
\mathbb E\operatorname{Var}\left(
\int_0^T y\cdot G_r(t;X,C)\,dt\ \middle|\ X
\right)
\le \beta\,\mathbb E Z_X(k)^2 ,
\tag{3}
```

则整条路径代数满足

```math
\rho(X,C)\le\sqrt{\frac{\beta}{1+\beta}} .
\tag{4}
```

这里控制可以用过去的全部路径非线性地选取。无须把 (3) 升级为每个固定 $`X`$ 下都成立的界。给定 $`X`$ 后，中间层法向场可以很强，(3) 对它的依赖已经取了**一次条件平均**。把 (1) 中的平均删掉会把法向边内部的噪声也算作向下一层转移的信号。

若有 $`s`$ 个中间顶点平面，对每个相邻接口只需

```math
\beta\le\frac{1}{16^{1/(s+1)}-1}.
\tag{5}
```

由空间 Markov 性将 (4) 连乘即可达到 $`1/4`$。例如 $`s=1`$ 需要 $`1/3`$，$`s=3`$ 需要 1，$`s=7`$ 可以用 $`1+\sqrt2`$。如取同一 $`s`$、所有相应盒、外部路径及任意 $`T`$，由[开时间读谱](../WINDOWS.md)及[分块比较](../BLOCKS.md)得到一致正隙。**目前 (3) 在 $`r=1`$ 的长时间常数还没有证明。**

## 2. 为什么控制带有衰减

若直接用 $`y(t)=\int^t k`$，小的控制范数允许持续很久的大转动。这里把自由噪声的一个正交变换加到变分里。令 $`[x,y]=2x\times y`$，在参考过程上作

```math
dB^\epsilon=\exp(\epsilon\,\operatorname{ad}_y/2)dB+\epsilon k\,dt,
\qquad dU^\epsilon=(dB^\epsilon-3dt/4)U^\epsilon .
```

第一项仍是 Brownian 噪声，因转动适应且正交。对有界适应的 $`k`$ 用指数鞅去掉漂移，密度在零点的一阶导数为 $`-2\int k\cdot dB`$。具体地，对 $`O=\exp(\epsilon\,\operatorname{ad}_y/2)`$，密度为 $`\exp(-2\epsilon\int (O^t k)\cdot dB-\epsilon^2\int |k|^2dt)`$。初值条件下期望为一。于是对自由路径的光滑测试有

```math
\mathbb E_0 D_y H=\mathbb E_0\left[2H\int k\cdot dB\right].
\tag{6}
```

检验导数确为 $`\partial_\epsilon U^\epsilon|_0=y U`$ 时，乘积法则中的二次项是 $`dy\,dB=y\,dt`$，因为 $`\sum_j(e_j\times y)e_j=2y`$。代回线性化方程即得 (2)。有限时段、控制有界时可对 SDE 差商在平方平均中取极限，系数关于群元是线性的，正交转动的差商由 $`|y|`$ 控制。直接代 (2) 得

```math
d|y|^2=(2y\cdot k-|y|^2)\,dt,\qquad
\|y\|_{L^2(dt)}\le2\|k\|_{L^2(dt)} .
\tag{7}
```

因为鞅部分的内积为零，而三分量二次变差给 $`|y|^2 dt`$。这条路径逐点的界在磁倾斜后仍成立。

## 3. 稠密性以及从力到最大相关

记 $`\mathcal X_t`$ 为含准备期的观测历史。由 (6) 对真实边缘密度作乘积求导，得 $`\mathbb E D_y H(X)=\mathbb E[H Z_X(k)]`$。作用于穿界核的部分给出

```math
\mathbb E[g(C)Z_X(k)]=\mathbb E\left[
(g(C)-\mathbb E[g(C)\mid X])\int y\cdot G_r(t;X,C)\,dt
\right].
\tag{8}
```

例如先取有界 $`g`$，对条件积分的分子与分母直接求导，来自 $`L_r`$ 的部分相消。其他变量不随 $`X`$ 的噪声转动。固定有限时长下，核、边缘及其倒数有界，磁力也有界，允许积分和微分交换。准备期给定 $`X_0`$ 后与 $`C`$ 条件独立，不会改变原最大相关。

下面证明 $`Z_X(k)`$ 张成边缘的全部去常数空间。在 (2) 的无源方程中，记 $`P_{s,t}`$ 为从 $`s`$ 到 $`t`$ 的线性演化。其算子范数为 $`e^{-(t-s)/2}`$，这由 (7) 的等式给出。定义

```math
H_s=\int_{\max(0,s)}^T P_{s,t}^{\mathsf T}\bar G_{\rm all}(t;X)\,dt,\qquad
\widehat S_s=\mathbb E[H_s\mid\mathcal X_s].
\tag{9}
```

由变参数公式 $`y(t)=\int^t P_{s,t} k(s)\,ds`$。在 (6) 的带权形式中取测试 1 得 $`2\mathbb E\int k\cdot dB=\mathbb E\int k\cdot H_s ds`$。因此 $`d\widehat B_s=dB_s-\widehat S_s ds/2`$ 在观测滤过下为 Brownian 创新，二次变差不变。这里以对数微分为噪声，参考律的观测滤过在任意有限区间由起点历史和这些独立 Brownian 增量生成。正密度等价换测度后仍有鞅表示，可将参考律的密度鞅及其与测试相乘的鞅分别表示，再对商用 Itô 公式。

若中心化终值 $`f(X)`$ 正交于所有 $`Z_X(k)`$，令 $`m_s=\mathbb E[f\mid\mathcal X_s]`$，写 $`dm_s=d_s\cdot d\widehat B_s`$。任意有界适应控制都可测试，故

```math
d_s=\mathbb E[(f-m_s) H_s\mid\mathcal X_s].
```

于是 $`\mathbb E|d_s|^2\le\frac12\|H\|_\infty^2\int_s^T\mathbb E|d_t|^2dt`$，由反向 Gronwall 给 $`d_s=0`$。在任一有限起点均成立。准备期的过去尾代数平凡，因平稳自由 Brownian 热核在紧群上一致混合且有限磁权与其等价。故 $`f=0`$。这就证明稠密性。

由 (3)、(8) 和 Cauchy–Schwarz 对 $`g`$ 取条件期望的范数得到

```math
\operatorname{Var}(\mathbb E[g\mid X])
\le\beta\left(\operatorname{Var}g-\operatorname{Var}(\mathbb E[g\mid X])\right).
```

整理即 (4)。若选其他转动方程，也须另证对应的稠密性。

## 4. 去掉法向噪声的确切收益

给定 $`X`$ 时，记 $`D_y V_{\rm cut}`$ 为整张穿界磁作用沿该控制的导数，含 $`r`$。由全方差公式，

```math
\begin{aligned}
\mathbb E\operatorname{Var}(D_y V_{\rm cut}\mid X)
={}&\mathbb E\operatorname{Var}(D_y V_{\rm cut}\mid X,C)\\ &+\mathbb E\operatorname{Var}\left(\int y\cdot G_r\,dt\ \middle|\ X\right).
\end{aligned}
```

给定两个平面之后，第一项仍含法向链路的全部相对转动。对例如单一出边上的转动，未平均力的条件方差可以有 $`r^2`$ 量级。平均后的 (3) 左边从 $`r^4`$ 开始。

考虑任意固定盒和固定时长，记 $`\beta_*(r)`$ 为 (3) 的最小常数。可以统一控制首项，

```math
\limsup_{r\downarrow0}\frac{\beta_*(r)}{r^4}
\le \frac{8c_*}{3}\lt0.396744 ,
\qquad c_*\le0.148778719 .
\tag{10}
```

若观察平面横向没有出边，首项还可用 $`(2/27)/(2\lambda)`$，$`\lambda=3/4`$，见下文。这里要求每张横向穿界面至少有一条自由法向边，故不包括固定初态。

**证明。** 由[二阶通道公式](../INTERFACE.md)，$`\log K_r=r^2 B+O(r^3)`$。在 $`C`$ 的自由路径空间按出现的边集分成正交子空间，单边增量在 $`t\lt s`$ 上用权 $`e^{-k|s-t|}`$，内部边 $`k=2\lambda`$，出边 $`k=\lambda`$。同角两条不同的出边用整个时间正方形，$`k=\lambda`$。每项是相对四元数或实部的带权配对乘 $`1/4`$。在给定 $`X`$ 后，沿 $`y`$ 求导只改变 $`X`$ 侧，$`C`$ 侧的中心化特征 Gram 范数不超过 $`4c_*`$。相对四元数 $`\bar X_e(t) X_f(s)`$ 变化的模为 $`|y_e(t)-y_f(s)|`$，只取实部则不超过它。因此

```math
\operatorname{Var}_{C,0}(D_y B\mid X)
\le\frac{c_*}{4}\sum_{\rm groups}
\frac12\sum_{e,f\in {\rm group}}
\int e^{-k|t-s|}|y_e(t)-y_f(s)|^2dt\,ds .
```

有共端点的出边为一组，至多两条。其他边单独一组。时间核正定，故展开后交叉项之和非正，行积分至多 $`2/k`$。最多两条的组给右端至多 $`(c_*/\lambda)\int |y|^2`$。在自由参考律，$`\mathbb E Z_X(k)^2=2\mathbb E\int |k|^2`$，结合 (7) 得 (10)。无出边时每组大小 1，核速率加倍，且可把 $`c_*`$ 换成 $`2/27`$，所得系数是 $`(2/27)/(2\lambda)`$。

余项对控制的上确界可交换。固定盒和时长，磁作用一致有界，对数核关于 $`r`$ 的三阶及以上余项沿 $`y`$ 的导数由 $`O_{\rm box,T}(r^3)\|y\|_{L^2(dt)}`$ 支配，直接对指数积分求导即可。实际联合、边缘及给定 $`X`$ 的密度比均为 $`1+O_{\rm box,T}(r)`$。分母的漂移项由 (7) 在自由律中以 $`O_{\rm box,T}(r)\|k\|_{L^2(dt\,d\mathbb P_0)}`$ 控制，首项由 Itô 等距给出。以上余项依赖时长和面积，不能在 $`r=1`$ 直接忽略。
