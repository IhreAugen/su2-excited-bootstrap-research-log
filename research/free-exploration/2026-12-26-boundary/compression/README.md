# 单时刻检验只需有限个电谱矩

[研究记录](../../../2026-12-26-boundary.md) · [条件响应](../innovations/FILTER.md) · [数值尺度](cutoff.txt) · [空间传递](../flow/README.md)

给定原模型 $`r=1`$、一个有限空间盒、任意外部和已观察的平面历史。固定时刻，设 $`X`$ 有 $`n_x`$ 条边，隐藏部分 $`Y`$ 有 $`n_y`$ 条边。记 $`\Phi=\log u,\ q=lu/\int lu`$，包括任意时长的自由准备。本文对每个这样的输入给出一个充分检验。它把隐藏空间中对所有函数的上确界压缩成有限矩阵，矩阵的元素仍须对历史一致估计。

## 1. 矩阵和尾项

在单位三球的乘积上取电谱 $`-\Delta_Y\le\Lambda`$ 的实正交基 $`f_i`$，不含常数。这里不用动能中的 $`1/4`$。可先对只作用于隐藏边、同时保持 $`q,\nabla_X\Phi`$ 的规范群取不变子空间。对观测平面的正交标架 $`e_j`$，构造

```math
D_{ij}=\mathbb E_q[\nabla f_i\cdot\nabla f_j],\qquad
B_{ij}=\operatorname{Cov}_q(f_i,\partial_{e_j}\Phi).
```

若有

```math
\begin{pmatrix}D&B\\ B^t & k_0^2 I\end{pmatrix}\succeq0,
\qquad
k_0^2+\varepsilon^2(M+Lk_0)^2\le k^2 ,
\tag{1}
```

则[完整响应](../innovations/FILTER.md)满足 $`K\le k^2`$。可取

```math
M=\frac{16}{3}\sqrt{n_x},\quad
L=\frac{32}{3}\sqrt{n_y},\quad B_*=\frac{32}{3}n_y .
```

第 3 节给出 $`\Lambda`$ 与 $`\varepsilon`$ 的配对。这里的矩阵只涉及单时刻矩。例如 $`q\,\partial_{e_j}\Phi`$ 利用 $`l\,\partial_{e_j}u/\int lu`$ 计算，不要求直接除以点值很小的 $`u`$。

**证明。** 对单位方向 $`a`$，令 $`S=\partial_a\Phi-\mathbb E_q\partial_a\Phi`$，$`\Delta_q=\Delta+\nabla\log q\cdot\nabla`$。将 $`-\Delta_q h=S`$ 的弱解以梯度内积投影到低电谱空间，得 $`p=\sum_i(D^{-1}Ba)_i f_i`$。由 Schur 补有 $`\|\nabla p\|_q\le k_0`$。余项 $`R=S+\Delta_q p`$ 在 $`L^2(q)`$ 中正交于整个低电谱空间，包括常数。若用了规范平均，余项仍不变，所以正交性对未平均的空间也成立。由于 $`\Delta p`$ 留在该空间，

```math
\|R\|_q\le\|S+\nabla\log q\cdot\nabla p\|_q\le M+L k_0 .
```

若 $`\inf_{\deg_\Delta P\le\Lambda}\|F-P\|_q\le\varepsilon\|\nabla F\|_q`$，代入 $`F=h-p`$，有

```math
\|\nabla F\|_q^2=\langle R,F-P\rangle_q
\le(M+L k_0)\varepsilon\|\nabla F\|_q
```

（取最佳 $`P`$）。梯度正交给出 (1) 的平方和。把低谱矩阵仅在少量选定列上验证为正，不能使用这个尾项。

## 2. 一条边的对数导数

用原始时间单位，固定其余自由路径再积分这一条。单边消息的对数 $`\phi`$ 从零初值出发，满足

```math
\partial_t\phi=\tfrac14\Delta\phi+\tfrac14|\nabla\phi|^2+h_t\cdot x,
\qquad |h_t|\le H=4.
```

与边无关的标量已提走。每个接触方格线性且只含该边一次。给定过去的观测路径求 $`l`$ 时也成立。对任意 $`x,y\in S^3`$，距离记为 $`d`$，则

```math
\phi(t,x)-\phi(t,y)\le g(d)=\frac{8H}{3}\sin(d/2).
\tag{2}
```

在差减 $`g(d)`$ 的最大处，两端梯度等模。沿测地线使两端相反方向运动，再沿两个横向作平行同向运动，三条曲线的二阶导数不正给出

```math
\Delta\phi(x)-\Delta\phi(y)\le 4g''(d)-4\tan(d/2)g'(d).
```

横向每条曲线的 $`d''=-2\tan(d/2)`$ 可由 $`\cos d(t)=\cos^2 t\cos d+\sin^2t`$ 求得。对径处直接用光滑弦长 $`g=(4H/3)|x-y|`$，三个方向同向运动给出同一极限。代入方程，右边的时间导数上界为 $`g''-\tan(d/2)g'+2H\sin(d/2)=0`$。减去 $`\delta(1+t)`$ 排除对角线及首次接触，再令 $`\delta\downarrow0`$。分段连续外场用近似或逐段比较。

指数化 (2)，对其余路径用相同的正测度积分，故两个原消息均满足 (2)。于是每边对数梯度至多 $`16/3`$，振幅至多 $`32/3`$。这给出 $`\|\nabla_X\Phi\|_\infty\le M,\ \|\nabla_Y\log q\|_\infty\le L,\ \tfrac12\operatorname{osc}\log q\le B_*`$。

## 3. 带权近似

直接用 $`\sup q/\inf q`$ 会产生指数损失。下面只在一个很小的高频尾项上使用它。令 $`\mathcal D=d+d^*`$ 是乘积流形的非加权 Hodge 算符，限制 $`\mathcal D^2`$ 到零形式即为 $`-\Delta`$。对所有形式使用同一权重 $`q`$。共轭 $`q^{1/2}\mathcal D q^{-1/2}`$ 与 $`\mathcal D`$ 的差是一个点态 Clifford 乘法，范数至多 $`L/2`$。由非加权酉性和 Duhamel 公式，

```math
\|e^{it\mathcal D}\|_{q\to q}\le e^{L|t|/2}.
```

取 $`\varphi(\xi)=\exp[(1-\cosh\xi)/2]=\int k(t)e^{it\xi}dt`$。置 $`y=5/4`$、$`b=L/(2s)\lt y`$。在水平线 $`\operatorname{Im}\xi=\pm y`$ 上平移积分，并用 Plancherel 公式，

```math
\int e^{2y|t|}|k(t)|^2dt\le
\frac1\pi\int e^{1-\cos(y)\cosh\xi}d\xi
\le E=\frac{e^{1-\cos y}}{\sqrt{\pi\cos(y)/2}} .
```

平移合法，因为整个带内函数沿实方向双指数衰减。利用 $`\varphi(0)=1`$ 和演化积分，

```math
\begin{aligned}
\|(1-\varphi(\mathcal D/s))F\|_q
&\le \frac{\|dF\|_q}{s}\int |k(t)|\,\frac{e^{b|t|}-1}{b}\,dt\\ &\le \frac{\|dF\|_q}{s}
\sqrt{\frac{E}{y(y-b)(2y-b)}} .
\end{aligned}
```

最后一步是 Cauchy–Schwarz，另一因子为 $`e^{-y|t|}(e^{b|t|}-1)/b`$ 的平方积分。乘子为偶函数，作用于标量后仍是标量。取整数 $`A\ge1`$ 使 $`\cosh A\ge1+2(B_*+8)`$，在非加权基中截掉 $`\varphi(\mathcal D/s)F`$ 的 $`-\Delta\gt(As)^2`$ 部分。此尾项的带权范数至多

```math
e^{B_*+(1-\cosh A)/2}\frac{\|dF\|_q}{A s}
\le\frac{\|dF\|_q}{2900 A s}.
```

因此可用

```math
\Lambda=(A s)^2,\qquad
\varepsilon=\frac1s\left(
\sqrt{\frac{E}{y(y-b)(2y-b)}}+\frac1{2900 A}
\right).
\tag{3}
```

对固定 $`k_0\lt k`$，可以取 $`\Lambda=O((n_x+n_y)\log^2(2+n_y))`$。这是能量截止的增长率，谱空间维数仍可能极大。

## 4. 规模与边界

[分数程序](cutoff.py)给出条件估算。例如 $`5\times3\times3`$ 小盒的 $`n_x=24,n_y=150`$。若低谱矩阵可用 $`k_0=0.31`$，则 $`A=9,s=240,\Lambda=4665600`$ 足以推出 $`k=0.42`$。该矩阵目前没有通过检验。更大盒的截止列在[完整表](cutoff.txt)。这里也保留两种单元宽度。

* `thick` 按[原划分](../BLOCKS.md)，每个单元宽 $`b`$ 或 $`b+1`$，其中 $`b=n-2`$。
* `thin` 将偶单元固定为宽 1，奇单元仍为 $`b`$ 或 $`b+1`$。最内两个切向平面之间仍有至少 $`b`$ 个完整平面。任意充分长周期可取 $`\lfloor L_{\rm box}/(b+1)\rfloor`$ 对单元，把余数分给不同的奇单元。各三层和五层比较的投影重叠图、规范顶点和时间常数上界仍适用。

表中列的是各类盒的最大边数。每种实际宽度组合和全部允许输入都需要检验。还要用[多层噪声比较](../flow/README.md)对应的层数。即使最小薄盒通过，也不能据此推断另两种横向尺寸的结果。

```bash
python3 -B -S -O cutoff.py
```
