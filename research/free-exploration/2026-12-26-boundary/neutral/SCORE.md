# 局部转动产生的不可预测部分

[无荷结果](README.md) · [时间滤波](FREQUENCY.md) · [单时刻响应的另一种用法](../innovations/FILTER.md)

## 1. 确定方向的分部积分

在单位三球写四元数路径。令 $`E_i`$ 遍历集合 $`A`$ 内每边的三个正交不变导数，取左乘 $`\exp(s e_a)U`$，同边括号为 $`[E_a,E_b]=-2\sum_c\epsilon_{abc}E_c`$，异边对易。取实光滑紧支撑时间权 $`g`$，方向 $`u`$ 为这些分量上的常向量，每条边作

```math
U_e(t)\ \longmapsto\ \exp(s g(t)u_e)\,U_e(t).
```

记导数 $`D_u`$，单位坐标方向写作 $`D_i`$。下式适用于任意内点时间窗，比该窗稍大的有限时段上，路径律相对乘积 Haar 起点的独立 Brownian 运动为两端真空因子乘以 $`e^{\int V}`$ 再归一。这里 $`V=\sum_p W_p`$，势在路径指数中取正号。两端权不受上述转动影响。设 $`dB_e=dU_e\,U_e^{-1}`$ 为右对数微分（Stratonovich 形式，取虚部）。在参考律下每分量的二次变差为 $`dt/2`$。则

```math
\mathbb E D_u H=\mathbb E[H Z_u],\qquad
Z_u=2\int g'(t)\,u\cdot dB(t)
-\int g(t)\,(E_u V)(U_t)\,dt .
\tag{1}
```

确实，变换后右对数微分是原噪声的确定正交转动，加 $`s g' u\,dt`$。正交部分不改参考噪声律，平移的密度为

```math
\exp\left(2s\int g' u\cdot dB-s^2\int(g')^2|u|^2\,dt\right).
```

此式可在高斯阶梯函数上由完成平方得到，再按平方平均极限延拓。对乘势的测度作变量替换，势取逆变换的一阶项，给出 (1)。沿同一方向再求导，正交部分在 $`u_e`$ 方向投影不变，故

```math
D_u Z_u=2\int(g')^2|u|^2\,dt-\int g^2 E_u^2 V\,dt .
\tag{2}
```

这些等式首先对光滑圆柱函数成立。还可用一次的 $`Z_i`$ 乘上光滑系数作为测试，原因是沿确定转动的噪声积分显式变换，差商在平方平均中收敛，有限时段上的密度有界。连续分段线性的 $`g`$ 按一阶 Sobolev 近似即可。对固定外部路径，若活动段端部消息也给定，只要转动在端部为零，(1)、(2) 同样成立。

## 2. 选取随当前构型变化的方向

固定中心时刻 0。设实光滑函数 $`f`$ 只看 $`A`$ 上的当前构型，记 $`y_i=E_i f(U_0)`$、$`m=\mathbb E |y|^2\gt0`$。定义一个随机变量

```math
Z=\sum_i y_i Z_i-g(0)\sum_i E_i y_i .
```

从 (1) 的乘积法则，

```math
\mathbb E[H Z]=\sum_i\mathbb E[y_i D_i H].
\tag{3}
```

因而 $`Z`$ 与全部外部历史正交，甚至与窗外所有路径及窗内外部路径的任意函数正交。可先对有限个时刻的圆柱函数使用 (3)，再以平方可积稠密性延伸。支撑区间内部不相交的这样的变量两两正交。

下面计算其平方模。用 (3) 取 $`H=Z`$，当导数落在 $`Z_j`$ 上时，按 (2) 的对称极化得到路径成本。导数落在 $`y_j`$ 上时，对剩余 $`Z_j`$ 再用 (1)。把后一项与散度修正的导数相加，得到

```math
\begin{aligned}
\mathbb E Z^2={}&
2m\int(g')^2dt-\int g^2\,\mathbb E\left[\sum_{ij}y_i y_j(E_i E_j V)(U_t)\right]dt\\ &+g(0)^2\mathbb E\sum_{ij}\left[
(E_j y_i)(E_i y_j)+y_i[E_j,E_i]y_j
\right] .
\end{aligned}
\tag{4}
```

第二行的第一个和为 $`|\nabla^2 f|^2-2|y|^2`$。这是因为对称部分为本征 Hessian，反对称部分为同边的 $`-\epsilon_{abc} y_c`$。括号项利用同一反对称部分给 $`4|y|^2`$，所以第二行总计 $`g(0)^2 m v`$，其中

```math
v=\frac{\mathbb E\sum_{ij}|E_j E_i f|^2}{m}
=2+\frac{\mathbb E|\nabla^2 f|^2}{m}.
```

若 $`-E_u^2 V\le C|u|^2`$，立刻有

```math
\mathbb E|Z|^2\le m\left(v|g(0)|^2+
\int(2|g'|^2+C |g|^2)\,dt\right).
\tag{5}
```

对复时间权分别取实部和虚部即可。这里没有使用关于真实谱隙的输入，也没有把观测方向当作与路径独立。略掉散度修正会破坏 (3)。

## 3. 单时刻下界

在 (3) 中取 $`H=f(U_0)`$，左侧为 $`g(0)m`$。记 $`\mathcal B`$ 为所有外部边的完整路径。由于 $`\mathbb E[Z\mid\mathcal B]=0`$，可以先从 $`H`$ 减去对 $`\mathcal B`$ 的条件期望。取 $`g(0)=1`$，用 Cauchy–Schwarz 和 (5) 得

```math
\mathbb E\operatorname{Var}(f(U_0)\mid\mathcal B)\ge
\frac{m}{v+\int(2|g'|^2+C|g|^2)\,dt}.
```

取逼近 $`\exp(-\sqrt{C/2}|t|)`$ 的紧支撑权，积分趋于 $`2\sqrt{2C}`$。若两旁只可各用长度 $`s`$，取双侧
$`g(t)=\sinh(\sqrt{C/2}(s-|t|))/\sinh(\sqrt{C/2}s)`$
并在外面置零，积分为 $`2\sqrt{2C}\coth(\sqrt{C/2}s)`$。这种局部形式对有限时间盒也适用，此时 $`m,v`$ 必须以盒内实际律重新估计。
