# 从一个可局部转动的方向到全部时间频率

[无荷方格](README.md) · [局部转动](SCORE.md) · [常数程序](bounds.py) · [核验输出](bounds.txt)

考虑只看 $`A`$ 中边的单时刻光滑实函数 $`f`$，已中心化。沿用 $`m,v,C,\mathcal B`$ 的定义。所有针对单一 $`f`$ 的公式也适用于其他有相应矩估计的观测。这里证明一种**时间窗长度与空间体积解耦**的下界。

## 1. 不能由外部重建的谱密度

以 $`P`$ 表示到所有外部路径函数的正交投影。它与时间平移对易。令 $`S(\omega)`$ 与 $`S_\perp(\omega)`$ 为 $`f(U_t)`$ 与 $`(1-P)f(U_t)`$ 的平稳谱密度，采用积分测度 $`d\omega/(2\pi)`$。在固定有限格，$`D=-\Delta_{\Omega^2}/4`$ 是真空变换后的正生成元。写 $`\nu`$ 为 $`f`$ 的谱测度，则

```math
S(\omega)=\int\frac{2\lambda}{\lambda^2+\omega^2}\,d\nu(\lambda)
\le\frac{m}{2\omega^2},\qquad
\nu(\mathbb R)=\operatorname{Var}f,\quad
\int\lambda\,d\nu=m/4 .
\tag{1}
```

第一式来自时间协方差 $`\int e^{-\lambda|t|}d\nu`$。固定格的真空正交补有正隙，未用一致下界。正交分解给 $`0\le S_\perp\le S`$，因而剩余过程也有密度。

令 $`g`$ 支撑在 $`[-T/2,T/2]`$，端点为零。取[局部变量](SCORE.md) $`Z`$ 的各个时间平移 $`Z_s`$。在任一平移格 $`s\in a+T\mathbb Z`$ 上它们两两正交，又均在 $`1-P`$ 的像内。记

```math
K(t)=\mathbb E\sum_i E_i f(U_0)\, E_i f(U_t).
```

由局部转动的分部积分，$`\mathbb E[Z_0 f(U_t)]=g(t)K(t)`$。对 $`F=\int \alpha(t) f(U_t)dt`$ 使用 Bessel 不等式，在 $`0\le a\lt T`$ 上取平均，得

```math
\mathbb E|(1-P)F|^2\ge
\frac1{T\,\mathbb E|Z|^2}
\int_{\mathbb R}\left|\int\alpha(t)\,g(t-s)K(t-s)\,dt\right|^2ds .
```

可在复 Hilbert 空间用 $`\bar Z_s`$ 作测试。由 Plancherel，此不等式对所有测试权都成立，故逐频率几乎处处有

```math
S_\perp(\omega)\ \ge\,
\frac{|\int e^{i\omega t}g(t)K(t)dt|^2}
{T m\left(v|g(0)|^2+\int (2|g'|^2+C|g|^2)dt\right)} .
\tag{2}
```

可以先取时间一阶 Sobolev 空间中的可数稠密集，再由连续性在同一零测集外对所有 $`g`$ 使用。这个处理允许针对所估计的频率选择时间权。

## 2. 一族显式谱下界

$`K(t)`$ 是所有标架导数在正时间半群下的自相关之和。其谱总质量为 $`m`$，一阶矩为 $`mv/4`$，并允许零能质量。由 Jensen，

```math
K(t)\ge m\,e^{-v|t|/4}.
```

取 $`g(t)=e^{-i\omega t}\phi(t)`$。$`\phi`$ 为在中心值为 1、两端各有宽 $`uT`$ 线性坡的等腰梯形，$`0\lt u\le1/2`$，其余支撑内为 1。记

```math
p=1-u,\quad s=1-4u/3,\quad
y=\frac{1/4-u/2+u^2/3}{p}.
```

直接积分得到 $`\int\phi=pT,\ \int\phi^2=sT,\ \int(\phi')^2=2/(uT)`$，以 $`\phi`$ 为权的 $`|t|`$ 均值为 $`yT`$。在 (2) 的分子再用 Jensen 得

```math
S_\perp(\omega)\ge \frac{m\,a}{2(b^2+\omega^2)},\qquad
a=\frac{p^2}{s}\,e^{-vTy/2},\quad
b^2=\frac{v+4/(uT)+C T s}{2Ts}.
\tag{3}
```

特别是，未归一化剩余谱在零频附近也有正下界。用 (1) 除出比例后，对频率支撑在 $`|\omega|\ge\omega_0\gt0`$ 的时间权，必有

```math
\rho(F,\mathcal B)^2\le1-\frac{a\,\omega_0^2}{b^2+\omega_0^2}.
\tag{4}
```

取 $`T=u=\omega_0^{-1/2}`$，当 $`\omega_0\to\infty`$ 时 $`a\to1,\ b^2/\omega_0^2\to0`$。所以高频相关**一致趋于零**。数表另对各个频率取有理数时间和坡宽，所有指数用有理 Taylor 下界。对固定 $`f`$ 若能独立得到一致 $`S(0)/m\le C_0`$，在低频处用 (1) 的 $`S(\omega)\le S(0)`$，再和 (4) 拼接即可控制全频率。这个低频输入目前缺失。

## 3. 任意有限窗，包括混合符号和离散时刻

设 $`\alpha`$ 支撑在长度 $`D_0`$ 的时间窗，可为有限带号测度。记 $`K_c(t,s)=e^{-c|t-s|}`$。式 (3) 在此窗内保证剩余协方差至少为 $`ma K_b/(4b)`$，可向上舍入 $`b`$。原始协方差是 $`\int K_\lambda d\nu(\lambda)`$。以下比较均为核的二次型比较。

在 $`[0,D_0]`$ 上 $`K_c`$ 的逆型为

```math
Q_c(u)=\frac1{2c}\int (|u'|^2+c^2|u|^2)dt+
\frac{|u(0)|^2+|u(D_0)|^2}{2}.
```

直接分部积分给 $`Q_c(K_c(t,\cdot),u)=u(t)`$，特别有 $`|u(t)|^2\le Q_c(u)`$。对 $`0\lt\lambda\le b`$ 有 $`Q_b\le(1+bD_0/2)Q_\lambda`$。对 $`\lambda\ge b`$ 有 $`Q_b\le(\lambda/b)Q_\lambda`$。取对偶并积分，得到

```math
\rho(F,\mathcal B)^2\le
1-\frac{a}{1+4b(1+bD_0/2)\operatorname{Var}(f)/m}.
\tag{5}
```

若 $`\int d\alpha=0`$，在配对 $`\int u\,d\alpha`$ 时可以先从 $`u`$ 减去中点值。记所得函数为 $`w`$。在中点左右两段由 Cauchy–Schwarz，

```math
\int |w|^2\le\frac{D_0^2}{8}\int |u'|^2,\qquad
|w(0)|^2+|w(D_0)|^2\le\frac{D_0}2\int |u'|^2 .
```

于是 $`Q_b(w)\le(\lambda/b)(1+b^2D_0^2/8+bD_0/2) Q_\lambda(u)`$。再次取对偶、积分，给

```math
\rho(F,\mathcal B)^2\le
1-\frac{a}{1+b^2D_0^2/8+b D_0/2}.
\tag{6}
```

这不要求静态方差上界。式 (5)、(6) 用 $`T=7/20,u=1/2`$，单面取 $`a=0.48228062,b=13`$，整平面取 $`a=0.41256841,b=14`$。表中使用 $`a`$ 未舍入的有理下界。

## 4. 每张面的时间权可以不同

在整个平面时，离散横向平移保持测度、观测集合和外部集合，故与 $`P`$ 对易。对每个时间差，原协方差和剩余协方差都只依赖位置差，又由横向反向对称性在位置差下为偶。因而同一个实 Fourier 基（余弦、正弦和自反动量）同时对角化这些矩阵。将各点各自的时间权先作此变换，在每个空间基向量上应用 (3) 至 (6)，再相加即可。若用 (5)，需在所选模式上有[静态方差预算](REFLECTION.md)。若用 (6)，每张面的时间系数总和为零就足够。
