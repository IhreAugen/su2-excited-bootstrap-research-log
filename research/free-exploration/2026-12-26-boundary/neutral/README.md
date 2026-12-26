# 无荷闭合方格与整个外部历史之间的相关

[研究记录](../../../2026-12-26-boundary.md) · [路径分部积分](SCORE.md) · [空间反射](REFLECTION.md) · [全时间频率](FREQUENCY.md) · [常数](bounds.txt) · [无荷路径流](CURRENT.md) · [长圈](LOOPS.md) · [八边估计](RESOLVENT.md)

在原均匀周期格 $`L\ge6,r=1`$ 上，取由严格正真空给出的双边平稳虚时间过程。时间和能量单位分别对应 $`\Delta/4`$ 和 $`G=H/\kappa`$。没有冻结任何磁项，也没有截掉高自旋。

与[开放带荷路径](../pressure/ANGLE.md)不同，本文直接检验规范单态。记 $`p`$ 为一张基本面，$`A`$ 为允许观察的边，$`\mathcal B`$ 为 **所有其余链路在整个时间轴上** 产生的代数。对任意非常数 $`F`$，设

```math
\rho(F,\mathcal B)=\sup_{H\in L^2(\mathcal B)}
|\operatorname{Corr}(F,H)|,\qquad
1-\rho(F,\mathcal B)^2=
\frac{\mathbb E\operatorname{Var}(F\mid\mathcal B)}{\operatorname{Var}F}.
```

观测 $`H`$ 可以任意非线性，可以同时利用两侧以及过去和未来。

## 1. 单面和整平面的结论

**单面。** 令 $`A`$ 恰为 $`p`$ 的四条边。对任意时刻，

```math
\mathbb E\operatorname{Var}(W_p(t)\mid\mathcal B)\ge0.11086518,
\qquad
\rho(W_p(t),\mathcal B)\le0.83507185 .
\tag{1}
```

例如，允许用格上其余所有链路的历史来估计当前的闭合方格，最小均方误差仍不小于第一项。

**平面。** 令 $`A`$ 为一个顶点平面上的全部切向边，$`f=\sum_{p\subset A} a_p(W_p-w)`$。若 $`\sum a_p^2=1`$，任何空间波形都满足

```math
\mathbb E\operatorname{Var}(f(t)\mid\mathcal B)\ge0.06053841 .
\tag{2}
```

若只使用横向动量 $`(k_1,k_2)`$ 满足 $`\cos k_1,\cos k_2\le0`$ 的组合，得到 $`\rho(f(t),\mathcal B)\le0.91363774`$。更一般地，两个分量分别避开 0 时有[含动量的严格界](REFLECTION.md)。式 (2) 本身没有除以方差，单靠它不能排除静态长波的集体增强。

**含时间的组合。** 设 $`F`$ 是任意时间加权的上述平面信号之和，每个位置可用不同的权重。下列三类结论都对同一个 $`\mathcal B`$ 成立，推导在[频率证明](FREQUENCY.md)。

| 时间和空间限制 | $`\rho(F,\mathcal B)`$ 上界 |
| --- | ---: |
| 全部时间频率 $`\lvert\omega\rvert\ge1`$，任意空间波形 | 0.99854543 |
| 全部时间频率 $`\lvert\omega\rvert\ge4`$，任意空间波形 | 0.97873762 |
| 全部时间频率 $`\lvert\omega\rvert\ge100`$，任意空间波形 | 0.63015736 |
| 支撑在长度 1 的时间窗，每张面上系数的时间积分为零 | 0.99363253 |
| 支撑在长度 1 的时间窗，横向两个余弦均非正 | 0.99778161 |
| 只看一个方格的长度 1 时间窗，系数任意，外部扩大到其余所有边 | 0.99583099 |

频率支撑条件用于整条时间轴上的滤波，时间窗结论允许有限个离散观测及任意正负权。可取任意固定窗长，常数会变坏。频率趋于无穷时，第一类上界趋于零。

## 2. 所需的局部微分量

对常时间行函数 $`f`$ 取单位三球的本征度量和每条边的固定正交不变标架。定义

```math
m=\mathbb E|\nabla f|^2,\qquad
v=2+\mathbb E|\nabla^2 f|^2/m .
```

$`\nabla^2`$ 表示协变 Hessian。这里 $`m`$ 是一个梯度二阶矩。记 $`C`$ 为沿 $`A`$ 方向的磁势负 Hessian 的统一上界。每张面沿切向 $`u`$ 的二次导数绝对值至多 $`(\sum_{e\in p\cap A}|u_e|)^2`$，由四元数乘积求导可知。Cauchy–Schwarz 后按边求和。单面时一条边遇到的面各含 $`4,1,1,1`$ 条活动边，取 $`C=7`$。平面时相应为 $`4,4,1,1`$，取 $`C=10`$。

记 $`z=\mathbb E W_p^2`$，相邻共面基本面 $`p,q`$ 的公共边为 $`e`$，令

```math
t=\mathbb E W_p W_q,\qquad
c=\mathbb E[\nabla_e W_p\cdot\nabla_e W_q] .
```

[方格矩](../pressure/SECOND.md)和[反射正性](REFLECTION.md)给出

```math
z\le0.373,\quad z+c\le z+0.1815\le0.5545,\quad
w^2\le t\le z,\quad c\ge0 .
```

固定一条边时 $`W_p`$ 是单位四维线性函数，因此梯度平方 $`1-W_p^2`$，单边 Hessian 平方 $`3W_p^2`$。对同一面的任意两条不同边，混合 Hessian 是正交映射两侧限制到切超平面，Hilbert–Schmidt 平方为 $`4-1-1+W_p^2=2+W_p^2`$。

单面于是有 $`m=4(1-z)`$、$`\mathbb E|\nabla^2 f|^2=24(1+z)`$。整平面取实系数、平方和为 1，写 $`\xi=\tfrac12\sum_{\langle p q\rangle}a_pa_q\in[-1,1]`$，每对横向最近邻只取一次。不同边至多共用一张面，故

```math
m=4(1-z+c\xi),\qquad
\mathbb E|\nabla^2 f|^2=12(2+2z+t\xi).
```

当 $`\xi\le0`$ 时用 $`m\ge4(1-0.5545)`$、$`t\xi\le0`$。当 $`\xi\ge0`$ 时用 $`m\ge4(1-0.373)`$ 和 $`t\xi\le z`$。据此，

| 观测 | $`m`$ 至少 | $`v`$ 至多 | $`C`$ |
| --- | ---: | ---: | ---: |
| 单面 | 2.508 | 15.13875599 | 7 |
| 平面 | 1.782 | 20.49158250 | 10 |

最后代入[路径变分](SCORE.md)的不等式

```math
\mathbb E\operatorname{Var}(f(t)\mid\mathcal B)
\ \ge\ \frac{m}{v+2\sqrt{2 C}}
```

得到 (1)、(2)。方差上界用 $`z-w^2\le0.373-0.0818^2`$，整平面时另需[反射估计](REFLECTION.md)。因为压力凸且 $`P(0)=0`$，所以 $`w\ge P(1)\gt0.0818`$。

## 3. 对全谱问题的意义

上述观测包含原来的闭合 Wilson 方格，可以是整平面任意线性叠加。右侧历史没有任何线性限制。若希望靠这一类方格信号把相关系数推向 1，必须集中到低时间频率，并且不能只用固定时间窗内的零积分权重。[长圈](RESOLVENT.md)与[部分路径流](CURRENT.md)可以另外控制。要用[分块判据](../BLOCKS.md)，还得控制多时刻乘积等任意观测，且需要给定外部历史的条件版本。这里用的空间反射正性和平稳频率分解依赖真实均匀真空。不能把这些数字作为任意外场下的厚层最大相关。

```bash
python3 -BOS bounds.py
```

[分数程序](bounds.py)仅核验从局部矩到常数的计算。它与[压力的矩阵证书](../pressure/SECOND.md)及下面的路径恒等式各自承担不同步骤。
