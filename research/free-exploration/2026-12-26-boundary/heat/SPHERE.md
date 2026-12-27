# 单球 Fisher 耗散的两种平方项

[原配方](BASE.md) · [微分 Gauss](DISSIPATION.md) · [全物理隙](FULL.md) · [有理计算](full.py)

原来在单位三球上使用 $`\mathbb E|\nabla^2 w|^2\ge I+11 I^2/100`$，$`I=\mathbb E|\nabla w|^2`$，$`w`$ 为对数密度。小 $`I`$ 时保留线性系数一很重要。在 $`I`$ 较大时，稍微降低线性系数可以增大二次系数。下面的估计对同一密度都成立。

## 1. 球上的配方

以 $`e^w`$ 为严格正的光滑概率密度，积分均对这份概率。置

```math
\begin{aligned}
g&=\nabla w,\quad F=|g|^2,\quad H=\nabla^2w,\quad S=H-\tfrac13(\Delta w)\,g_{\rm met},\\ I&=\mathbb E F,\quad J=\mathbb E F^2,\quad
D=\mathbb E|H|^2,\quad U=\mathbb E(\Delta w)^2.
\end{aligned}
```

$`g_{\rm met}`$ 为球面度量。若 $`J=0`$ 结论直接成立。否则取 $`t=-\mathbb E(F\Delta w)/J`$。积分 $`\operatorname{div}(e^w Fg)`$ 得

```math
\mathbb E H(g,g)=\tfrac{t-1}{2} J,\qquad
\mathbb E S(g,g)=\tfrac{5t-3}{6}J,\qquad
\mathbb E|S|^2\ge \tfrac{(5t-3)^2}{24}J.
```

第三步用 Cauchy 及 $`g\otimes g`$ 无迹部分的平方范数 $`2F^2/3`$。把这三式代入[基本证明第 4.1 节](BASE.md)的积分 Bochner 等式，同时另作一次迹分解，得

```math
\begin{aligned}
D&= I+\tfrac32\mathbb E|S|^2+\tfrac9{10}\mathbb E S(g,g)+J/5\\ &\ge I+\tfrac{25t^2-18t+5}{16}J,\\ D&=U/3+\mathbb E|S|^2\ge U/3+\tfrac{(3-5t)^2}{24}J .
\end{aligned}
\tag{1}
```

由 $`\mathbb E\Delta w=-I`$，对 $`\Delta w-hF`$ 使用方差非负，得到 $`U\ge(1+h)^2 I^2-(2ht+h^2)J`$。取参数 $`0\le l\le1`$，按 $`l,1-l`$ 混合 (1) 的两条下界，定义

```math
P(t)=l\,\frac{25t^2-18t+5}{16}
 +(1-l)\left(\frac{(3-5t)^2}{24}-\frac{2ht+h^2}{3}\right).
```

若 $`p_*=\min_{\mathbb R}P\ge0`$，用 $`J\ge I^2`$ 即得

```math
D\ge l I+B I^2,\qquad
B=\tfrac13(1-l)(1+h)^2+p_* .
\tag{2}
```

这里保留了非负的最小值。取 $`l=1`$ 还原 $`B=11/100`$。取 $`l=0,h=0`$ 有 $`B=1/3`$。这两个极端也说明，改动线性项和二次项必须一起核算。

## 2. 放回乘积热流

对链路集合 $`A`$ 作辅助热平均，$`p_s=e^{s\Delta_A/4}p`$，$`x_s=k_A(p_s)/|A|`$，$`k_A=\mathbb E|\nabla_A\log p_s|^2/16`$。先把 (2) 用在给定其他边后的单球条件密度上，然后取全部平均及逐球求和。条件化只给 $`w`$ 增加对当前球为常数的项。二次项使用 Jensen 两次。由[有序二阶导公式](DISSIPATION.md)中

```math
D_{ii}=|\nabla_i^2\log p_s|^2+2|\nabla_i\log p_s|^2
```

及每个有序项的系数 $`1/32`$，得到

```math
-x_s'\ge a x_s(1+C x_s),\qquad
a=1+l/2,\qquad C=8B/a .
\tag{3}
```

如果 $`p`$ 为全格单态且 $`A`$ 包括所有边，则 (3) 右侧还可整体乘 $`\gamma=263/179`$。因为固定一条输入边，使用两圈邻边的证明只要求把所有输出保留下来，与同一时刻还在加热哪些别的边无关。先逐行估计，再求和，每个有序二阶导恰计一次。

[有理脚本](full.py)中 `fisher` 计算 $`P`$ 的三个系数，检查最小值并返回 $`a,C`$。后续的热衰减率随 $`l`$ 改变，磁势本身的热衰减率仍由面上实际的边数决定。
