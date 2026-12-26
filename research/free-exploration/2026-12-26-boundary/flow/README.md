# 多层传递与互相正交的虚时间噪声

[研究记录](../../../2026-12-26-boundary.md) · [单时刻条件](../innovations/PLANE.md) · [空间分块](../BLOCKS.md) · [有理数区间](bounds.txt) · [第二种验算](audit.txt)

## 1. 对原均匀模型的推论

保留三维空间，开时间、乘积 Haar 初态、自由末端、任意给定空间外部路径。沿一个方向取[五层盒](../BLOCKS.md)，第 2 与第 4 个单元层之间有至少 $`s`$ 个顶点平面。按[法向积分](../INTERFACE.md)的结论，从第 2 层最靠内的切向平面到第 4 层最靠内的切向平面，可以选出 $`n=s+2`$ 个顺序排列的平面。每一个都以**整段时间路径**为变量 $`X_i`$，包括该平面向横向边界外伸出的切向边。本文公式中 $`R`$ 是目标相关，$`r`$ 仍是磁耦合。

取任意只观察 $`X_i`$ 的中心化函数，在完整盒、完整时间过去之下作[正向鞅表示](../innovations/README.md)。记其本平面的梯度能量为 $`\mathcal E_i`$，其余所有活动边的梯度能量为 $`\mathcal E_{\ne i}`$。设有

```math
\mathcal E_{\ne i}\le b^2\mathcal E_i .
\tag{1}
```

这里允许 $`b\ge1`$。下面是只依靠 (1) 的**充分值**，每一行只需成立一次，均须覆盖三个方向所需的所有盒、外部和时长。

| $`n`$ | $`s`$ | $`b`$ 可取至 | 推出两层最大相关至多 $`R`$ | 空间中心子盒边长 |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 2 | 0.45931 | 1/4 | 24 |
| 5 | 3 | 0.56933 | 1/4 | 24 |
| 6 | 4 | 0.66017 | 1/4 | 24 |
| 8 | 6 | 0.80676 | 1/4 | 24 |
| 12 | 10 | 1.02431 | 1/4 | 24 |
| 24 | 22 | 1.44372 | 1/4 | 24 |
| 64 | 62 | 2.20098 | 1/4 | 24 |
| 5 | 3 | 0.70111 | 2/5 | 96 |
| 12 | 10 | 1.20036 | 2/5 | 96 |
| 64 | 62 | 2.53182 | 2/5 | 96 |

相应三个盒的单元数为 $`5\times h\times h,3\times5\times h,3\times3\times5`$，分别沿长度为 5 的方向检验，$`h=49`$ 或 193。单元宽度为 $`s`$ 或 $`s+1`$。由[有限尺寸比较](../BLOCKS.md)和[开时间读谱](../WINDOWS.md)，通过任一行即推出体积一致的严格正物理隙。实际代入的空间辅助隙分别至少为 0.0144840902 或 0.0001703344。后者需更大的横向尺寸。

**增长率版本。** 令 $`R=1/4`$。若随宽度增加，(1) 所需的统一常数满足

```math
\liminf_{n\to\infty}\frac{b_n\log n}{\sqrt n}
\lt \frac{\pi}{\sqrt{2\log4}},
\tag{2}
```

同样得到体积一致正隙。特别地，只需一个与空间宽度无关的有限比值，再大也可以。还可只要求足够多的平面满足 (1)。证明见第 4 节。

[单时刻判据](../innovations/PLANE.md)可作为 (1) 的充分条件。这里直接假设更弱的时间积分条件。**还没有在 $`r=1`$ 对全模型证明 (1) 满足表中任一行或 (2)。**

## 2. 为什么各层不能同时保留一个很强的信号

全盒的鞅等距将所有中心化实函数同时嵌入一个 Hilbert 空间，其正交分量按独立 Brownian 驱动的链路分组。先做光滑圆柱函数，再按等距连续延伸。设 $`P_i`$ 是投影到第 $`i`$ 个切向平面的分量。通过 (1) 意味着每个来自该平面的单位向量在本组的投影范数至少是

```math
c=(1+b^2)^{-1/2}.
```

固定第一个平面上的中心化单位函数 $`f`$。令 $`f_i=\mathbb E[f\mid X_i]`$，$`p_i=\|f_i\|`$。若 $`p_n=0`$ 则不必估计。否则由空间 Markov 性，$`i\le j`$ 时

```math
\mathbb E[f_i\mid X_j]=f_j,\qquad
1=p_1\ge\cdots\ge p_n\gt0,\qquad
\langle f_i,f_j\rangle=p_j^2 .
```

记 $`g_i=f_i/p_i`$ 在鞅等距下的像，$`x_i=P_i g_i/\|P_i g_i\|`$。这些 $`x_i`$ 互相正交归一，因为切向平面使用不相交的噪声。列矩阵 $`G=(g_i), X=(x_i)`$ 满足

```math
G^*G=K(p),\qquad K(p)_{ij}=\frac{\min(p_i,p_j)}{\max(p_i,p_j)},
\qquad X^*X=I,\qquad \langle g_i,x_i\rangle\ge c.
\tag{3}
```

当单平面噪声比值大于一时，只看两平面允许 $`g_i,g_j`$ 完全相同。若远端仍有很强信号，(3) 会要求许多高度相关的向量分别保留足够大的互相正交分量。这给出新的限制。

## 3. 有限矩阵上界与下界

给定 $`R\in(0,1)`$，记 $`C_n(R)`$ 为满足 (3) 且 $`p_n\ge R`$ 时，抽象向量配置所能达到的最大 $`c`$。这个最大值存在，可以只取 $`2n`$ 维空间。若 (1) 给出的 $`c\gt C_n(R)`$，则每个 $`f`$ 都有 $`p_n\lt R`$，取上确界得最大相关至多 $`R`$。两侧单元层携带的其他变量经过最近切向平面条件独立，故层间结论随之成立。

### 用一个对称正定矩阵排除所有可能的 $`p`$

取正对角矩阵 $`W=\operatorname{diag}(w_i)`$，任意实对称正定矩阵 $`B`$。对 $`GB^{1/2}`$ 与 $`X W B^{-1/2}`$ 用 Hilbert–Schmidt 内积的 Cauchy–Schwarz，

```math
c^2(\operatorname{tr} W)^2
\le \operatorname{tr}(B K(p))\operatorname{tr}(B^{-1}W^2).
\tag{4}
```

若有不同的 $`c_i`$，左端直接替换成 $`(\sum_i w_i c_i)^2`$。

取参考点 $`1=z_1\ge\cdots\ge z_n=R`$。令 $`F_{ij}=-B_{ij}z_j/z_i\ge0`$，$`i\lt j`$。要求这些从小标号流向大标号的权重在所有内部点入流等于出流。于是

```math
\operatorname{tr}(B K(p))\le \operatorname{tr}(B K(z)).
\tag{5}
```

事实上令 $`d_i=\log(p_i/z_i)`$。被减去的非对角项之差是

```math
2\sum_{i\lt j}F_{ij}(e^{d_j-d_i}-1)
\ge2\sum_{i\lt j}F_{ij}(d_j-d_i)
=2(d_n-d_1)\sum_{j\gt1}F_{1j}\ge0.
```

这一步消去了所有未知的传递强度，尤其没有假设不同位置的信号衰减率相同。

### 怎样找到这些矩阵

对固定 $`K\succ0,W\succ0`$，取 $`B=W(W K W)^{-1/2}W`$，(4) 右边的平方根即为 $`G W`$ 的奇异值之和。给定 $`p`$，可以让 $`X`$ 取为任意收缩，另加与 $`G`$ 正交的分量使其成为等距。故先对 $`X`$ 最大化最小对角内积，用双线性极小极大定理引入满足 $`\sum_i w_i=1`$ 的非负权重，即得

```math
C_n(R)=
\max_{p_n\ge R}\min_{w}
\operatorname{tr}\sqrt{W K(p) W}.
```

外层仍要求 $`p`$ 有序且首项为 1。这个表达式对 $`w`$ 凸，对各对数间隔 $`\log(p_i/p_{i+1})`$ 凹。后一项可从

```math
\operatorname{tr}\sqrt{W K W}=
\tfrac12\inf_{B\succ0}
\left[\operatorname{tr}(B K)+\operatorname{tr}(B^{-1}W^2)\right]
```

看出。最优 $`B`$ 是 $`(W^{-1} K^{-1} W^{-1})^{1/2}`$。严格有序时 $`K^{-1}`$ 的二次型是 $`a_1^2+\sum_{i=1}^{n-1}(a_{i+1}-q_i a_i)^2/(1-q_i^2)`$，其中 $`q_i=p_{i+1}/p_i`$，非对角元非正。该类正定矩阵的平方根仍有非正非对角元，因为对正特征值有

```math
\sqrt x=\frac1\pi\int_0^\infty
t^{-1/2}\left(1-\frac{t}{x+t}\right)\,dt ,
```

而加上 $`tI`$ 后的逆逐元非负，可由足够大正标量倍恒等减非负矩阵的几何级数看出。因此可限制到非对角元非正的 $`B`$，其中每个目标对间隔都是凹的。取下确界、再作连续延拓即可。搜索时令内部流量平衡、各对角内积相等。浮点求解仅提供建议值。

### 不依赖求解器的双向证书

[候选表](tests.json)存放整数 $`Z_i=L z_i,\, W_i=L w_i,\, A_i=L B_{ii},\, f_{ij}=L F_{ij}`$，公分母 $`L=10^9`$。构造整数对称矩阵 $`H`$，对角为 $`A_i Z_i^2`$，上三角为 $`-f_{ij} Z_i^2`$。即 $`H=L\operatorname{diag}(Z) B\operatorname{diag}(Z)`$。上界由

```math
\begin{aligned}
L\operatorname{tr}(B K(z))&=\sum A_i-2\sum f_{ij},\\ L\operatorname{tr}(B^{-1} W^2)
&=\frac{[\epsilon]\det(H+\epsilon\operatorname{diag}(Z_i^2 W_i^2))}
{\det H}.
\end{aligned}
```

[检查程序](check.py)在一次项截断多项式上做无分数消元，逐步检查整除和正主子式。

下界取 $`G^*G=K(z)`$，$`Y=G B W^{-1}`$，令 $`h`$ 为 $`Y^*Y`$ 的绝对行和最大值。$`Y/\sqrt h`$ 是收缩，增添正交分量使其成为 $`X`$。这给出

```math
C_n(R)\ge
\frac1{\sqrt h}\min_i\frac{(K(z)B)_{ii}}{w_i}.
```

所有计算可用有理数完成。[区间表](bounds.txt)给出 $`C_n(R)`$ 及对应阈值 $`\sqrt{C_n(R)^{-2}-1}`$ 的上下端点。使用 $`b`$ 时要在阈值下端之下。这里的下界展示了仅用 (3) 所能达到的精度，未把抽象向量当作规范场的真实路径。

## 4. 任意层数的最优增长阶

固定 $`T=\log(1/R)\gt0`$。将 $`K`$ 写成 $`K_{ij}=\exp(-|t_i-t_j|)`$，其中 $`0=t_1\le\cdots\le t_n\le T`$。有

```math
C_n(R)=
\frac{\sqrt{2T}}{\pi}\frac{\log n}{\sqrt n}+O_T(n^{-1/2}).
\tag{6}
```

### 上界

以等权代入 (3)，得到 $`n c\le\operatorname{tr}\sqrt K`$。用周长 $`T`$ 的周期核

```math
Q_{ij}=\frac{e^{-|t_i-t_j|}+e^{-T+|t_i-t_j|}}{1-e^{-T}}.
```

这是实轴正定核 $`e^{-|x|}`$ 的周期化。它的 Fourier 系数为 $`2/[T(1+(2\pi k/T)^2)]`$。置 $`u_i=e^{t_i-T/2}`$、$`v_i=e^{T/2-t_i}`$，则

```math
Q-K=\frac{R}{2(1-R)}
\left[(u+v)(u+v)^t-(u-v)(u-v)^t\right].
```

丢弃正项后用平方根迹的单调性和次可加性，得

```math
\operatorname{tr}\sqrt K
\le \operatorname{tr}\sqrt Q+\sqrt{n(1-R)/2}.
```

次可加性可将两个正矩阵的平方根横向拼接，再用奇异值之和的三角不等式。误差使用 $`|u_i-v_i|\le2\sinh(T/2)`$。

周期核的平方根迹在等距时最大。为证这一点，记等距矩阵为 $`Q_0`$，步长 $`a=T/n`$，记 $`S`$ 为周期平移一位的矩阵。按几何级数求和，

```math
Q_0^{-1}=
\frac{\cosh(a)I-(S+S^t)/2}{\sinh a}.
```

因此 $`B=Q_0^{-1/2}`$ 是循环矩阵且非对角元非正。沿周长向前数 $`k`$ 个间隔的距离，遍历起点时的均值为 $`kT/n`$。周期核在区间 $`[0,T]`$ 上是距离的凸函数。按循环对角线使用 Jensen，得 $`\operatorname{tr}(B Q)\le\operatorname{tr}(B Q_0)`$。用第 3 节变分公式取 $`W=I`$，

```math
\operatorname{tr}\sqrt Q\le
\tfrac12\operatorname{tr}(B Q+B^{-1})\le
\operatorname{tr}\sqrt{Q_0}
=\sum_{k=0}^{n-1}
\frac{\sqrt{\sinh(a)/2}}{\sqrt{\sinh^2(a/2)+\sin^2(\pi k/n)}}.
```

零频为 $`O_T(\sqrt n)`$。其余项省略分母中的 $`\sinh^2(a/2)`$，两侧对称求和。对 $`1\le k\le n/2`$，$`1/\sin(\pi k/n)=n/(\pi k)+O(k/n)`$。这给出 (6) 的上界。也证明了 (2)，因为 $`1/c=\sqrt{1+b^2}`$。

### 同阶构造

取 $`a=T/(n-1)`$ 和等距的开链。用归一化圆周测度，取

```math
x_j(\theta)=e^{i j\theta},\qquad
g_j(\theta)=x_j(\theta)
\sqrt{\frac{\sinh a}{\cosh a-\cos\theta}}.
```

可用满足 $`f(-\theta)=\overline{f(\theta)}`$ 的实 Hilbert 空间。这时 $`x_j`$ 正交归一，$`g_j`$ 的 Gram 矩阵恰为 $`e^{-a|i-j|}`$，对角内积均为

```math
\frac1\pi\int_0^\pi
\sqrt{\frac{\sinh a}{\cosh a-\cos\theta}}\,d\theta
=
\frac{\sqrt{2a}}{\pi}\left(\log(1/a)+O(1)\right).
```

在 $`[0,1]`$ 把分母平方替成 $`(a^2+\theta^2)/2`$ 的相对误差是 $`O(a^2+\theta^2)`$，其积分只贡献 $`O(\sqrt a)`$。其余区间同阶。于是 (6) 下界成立。

## 复现

```bash
python3 -B -S -O check.py
python3 -B -S -O audit.py
python3 -B -O audit.py --numerical
python3 -B design.py /tmp/new_flow_tests.json
python3 -B -S -O check.py /tmp/new_flow_tests.json
```

前两条仅用标准库。[独立验算](audit.py)用分数 Gauss–Jordan 逆逐一复核 18 个较小的区间，并验证空间有限尺寸算术。第三条用 NumPy 与 SciPy 检查极分解、周期上界与等距积分。最后两条另行搜索并验证，可指定任一尚不存在的输出文件。
