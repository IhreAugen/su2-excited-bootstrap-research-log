# 多点累积量的空间指数可以与阶数无关

[变量及时间切口](CONTACTS.md) · [顶点共轭](INVARIANT.md) · [接回原格](MANY.md) · [算术](many.py)

沿用[多接触设置](CONTACTS.md)，所有体积有限，$`m\ge2`$。对于开边、平行方格及它们的混合，成立

```math
\boxed{|\kappa_m|\le (1000m)^m e^{-(U+S)/25}2^{-D/3}.}
\tag{1}
```

这里 $`D`$ 是同一背景子图上锚点直径。关键在于选择距离最远的两个变量后，余下的变量可在小复源下同时加入。只在局部求源的导数，不需要在耦合一处对整个磁势作小参数展开。

## 1. 先在有限张量积上做 Poisson 比较

固定时间长度、步数、图和自由 Haar 两端。以下 $`\nu\propto e^{-\Phi}`$ 为[横档增量分布](INCREMENTS.md)，增量坐标按横向顶点、步数和三维分量编号，记 $`A=-\Delta+\nabla\Phi\cdot\nabla`$。只取充分细的时间网格。[增量导数](WALKS.md)的绝对行和界给

```math
(1-8\beta)I\le\Phi''\le (1+8\beta)I,\qquad \beta=0.099.
\tag{2}
```

确实，$`I-\Phi''`$ 的每个三维块范数受该页 (3) 的非负核控制，时间和至多 $`\beta`$，空间行和至多八。给定其他顶点时，单点 Hessian 下界为 $`1-4\beta`$。

设 $`F_a`$ 是各变量给定增量的均值，$`|F_a|\le1`$，$`\|\nabla F_a\|_\infty\le L_a=10^4\sqrt{1+u_a}`$，见[条件导数](CONTACTS.md) (3)。每项只用其投影支撑上的坐标，支撑在横向图上的直径至多二。令 1、2 是锚点距离最远的两项，

```math
V=\sum_{a=3}^m z_a F_a,\qquad
|z_a|\le (1000 m L_a)^{-1},\qquad
\nu_z(f)=\nu(e^V f)/\nu(e^V).
```

当 $`m=2`$ 时 $`V=0`$。有 $`\sum |z_a| L_a\le\varepsilon=1/1000`$。因 $`|e^V-1|\le\varepsilon/(1-\varepsilon)`$，分母非零且归一化密度的模至多二。这里的复积分只用作解析函数。

记 $`Q`$ 为去掉 $`\nu`$ 均值，$`A_z=A-\nabla V\cdot\nabla`$。可解

```math
A_z u=F_1-\nu_z(F_1),\qquad \nu(u)=0.
\tag{3}
```

事实上 (2) 给普通 Poincaré 常数至多 $`1/(1-8\beta)`$，可用[同步收缩积分](INCREMENTS.md)。故在零均值空间有 $`\|\nabla A^{-1}\|\le(1-8\beta)^{-1/2}`$。先解

```math
[I-Q(\nabla V\cdot\nabla)A^{-1}]A u=Q F_1 .
```

括号中被减算子的范数至多 $`\varepsilon/\sqrt{1-8\beta}\lt1`$，Neumann 级数成立。余下的差是常数，按 $`\nu_z`$ 分部积分确定该常数，即得 (3)。

这里的算符与分部积分可以直接在有限网格上处理。具体地，$`\Phi-|y|^2/2`$ 有界且一、二阶导数有界，普通与加权 Gaussian 的 $`L^2`$ 范数等价。标准 Gaussian 算符 $`A_0=-\Delta+y\cdot\nabla`$ 在 Hermite 基上对角，有限多项式为图核心；平滑截断多项式给紧支撑图核心。梯度项对 $`A_0`$ 的相对界可任意小，因 $`\|\nabla f\|_2^2=\langle f,A_0 f\rangle`$ 在标准 Gaussian 下成立。故在同一域上图范数等价，且 $`A+c`$ 在充分大的 $`c`$ 时由 Neumann 级数满射。结合对称性即得自伴性。分部积分给

```math
\|Au\|_2^2=\|\nabla^2u\|_2^2+\langle\nabla u,\Phi''\nabla u\rangle .
```

先在紧支撑光滑核心使用，再取图极限，故 $`\nabla u`$ 及其弱一阶导数均在 $`L^2(\nu)`$。有限网格的 $`F_a`$ 光滑且导数有界，由紧群上的有限步传播、指数映射的导数积分和正分母的统一下界可见。这足以将 (3) 的弱导数方程与一阶 Sobolev 函数配对。以下所有范数都取实正测度 $`\nu`$ 的复 Hilbert 范数。

## 2. 带空间权的强制性

令 $`B`$ 在顶点 $`i`$ 的全部坐标上乘 $`2^{\operatorname{dist}(i,\operatorname{supp}F_1)}`$，支撑这里取所列投影顶点，即使条件函数恰为常数也不缩小。记 $`w=\nabla u,\ v=B w,\ X=\|\nabla v\|_2,\ Y=\|v\|_2`$。

原分布及各条件均值都在逐顶点同时共轭所有时间增量时不变。该对称性与 (3) 的构造对易，故 $`u`$ 也不变。由[梯度的条件零均值](WALKS.md)，实虚部各自满足

```math
X^2\ge (1-4\beta)Y^2.
```

邻点空间权比至多二，故 $`B(I-\Phi'')B^{-1}`$ 的绝对块行和与列和均至多 $`12\beta`$。由此

```math
\begin{aligned}
\operatorname{Re}\langle v,(A+B\Phi''B^{-1})v\rangle
&\ge X^2+(1-12\beta)Y^2\\ &\ge \tfrac12 X^2+0.114Y^2 .
\end{aligned}
\tag{4}
```

要求控制的扰动有两项，复漂移的贡献模至多 $`\varepsilon X Y`$。第二项 $`B V'' B^{-1}`$ 可只用源的一阶导数估计。设 $`P`$ 是一个源 $`F_a`$ 的坐标支撑投影，$`h=P B v,\ k=P B^{-1}v`$。令 $`\delta_\nu=\nabla^*`$。一次分部积分给

```math
|\langle h,F_a'' k\rangle|
\le L_a\left(\|\delta_\nu h\|_2\|k\|_2+
                    \|h\|_2\|\nabla k\|_2\right).
```

再分部积分一次，

```math
\|\delta_\nu h\|_2^2
=\sum_{i,j}\int\partial_i\overline{h_j}\,\partial_j h_i\,d\nu
  +\langle h,\Phi'' h\rangle
\le\|\nabla h\|_2^2+2\|h\|_2^2 .
```

每项都有一个 $`B`$ 和一个逆权。支撑内的最大比至多四，故第二项的总贡献模至多 $`4\varepsilon(2X+\sqrt2Y)Y`$。这个做法避免了直接对所有二阶导数逐个求和。

将 (3) 求导再乘权，左侧是 (4) 的算符减去这两个扰动。由 $`2XY\le X^2+Y^2`$，其实部至少 $`0.1Y^2`$。右边与 $`v`$ 的配对模至多 $`L_1Y`$。故 $`Y\le10 L_1`$，与空间体积和虚时间长度无关。

## 3. 从两个最远端点取混合导数

用 (3) 对复积分分部积分。协方差是双线性的，等号中不作复共轭。两投影支撑距离至少 $`D-4`$，所以

```math
|\operatorname{Cov}_{\nu_z}(F_1,F_2)|
=|\nu_z(\nabla u\cdot\nabla F_2)|
\le20 L_1 L_2\,2^{4-D}.
```

在多圆盘内，协方差由有界函数的积分商给出，是全纯的。每个其余源取一次导数，在零处恰给所有 $`F_a`$ 的联合累积量。这可以直接把两端也加源，再对对数配分函数求导。各下标只用一次，因此由[条件矩分解](CONTACTS.md)，该累积量等于原变量的联合累积量。Cauchy 不等式给

```math
|\kappa_m|\le 320 L_1L_2\,2^{-D}
 \prod_{a=3}^m(1000m L_a)
\le(10^7m)^m\,2^{-D}\prod_{a=1}^m\sqrt{1+u_a}.
```

在固定图上，按[多接触的矩极限](CONTACTS.md)取网格趋零及两端留白趋于无穷。只需各有限矩收敛，无须对复测度交换极限和求导。

取此式三分之一次方与[时间切口界](CONTACTS.md) (2) 三分之二次方。用 $`T_m\le(2m)^m`$、$`S\le U+G`$、$`(1+u)^{1/6}e^{-u/300}\le2`$，前常数逐项至多 $`1000m`$。这就给出 (1)。
