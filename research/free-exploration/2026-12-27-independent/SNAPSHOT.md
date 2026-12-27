# 对照定理　若允许每条边的字母表随体积增长

[本轮结果](../../2026-12-27-independent.md) · [固定精度的两窗判据](OBSERVATION.md) · [常数检查](evidence/windows.txt)

在[原模型](../2026-12-26-gap/DRIFT.md)中固定 $`r\ge0`$。只在时刻 0 和 $`T\gt0`$ 各读一次全体 $`N=3L^3`$ 条边。对每条边使用下述 $`8k^3`$ 个字母，$`k=\lceil64\max(1,r)\sqrt N\rceil`$。两次读数各自作目标群平均，完整物理空间取 $`\lambda=m_L`$，全偶空间取 $`\lambda=\delta_L`$。按[两窗定义](OBSERVATION.md)用单时刻字的归一指示函数构造 $`M,v`$。令 $`\rho_T=\|M-vv^\top\|`$。

**结论。** 对每个 $`T\gt0`$ 和 $`L\ge6`$，

```math
(1-128\lambda/k^2)_+ e^{-T\lambda}
\le \rho_T\le e^{-T\lambda},
\qquad
\lambda\ge \frac{1-\rho_T}{T+128/k^2}.
\tag{1}
```

因此取固定 $`T`$ 时，$`\liminf_L\lambda\gt0`$ 与 $`\limsup_L\rho_T\lt1`$ 等价。证明给出观测误差随体积的显式界。难点依然是估计真实真空两时刻联合律产生的矩阵。

## 1　单格的 Haar 方差

用单位四元数中绝对值最大的坐标及其符号选择八张图之一，平局固定分配。忽略零测边界后，每张图由坐标置换和等距变换化为

```math
x(y)=\frac{(1,y)}{\sqrt{1+|y|^2}},\qquad y\in[-1,1]^3 .
```

每轴等分成 $`k`$ 份。图中度量为 $`g=(I-yy^\top/(1+|y|^2))/(1+|y|^2)\le I`$，体积密度正比于 $`(1+|y|^2)^{-2}`$，最大最小比不超过 16。均匀小立方的 Neumann 方差常数为 $`4/(\pi^2 k^2)`$，由一维余弦基和乘积展开得到。用平坦均值作试探常数，方差分子乘密度上界，梯度积分除以密度下界，且 $`g^{-1}\ge I`$。故单格的条件 Haar 方差常数至多 $`64/(\pi^2k^2)\le8/k^2`$。

完整字对应乘积格 $`C`$。条件 Haar 仍为乘积，逐个取条件方差、用 Jensen 控制平均后的梯度即可张量化。对格内归一 Haar $`\nu_C`$，

```math
\operatorname{Var}_{\nu_C} h\le C_0\int|\nabla h|^2\,d\nu_C,
\qquad C_0=8/k^2 .
\tag{2}
```

## 2　真空权重带来的误差

写 $`F=\log\Omega`$，按 $`h_{\rm el}=-\Delta/4`$ 的约定，

```math
\Delta F=-4(E_0+rW)-|\nabla F|^2.
```

在 $`|\nabla F|^2`$ 的最大点，Bochner 公式和单位三球乘积上的 $`\operatorname{Ric}=2g`$ 给

```math
0\ge\tfrac12\Delta|\nabla F|^2
=\|\nabla^2 F\|^2+2|\nabla F|^2-4r\langle\nabla F,\nabla W\rangle .
```

每条边接触四个半迹，每个对此边的梯度至多为 1。于是 $`\|\nabla F\|_\infty\le8r\sqrt N=:B`$，$`\theta=C_0B^2\le1/8`$。

在一个乘积格内，令 $`a=\mathbb E_\mu[f\mid C]`$，$`u=(f-a)\Omega`$。以下范数、内积均取 $`\nu_C`$。有 $`u\perp\Omega`$，但它未必正交于 1。把常数 1 向 $`\Omega^\perp`$ 投影，用 (2) 得

```math
|\langle u,1\rangle|^2
\le\|u\|_2^2\frac{\operatorname{Var}_{\nu_C}\Omega}{\|\Omega\|_2^2}
\le\theta\|u\|_2^2 .
```

再对 $`u`$ 用 (2)，由 $`\nabla u=\Omega\nabla f+u\nabla F`$ 得

```math
(\sqrt{1-\theta}-\sqrt\theta)\|u\|_2
\le \sqrt{C_0}\|\Omega\nabla f\|_2.
```

左边系数大于 $`1/2`$。乘回各格 Haar 质量并对所有格求和，对光滑函数有

```math
\|f-\mathbb E_\mu[f\mid Y]\|_\mu^2
\le4C_0\int|\nabla f|^2\,d\mu
\le \frac{128}{k^2}\langle f,Df\rangle_\mu .
\tag{3}
```

整个论证只在条件 Haar 中作张量化。真实真空在同一格中仍然可以有关联。

## 3　由方差到矩阵

取 $`Df=\lambda f`$，$`\|f\|_\mu=1`$，令 $`w=\mathbb E_\mu[f\mid Y]`$。由 (3)，$`\|w\|_\mu^2\ge1-128\lambda/k^2`$。若 $`w\ne0`$，归一化后作为记录向量，其目标群投影与 $`f`$ 的内积为 $`\|w\|_\mu`$。在 $`e^{-TD}`$ 中保留这个本征方向，得到 (1) 的下界。$`w=0`$ 时下界平凡。上界由投影收缩得到。最后用 $`1-e^{-T\lambda}\le T\lambda`$ 即得 (1) 的反向估计。

在 $`L=6,r=1`$，$`k=1630`$。每边字母表含 34645976000 个元素，每次全构型读数的字数为其 648 次方。这个对照分离了两项要求。允许全边和随体积提高的分辨率时，单时刻方差估计已经足够。若坚持每边固定精度，还要允许遗漏整块边，则需要[原来的条件桥](../2026-12-26-boundary/reveal/WINDOW.md)或其他额外结构。
