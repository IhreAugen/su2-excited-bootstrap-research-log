# 同一通量的第二个能量能降到哪里

[研究记录](../../../2026-12-26-boundary.md) · [揭示链路](README.md) · [三个符号](SIGNS.md) · [先前的四分之一界](../flux/UNWIND.md)

令 $`\delta`$ 表示零通量去真空后的物理隙。任取一个非零通量 $`b`$，令 $`\lambda\le\nu`$ 是其中最小的两个物理能量，减去真空能，按重数计。**若 $`\lambda/\delta\to0`$，则 $`\liminf\nu/\delta\ge1`$。** 因此在相对中性隙很低的位置，即使出现了一个绕行慢模，该扇区内的第二个独立慢模也受排除。结论逐点使用同一耦合的中性隙。

以下只用真空变换、扩散二次型和通量的实符号性质。取 $`\mu=\Omega^2 dU`$，$`\mathcal E(g)=\tfrac14\int|\nabla g|^2d\mu`$，写 $`\mathbb E`$ 表示 $`\mu`$ 平均。规范不变实函数空间上作全部运算。两个同通量函数的积和一个通量函数的绝对值都中性。中性函数的方差至多其能量除以 $`\delta`$。

## 1. 一个有限维数的估计

同一通量内任取 $`k`$ 个正交归一的实函数 $`f_i`$，写成列向量 $`v`$。有

```math
\sum_{i=1}^k\mathcal E(f_i)\ge\frac{k-1}{2}\delta .
\tag{1}
```

考虑中性实矩阵函数 $`A=vv^\top/|v|`$，在零点延拓为零。其 Hilbert–Schmidt 范数是 $`|v|`$。对任意 Hilbert–Schmidt 单位矩阵 $`B`$，

```math
|\langle B,\mathbb E A\rangle|
 \le\mathbb E |Bv|\le(\mathbb E|Bv|^2)^{1/2}=1.
```

因此 $`\mathbb E\|A-\mathbb E A\|_{HS}^2\ge k-1`$。在 $`v\ne0`$ 处，把向量变分 $`w`$ 沿 $`v`$ 和垂直于 $`v`$ 分成两部分，得到

```math
\|dA[w]\|_{HS}^2=|w_\parallel|^2+2|w_\perp|^2.
```

映射全局 Lipschitz，且零水平集上的弱导数几乎处处为零。逐分量应用中性 Poincaré 不等式便得 (1)。特别地 $`\lambda+\nu\ge\delta/2`$，其中 $`\nu\ge\delta/4`$ 与[复平方证明](../flux/UNWIND.md)相容。对 $`k`$ 个最低态，(1) 还给第 $`k`$ 个能量至少 $`(k-1)\delta/(2k)`$。

在只有一个实符号对合的一般扩散中，(1) 对每个 $`k\ge2`$ 都可以取等。取单位球面 $`S^{k-1}`$ 的均匀测度和对径变换，生成元 $`-\Delta`$，坐标函数的能量为 $`k-1`$（归一化后），第一个非常数偶球谐能量为 $`2k`$。所以要改进第二个态的界，需要用到第一个态很低这一额外条件或模型本身的结构。

## 2. 把第一个态做成有界符号

令 $`f`$ 是归一的第一实本征函数，$`g`$ 是同一通量中任意归一且与 $`f`$ 正交的实函数。以下估计也适用于只知道 $`\mathcal E(f)=\lambda`$ 的试探函数。设 $`0\le\epsilon=\lambda/\delta\le1`$。由 $`|f|`$ 中性，

```math
\mathbb E|f|\ge\sqrt{1-\epsilon},\qquad
\mathbb E(|f|-1)^2\le u^2,\qquad
u=\sqrt{2(1-\sqrt{1-\epsilon})}.
```

截断 $`s=\max(-1,\min(2f,1))`$ 保留相同通量，满足

```math
\mathcal E(s)\le4\lambda,\qquad
\|s-f\|_2\le u,\qquad
\mathbb E(1-s^2)\le4u^2.
\tag{2}
```

第二式用 $`|\min(2x,1)-x|\le|x-1|`$，$`x\ge0`$。第三式只在 $`|f|\le1/2`$ 时需要估计。

直接把 $`sg`$ 送入中性不等式会出现 $`\int g^2|\nabla s|^2d\mu`$。即使 $`\|g\|_2=1`$，它也可能专门在符号过零时取大值。只把 $`g`$ 截短又可能丢失大部分平方范数。

## 3. 同时保留大值部分

取 $`1\le A\lt B`$，让角度在 $`[A,B]`$ 的对数尺度上从零匀速变到 $`\pi/2`$。置

```math
\begin{aligned}
c&=\frac{\pi}{2\log(B/A)},\qquad
\theta(x)=\min(\pi/2,\max(0,c\log(x/A))),\quad\theta(0)=0,\\ U(z)&=z\cos\theta(|z|),\qquad
V(z)=|z|\sin\theta(|z|).
\end{aligned}
```

$`U`$ 是奇函数，$`V`$ 为偶。保留中性向量 $`(sU(g),V(g))`$。这里 $`|U|\le B`$，同时

```math
U^2+V^2=z^2,\qquad (U')^2+(V')^2\le1+c^2.
```

第一式意味着大值只是移到了第二个分量。第二式来自极坐标的径向、角向导数正交。两式和 (2) 给

```math
\begin{aligned}
\mathbb E[s^2 U(g)^2+V(g)^2]&\ge 1-4B^2u^2,\\ |\mathbb E[sU(g)]|&\le u+A^{-1},\qquad
|\mathbb EV(g)|\le A^{-1},\\ \sqrt{\mathcal E(sU(g))+\mathcal E(V(g))}
 &\le\sqrt{1+c^2}\sqrt{\mathcal E(g)}+2B\sqrt\lambda .
\end{aligned}
```

第二行用 $`\mathbb E fg=0`$ 和 $`\mathbb E[|g|\mathbf1_{|g|\ge A}]\le1/A`$。第三行是向量梯度的三角不等式，无需 $`g`$ 的高阶矩。Lipschitz 复合和有界因子的乘积均属于形式域。

取 $`g`$ 为第二本征函数，逐分量应用中性隙，得到可直接计算的式子，其中 $`x_+=\max(x,0)`$，

```math
\boxed{\displaystyle
\frac{\nu}{\delta}\ \ge\
\frac{\left(\sqrt{[1-4B^2u^2-(u+A^{-1})^2-A^{-2}]_+}
             -2B\sqrt{\epsilon}\right)_+^2}{1+c^2}.}
\tag{3}
```

只需 $`A\to\infty`$，$`B/A\to\infty`$，$`B\sqrt\epsilon\to0`$。例如 $`D=\log(1/\epsilon)`$ 充分大时，取 $`A=D^2`$，$`B=\epsilon^{-1/2}D^{-3}`$，则

```math
\frac{\nu}{\delta}\ge1-\frac{\pi^2+o(1)}{D^2}.
\tag{4}
```

这里 $`u^2\le2\epsilon`$，$`\log(B/A)=D/2-5\log D`$。该估计没有给出第一个态的正下界。下一页将它用于[整个低能空间与跨时间关联](SIGNS.md)。
