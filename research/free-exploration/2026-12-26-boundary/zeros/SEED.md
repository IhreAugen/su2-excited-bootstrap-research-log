# 起始圆盘不需要数第一能带

[热迹判据](README.md) · [顶点范数的定义与融合](../../2026-12-25-local-gap/PROOF.md) · [实轴漂移证明](../../2026-12-26-gap/DRIFT.md)

**引理。** 原三维周期格上，$`|z|\le a\lt3/16`$。在无外荷 Gauss 空间，存在一个代数单重的本征值 $`E(z)`$。其余谱满足

```math
\operatorname{Re}(\lambda-E(z))\ge 3\sqrt{1-16a/3}.
\tag{1}
```

这里的单重性只指从 Haar 常数出发的真空。没有假设低能带个数。由热半群的谱映射，(1) 即[比较定理](README.md)所需的 $`2U-U_2\ge g_a`$。

## 1. 复的非消失本征函数

在顶点不变张量的复射影范数、按自旋块取一范数和下工作。对空间平移及全立方不变的 $`F`$ 取

```math
q(F)=\frac{2}{3N}\sum_\sigma \widetilde E_\sigma\|F_\sigma\|_v,
```

```math
\widetilde E_\sigma=\sum_e w_{j_e},\quad
w_0=0,\quad w_{1/2}=3/4,\quad w_j=2j(j+1)/3\ (j\ge1).
```

$`N=3L^3`$，$`\Pi`$ 去 Haar 常数，$`2\Gamma(F,u)=(hF)u+Fhu-h(Fu)`$，此处是复双线性形式。按[逐边融合](../../2026-12-25-local-gap/PROOF.md)的证明，Clebsch–Gordan 投影的平方范数用 Hermitian 内积，旋量乘积本身用张量积，故对复系数同样有

```math
\|\Gamma(F,u)\|_v\le q(F)\|hu\|_v,\qquad
q(h^{-1}\Pi\Gamma(F,G))\le q(F)q(G).
```

第二式还要求 $`G`$ 具有相同空间对称性。可直接从固定边的估计 $`(2/3)w_jw_k`$ 得到，第一式最后用 $`\widetilde E\le E`$，第二式对输出用 $`\widetilde E/E\le1`$。$`q(V/3)=4/3`$。令 $`b=(1-\sqrt{1-16a/3})/2`$，则 $`4a/3+b^2=b`$，$`2b\lt1`$。在无常数对称空间的闭 $`b`$ 球作收缩

```math
F\longmapsto zV/3+h^{-1}\Pi\Gamma(F,F).
```

固定体积时 $`E\le3\widetilde E/2`$，迭代极限控制动能图范数和一致范数。乘法次可乘，乘积法则及上式保证指数函数的图范数极限，故 $`H(z)e^F=E(z)e^F`$，$`E(z)=-\int\Gamma(F,F)\,dU`$。迭代在略大圆盘上也收缩，解解析。$`e^F`$ 在整个构型空间逐点不为零，椭圆正则性给出光滑性。复耦合时没有使用正性。

## 2. 其他谱点

取任何与 $`e^F`$ 不成比例的物理本征函数，除以 $`e^F`$ 再去 Haar 常数得到 $`u\ne0`$。光滑性使所用 Fourier 范数有限。具体地，在固定有限边数，次数不超过 $`k`$ 的标记个数、表示维数乘积及不变张量重数乘积仅按 $`k`$ 的多项式增长，按正交基展开的射影范数也只有这个损失。任意阶 Sobolev 范数有限足以求和。于是

```math
(h-(\lambda-E(z)))u=2\Pi\Gamma(F,u).
```

每个非空物理标记有 $`E_\sigma\ge3`$。若 $`\operatorname{Re}(\lambda-E(z))\lt 3(1-2b)`$，则每个非空块的乘子模严格大于 $`2b E_\sigma`$，与右端总范数不超过 $`2b\|hu\|_v`$ 矛盾。真空孤立小圆上的 Riesz 投影沿从零到 $`z`$ 的路径连续，秩恒等于原点的 1，因此也没有真空的非平凡 Jordan 块。非零半群谱点的广义本征空间有限维，和所有正时间传播对易，在其上是有限维矩阵指数，故 (1) 给出的实部间隔确实控制模的比值。

## 3. 只用正实轴附近的区域

若需避开负耦合区域，取 $`0\lt c\lt a\lt3/16`$。在 $`|z-c|\le a-c`$ 上同一引理成立。把[复合映射](README.md)改成

```math
\phi(w)=c+(s-c)\frac{\operatorname{atanh}(u w)}{\operatorname{atanh}(u)},\quad
b=\frac1u\tanh\left(\frac{a-c}{s-c}\operatorname{atanh}(u)\right).
```

此映射左右对称，可能仍访问负实部。要使整个像落在正实轴附近，可直接使用

```math
\phi(w)=c-(s-c)\frac{\log(1-u w)}{-\log(1-u)},\qquad
b=\frac{1-(1-u)^{(a-c)/(s-c)}}{u}.
```

两式在 $`w=1`$ 都给 $`s`$，而第二式在 $`|w|\le b`$ 上满足 $`|\phi-c|\le a-c`$。取 $`uR=(1+u)/2`$，送 $`u\uparrow1`$，第二式的实部下界趋向 $`c`$，上界趋向 $`s`$，虚部一致趋向零。故包含 $`[c,s]`$ 的任意固定开邻域都可以用固定的两个圆夹住。圆域很窄时 (1) 向外传递的比例会很小，但只要宽度固定，比例就不依赖体积。
