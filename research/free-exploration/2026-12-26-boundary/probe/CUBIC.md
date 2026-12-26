# 三阶和规则及双时刻观测的上下界

[定义和二阶导数](KINETIC.md) · [四元数表示核验](moments.py) · [核验输出](moments.txt) · [路径实验](SAMPLE.md)

## 1. 公式

沿用前页的 $`n=1,2,3`$ 和不立即返回的路径平均。令 $`C_n(s)=\mathbb E\overline{A_P(s,0)}`$。下式同时适用于真空和完整周长 $`T`$ 的热迹。记 $`w=\langle V\rangle/N`$、$`\mu=3n/4`$，以及

```math
z_0=k,\quad z_1=(k-j/2)/5,\quad z_2=(k-j-c/2)/25,\quad
\kappa_n=n k+2\sum_{d=1}^{n-1}(n-d)z_d .
```

这里 $`k,j,c`$ 由[二阶公式 (5)](KINETIC.md)定义。在真空中 $`j=c=0`$。取

```math
b_n=n(n-1)k-2\sum_{d=1}^{n-1}(n-d)(3d-n)z_d .
```

则有

```math
-C_n'''(0+)=
\mu^3+(3\mu-n)\kappa_n+b_n+\tfrac32r\eta_n w .
\tag{1}
```

特别地 $`b_1=0,b_2=2k-2z_1,b_3=6k-6z_2`$。记 $`K_n(s)=2(C_n(s)-e^{-\mu s})/(\eta_n s^2)`$。取真空时，

```math
K_n(s)=k-\frac{s}{3}
\left[\left(3\mu-n+\frac{b_n}{\eta_n k}\right)k+\tfrac32 r w\right]+O_L(s^2),
\qquad \frac{b_n}{\eta_n k}=0,\ \frac23,\ \frac{144}{97} .
\tag{2}
```

表中商按线性公式延拓至 $`k=0`$。即使时间步很小，长路径也比单边有更大的线性偏差。有限温度则按 (1) 使用 $`\kappa_n/\eta_n`$ 作截距。

## 2. 三次展开

先取一个实的归一化能量本征向量 $`\psi`$，能量 $`E`$。令 $`H'=H-E`$。用二阶证明的二维辅助表示，置

```math
R=\tfrac12\sum_a T_a X_a,\qquad
\mathcal T=\tfrac12\operatorname{Tr}_2 .
```

在 $`\psi`$ 的期望下三次矩为 $`\mathcal T(H'+\mu+R)^3`$。这从热迹中把较长一段的起点放在该本征态直接得到，有限格可逐项微分。确实，乘法光滑，任意固定阶能量矩受椭圆估计和两端热迹控制。或对能量差取幂后用两端的能量幂和界，在 $`0\le s\le T/2`$ 分能量差的正负处理。负差部分保留至少 $`T/2`$ 的初态 Boltzmann 权，终态能量幂不超过初态能量移正后的同次幂。

只保留不被 $`H'\psi=0`$ 及辅助迹消去的项，除去 $`\mu^3+3\mu\langle K_P\rangle`$ 后余

```math
\left\langle\mathcal T R^3\right\rangle
+\tfrac12\left\langle\mathcal T [R,[H,R]]\right\rangle .
\tag{3}
```

在[前缀坐标](CONTROL.md)中记 $`J_j`$ 为只左乘第 $`j`$ 个前缀的三方向导数，$`Y_i=\sum_{j\ge i}J_j`$ 是只转动第 $`i`$ 条边的输运标架。故 $`X=\sum_iY_i=\sum_j jJ_j`$。利用 $`\mathcal T(T_aT_bT_c)=-\epsilon_{abc}`$ 以及右不变导数的负号，

```math
\mathcal T R^3
=\frac14\sum_{i,j}(2j-1)Y_i\cdot Y_j .
```

把导数分部积分到两侧。路径反向时，所有导数按相反顺序排列，另同乘一个共同正交变换与负号。在二次型中平均正反两向，$`2j-1`$ 因此可换为 $`n`$，得到 $`-n\kappa_n`$。这一步用的是路径平均包含反向。

对第二项，有

```math
\tfrac12\mathcal T [R,[H,R]]
=\tfrac18\sum_a[X_a,[X_a,H]] .
```

磁势给出乘法 $`rK_P V/2`$，其中 $`K_P`$ 只对 $`V`$ 求导。$`V`$ 本身为物理函数，故即使热迹含带荷态，仍可用前页 (2) 得平均为 $`r\eta_n hV/(2N)`$，再由 $`hV=3V`$ 得最后一项。

动能只需保留路径边。它是 $`-\tfrac14\sum_{j,l}\min(j,l)J_j\cdot J_l`$。对 $`J_j\cdot J_l`$ 两次取 $`X_a`$ 括号并对方向求和，结果乘 $`-8(j-l)^2`$，因为每个三向量受旋转速度分别为 $`2j,2l`$ 的相对转动。也可直接用 $`[J_{j,a},J_{l,b}]=-2\delta_{jl}\epsilon_{abc}J_{j,c}`$ 展开。故动能的贡献为

```math
\frac14\sum_{j,l}\min(j,l)(j-l)^2J_j\cdot J_l
=\frac14\sum_{i,q} B_{iq}Y_i\cdot Y_q ,
```

```math
B_{ii}=-2(i-1),\qquad B_{i,i+d}=B_{i+d,i}=2d+1-2i\quad(d\ge1).
```

第二式只用 $`J_j=Y_j-Y_{j+1}`$，末尾取零。积分后 $`Y_i\cdot Y_{i+d}/4`$ 的平均为 $`-z_d`$，对 $`i`$ 求和正好是 $`b_n`$。这证明 (1)。[表示程序](moments.py)在完整及部分前缀承载基本表示的张量积上，用有理数直接相乘检查 (3) 的两个动能多项式。最初检查把分部积分后的负号提前放进了算符等式，长度 2 的直接乘法即失败。现将算符的正号和积分后的负号分开，并以自由热迹的能量差矩另行核验。

## 3. 真空时不用截断泰勒级数

设 $`\kappa=\eta_n k\gt0`$，$`u=-n\kappa+b_n+3r\eta_n w/2`$。由于开放路径端点不同，真空中 $`C_n(s)`$ 是一个概率测度的 Laplace 变换。该测度的均值、方差和三阶中心矩分别为 $`\mu,\kappa,u`$。由[端点 Casimir 界](../SEPARATOR.md)支撑在 $`[d,\infty)`$，单边取 $`d=3/14`$，两步和三步取 $`d=1/4`$，因后两种端点不相邻。若 $`\kappa=0`$，直接有 $`C_n(s)=e^{-\mu s}`$。

定义对称矩阵

```math
J=\begin{pmatrix}\mu&\sqrt\kappa\\ \sqrt\kappa&\mu+u/\kappa\end{pmatrix},
\qquad v=\mu+\frac{\kappa}{\mu-d}.
```

对一切 $`s\ge0`$，

```math
(e^{-sJ})_{11}\le C_n(s)
\le\frac{v-\mu}{v-d}e^{-sd}+\frac{\mu-d}{v-d}e^{-sv}.
\tag{4}
```

左边来自用 $`1,(\lambda-\mu)/\sqrt\kappa`$ 压缩乘法 $`\lambda`$，故 $`J\ge dI`$。其第一坐标上的谱测度到三阶与原测度相同，可以直接乘矩阵验证。在两个互异特征值处同时匹配函数和导数的三次 Hermite 插值是下界，因为四阶导数非负，误差含两处距离的平方。右边在 $`d,v`$ 两点有匹配前二阶矩的正权。匹配 $`d`$ 处的值以及 $`v`$ 处值和导数，二次插值是上界，误差为三阶导数乘 $`(\lambda-d)(\lambda-v)^2/6`$。这给 (4)。这些界控制的是一段开放线的平均值。两段中性历史之间的连通关联仍有自己的长时间问题。

```bash
python3 -BOS moments.py
```
