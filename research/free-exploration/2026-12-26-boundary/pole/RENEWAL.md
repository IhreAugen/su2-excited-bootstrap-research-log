# 从五阶列和十二步传播推到任意阶

[总览](README.md) · [单步返回](RETURN.md) · [连续传播](POWERS.md) · [自由列](ROOTED.md) · [有理结果](refined.txt) · [第二种递推](confirm.txt)

本页使用[图方程及两个基底之间的恒等式](GRAPH.md)第 1、2 节、[补空间和长波比较](BOUND.md)、[无限体积论证](BAND.md)。旧版标量主控与参数原样保留。以下从头给出新的主控及所需的替换。

**取 $`L\ge8`$，均匀耦合、无外荷、固定格距。** 记

```math
R=3/20,\quad N=76,\quad X=14/5,\quad C=1/40,\quad
\Lambda=76/25,\quad t=r/R .
```

* $`0\le r\le R`$ 时，$`(0,\Lambda]`$ 内的全体物理谱恰为构造出的磁带，在 $`[3-Ct^2,3+Ct^2]`$ 中。有限体积带的维数由图构造和补空间排除推出。无限体积按周期真空的局域极限取同一物理 GNS 表示。
* $`0\lt r\le0.1226`$ 时，无限体积这段谱纯绝对连续。
* $`0\lt r\le0.1017`$ 时，三维周期格带的最低能量在零动量的立方标量，且简单。无限体积谱底由这支在零动量的值给出。后一句是去真空后的谱底，未把动量点当成平方可积的本征向量。

## 1. 原定义和归一

在除去常数的空间令 $`P`$ 取基本面，$`Q`$ 取其余。令 $`Y_0 e_p=W_p`$，$`Y=Y_0+Z`$，$`QZ=Z`$，由
```math
Y_0 S=P B Y,\qquad
(h-3)Z=Q B Y-ZS,\qquad
D(I+J)=(I+J)S
\tag{1}
```
逐阶确定 $`Z,S`$ 和磁响应基底的位移 $`D`$。其中 $`B=2\Pi\Gamma(F,\cdot)`$，$`J`$ 来自[图空间式 (3)](GRAPH.md)。使用 $`R^n`$ 已计入的齐次项。令 $`u_0=1`$，取
```math
\begin{aligned}
u_n&\ge\|hZ_n\|_{1\to v}/6,\qquad y_n\ge\|A hZ_n\|_{1\to v}/6,\quad n\ge1,\\ c_n&\ge\|S_n\|_1,\qquad j_n\ge\|J_n\|_1,\qquad d_n\ge\|D_n\|_1.
\end{aligned}
```
$`A`$ 见[返回引理](RETURN.md)，$`c_0=j_0=d_0=0`$。用[六阶真空表](../../2026-12-26-gap/DRIFT.md)给出的 $`a_n`$ 和此后正卷积，上界 $`b\ge\sum a_n`$ 由有理不等式核对。记
```math
\alpha_1=R/12,\quad \alpha_i=a_i/8\ (i\ge2),\qquad
\alpha=R/12+(b-a_1)/8 .
```
以下星号都在**严格正指标**上卷积，特别是 $`u`$ 的零次项不计入。

## 2. 控制返回和换基

令 $`c_1=d_1=0`$，$`c_2=d_2=71R^2/420`$，沿用[二阶矩阵](GRAPH.md)。此后到 $`N`$ 为止，由第一条方程和[低壳返回](RETURN.md)逐阶取
```math
c_n=3\left(\alpha_1 y_{n-1}
+\sum_{i=2}^{n-1}\alpha_i u_{n-i}+\frac{a_n}{12}\right).
\tag{2}
```
系数三是列范数归一六除以 $`\|W_p\|_v=2`$。用[高壳 Haar 项](RETURN.md)改进[期望递推](GRAPH.md)，各序列从零初值开始，
```math
\begin{aligned}
e_n&=a_n/16+2(a*e)_n,\\ f_n&=\mathbf1_{n\ge2}a_n/64+(\alpha*e)_n+2(a*f)_n,\\ j_n&=32(f_n+(u*f)_n)+(u*e)_n .
\end{aligned}
\tag{3}
```
其中 $`e_n,f_n`$ 分别控制去常数和高壳输入上的真空期望。$`(\alpha*e)_n`$ 中使用逐阶序列 $`\alpha_i`$。总和为奇数的模二闭面链在偶周期不存在，在奇周期上至少需要 $`L^2\ge81`$ 个面。故 $`n\le N`$ 时，$`c_n,j_n,d_n`$ 的奇数阶全部取零，插入两探针也不越界。

令 $`z_n=(j*c)_n+(j*d)_n`$。对于已知位置表的偶阶 $`n\le12`$，取 $`d_n`$ 为[表中 norm](spatial_norms.csv)乘 $`R^n`$，再以 $`\min(c_n,d_n+z_n)`$ 改进 (2)。其余阶取 $`d_n=c_n+z_n`$。这是第三条方程两边分别解出未知系数。程序同时检查 $`d_n\le c_n+z_n`$。表在周期格上可用的条件 $`n+2\lt2L`$ 由 $`14\lt16`$ 保证，见[空间提升](SPACE.md)。

## 3. 从第五阶重新开始计费

令 $`v_n`$ 为[自由列](ROOTED.md)在半径 $`R`$ 的上界。先取 $`u_1=y_1=v_1`$，以 $`\delta_1=0`$ 起步，对 $`2\le n\le5`$，
```math
\begin{aligned}
\delta_n&=\tfrac{24}{5}R\delta_{n-1}
+\tfrac92\sum_{i=2}^{n-1}a_i\delta_{n-i}+\tfrac23(c*u)_n,\\ u_n&=y_n=v_n+\delta_n .
\end{aligned}
\tag{4}
```
这是因为真实图列与自由列之差 $`Z-H_+`$ 的方程右侧为 $`QB(Z-H_+)-ZS`$。末项只需 $`\|(h-3)^{-1}Q\|\le2/3`$。没有把第五阶截断当成图方程的解。

把一步基本面传播与其他来源分开。对所有 $`n\ge2`$ 定义
```math
g_n=5a_n+\tfrac92\sum_{i=2}^{n-1}a_i u_{n-i}
+\tfrac23(c*u)_n .
\tag{5}
```
这是[两列高壳界](RETURN.md)及反馈项。取[四腿传播](POWERS.md)的 $`t_i,l_i`$，设 $`m=12`$。对 $`k=jm+i,\ 0\le i\lt m`$，记
```math
p_k=R^k t_m^j t_i,\qquad
q_k=\begin{cases}
R^k l_k & k\lt m,\\ R^m l_m p_{k-m} & k\ge m .
\end{cases}
```
这里的 $`q_k`$ 是返回投影的传播系数，不是对数真空的范数。由幂的次乘性，并只在最终一段施加返回投影，对 $`n\gt5`$ 取
```math
\begin{aligned}
u_n&=p_{n-5}u_5+\sum_{i=6}^n p_{n-i}g_i,\\ y_n&=q_{n-5}u_5+\sum_{i=6}^n q_{n-i}g_i .
\end{aligned}
\tag{6}
```
确实取 $`hZ_n`$ 后，方程右侧的一次源等于 $`R T_3 hZ_{n-1}`$。从该项一直展开到第一次遇见其余来源或已知的第五阶列，就得到 (6)。式 (5) 中不包含一次源。

## 4. 同时封闭两个无穷和

超过 $`N`$ 时将 (2) 改为 $`c_n=3\sum_{i=1}^n\alpha_i u_{n-i}`$，不再用奇偶消失。式 (3)、(5)、(6) 保持原样，$`d_n=c_n+z_n`$。设
```math
P(z)=\frac{\sum_{i=0}^{m-1} t_i z^i}{1-t_m z^m},
\qquad P(R)=\sum_{k\ge0}p_k .
```
所有使用处检查分母严格为正。在前 $`N`$ 项部分和不超过 $`X,C`$ 的基础上，程序检查
```math
\begin{aligned}
C'&=\sum_{n=1}^N c_n+3\alpha(1+X)
-3\sum_{i\ge1,\ k\ge0,\ i+k\le N}\alpha_i u_k \le C,\\ X'&=\sum_{n=1}^{4}u_n+P(R)(u_5+G_*)\le X,\\ G_*&=(b-a_1)(5+9X/2)+2CX/3-\sum_{n=2}^5g_n .
\end{aligned}
\tag{7}
```
第一行减去完整正卷积在前 $`N`$ 阶已计的部分，第三行减去同一来源序列在第 2 至 5 阶的部分。这些都是标量预算内部的精确前缀。对实际未知量没有用两个上界相减。对更长的部分和归纳时，卷积只用到低于所追加阶数的 $`u_i,c_i`$。由非负性可将传播和延到无穷。所以 $`\sum_{n\ge1}u_n\le X,\ \sum c_n\le C`$。

式 (3) 与换基还给
```math
\begin{aligned}
e&=\frac{b}{16(1-2b)},\qquad
f=\frac{(b-a_1)/64+\alpha e}{1-2b},\\ H_*&=32(1+X)f+Xe\lt1,\qquad
\sum j_n\le H_*,\quad \sum d_n\le M=C\frac{1+H_*}{1-H_*}.
\end{aligned}
```
[有理复算](refined.txt)得到 $`X'\le2.793544,\ C'\le0.023583,\ H_*\le0.380806`$。因此图空间级数在动能图范数收敛，磁探针换基可逆。

## 5. 补空间、极限与最低点

对 $`0\lt\lambda\le\Lambda`$，用[补空间方程](BOUND.md)的余向量 $`w=Qw`$，写成
```math
hw=rT_\lambda hw+
h(h-\lambda)^{-1}Q
\left(\sum_{i\ge2}t^iB_iw-ZY_0^{-1}PBw\right).
```
由 (1) 至 (6) 的绝对界，及 $`\eta=\eta_\Lambda`$，第一项移到左边后逆算子范数至多 $`P(\eta R)`$。括号中前一项经左乘后至多 $`\eta(9/2)(b-a_1)\|hw\|_v`$。后一项用 $`\|hZ\|_{1\to v}\le6X`$、$`\|Y_0^{-1}\|=1/2`$、$`\|(h-3)^{-1}Q\|\le2/3`$。相乘得
```math
\|hw\|_v\le
\eta P(\eta R)\big[\tfrac92(b-a_1)+2X\alpha\big]\|hw\|_v,
\qquad
\eta P(\eta R)\big[\tfrac92(b-a_1)+2X\alpha\big]\lt0.890 .
```
因此补空间没有遗漏本征向量。$`3+C\lt\Lambda`$，半径内都可用[无限格证明](BAND.md)第 1 至 3 节，其中旧切口 $`10/3`$ 换成 $`\Lambda`$，并使用本页的 $`R,X,C,H_*`$。原来在小半径的较高切口仍然有效。

对去除平带，使用[原三动量比较](BAND.md)第 4 节，把求和末阶和下一阶换成 76、77。对最低点用[长波差分](BOUND.md)的式 (5)，位置权已知至十二阶，后续逐项用 $`n^2 d_n/4`$ 至第 76 阶，远尾用 $`77^2(M-\sum_{n=1}^{76}d_n)t^{77}/4`$。在端点检查 $`78^2 t\le77^2`$。两项比较除以 $`r^2`$ 后均单调。前者在 0.1226 的预算小于 0.998224，后者在 0.1017 小于 0.995935。用同样的阶数代入[标量余项](BOUND.md)式 (6) 得
```math
2.9982171035392855\le\Delta_L(0.1017)/\kappa
\le2.9982454282774032 .
```
周期极限也在此区间。$`0.1227`$ 和 $`0.1018`$ 分别超过相应[预算](next-endpoints.txt)，这两个失败不能判定存在平带或发生能级交叉。本文没有把带的收敛域延伸到 $`r=1`$。
