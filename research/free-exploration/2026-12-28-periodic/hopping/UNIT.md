# 耦合为一时，允许沿整圈反复换边

[总览](README.md) · [分段恒等式](CUT.md) · [范数来源](../frequency/NORMS.md) · [有理验证](unit.py) · [证书输出](unit.txt)

## 1. 取哪些项

取 $`r=1,L\ge6`$。依次加倍三个空间方向，在每个方向的[环形公式](CUT.md)中，把每个开段限制为下列两种之一。

- 一层，段内没有事件或恰有两个横向面事件。
- 两层，内部夹层恰有四次纵向面事件，无横向面事件。

这些限制作用于**归一化协方差的完整系数**，保留分母与端点扣除。每圈至少有 $`\lceil L/2\rceil`$ 个简单夹层。这个选取可以在每个有限 $`L`$ 先作多元 Taylor 投影，再代入 1，定义为 $`S_L`$。其定义只用有限个导数，不要求真空级数在 1 处收敛。所有 $`2L`$ 和 $`2L+2`$ 阶系数均已包括，另含任意多次被简单夹层隔开的修正。一个单层内的四次横向插入、内部夹层六次、相邻两个内部夹层均达四次、没有足够简单夹层等情形均未包括。

以横截面格点数 $`N`$、动量 $`q`$ 记这一步的有限周期。设
```math
B_1=K+C+K^2 F(q),\qquad
B_2=D+6G_\omega+K^3 V(q).
```
$`F,V`$ 各为六正则无向图的 Fourier 矩阵，$`K,C,D,G_\omega`$ 作用在长度上，省略了张量恒等。由[夹层展开 (2)](CUT.md)，$`S_L`$ 是下式在三次加倍上的和
```math
\frac1{3N}\sum_q\int_{\mathbb R}
 [s^L]\sum_{k\ge2}\frac1k\operatorname{Tr}(s B_1+s^2B_2)^k
\,\frac{d\omega}{2\pi}.
\tag{1}
```
此处无需将有限横截面换成无限格。

## 2. 所有周期的上界

取实频率下一致上界
```math
B=0.006287344,\quad c=0.000130,\quad d=0.00000477,\quad g_*=0.000002945
```
依次控制 $`\|K\|,\|C\|_{\rm HS},\|D\|_{\rm HS},6\operatorname{Tr}G_\omega`$。由[零频主谱](../defect/CERTIFICATE.md)和[三时间差估计](../frequency/NORMS.md)可用这些常数。令
```math
M_1=B+c+6B^2,\qquad M_2=d+g_*+6B^3.
```
显然 $`\|B_j\|\le M_j`$。再令
```math
h^2=\int_{\mathbb R}\frac{1}{14^2(9+\omega^2)^2}\frac{d\omega}{2\pi}
=\frac1{14^2\cdot4\cdot27},\qquad
g_1=\int g(u)K_0(u,u)d\mu(u)=\frac{174379}{1690317720}.
```
后一积分直接用[零频指数多项式](../frequency/gram.py)的对角值。[加权平方积分](../frequency/NORMS.md)给 $`C,D`$ 的频率 $`L^2`$ 的 Hilbert–Schmidt 范数分别至多 $`c/\sqrt2,d/\sqrt2`$，因为去掉 $`e^{|x|}`$ 后可用 Plancherel，并省去其中的 Cauchy–Schwarz 因子 2。正性给 $`K^2\le(\operatorname{Tr}K)K`$，并有 $`K_\omega(u,u)\le K_0(u,u)`$。于是
```math
\|G_\omega\|_{\rm HS}\le\operatorname{Tr}G_\omega\le g_1\operatorname{Tr}K_\omega.
```
可先对乘法函数 $`g`$ 截断，再用单调收敛。计入边方向后
```math
\left(\int\|B_j\|_{\rm HS}^2\frac{d\omega}{2\pi}\right)^{1/2}
\le\sqrt2\,m_j,\quad
m_1=(1+6B)h+c/\sqrt2,\quad
m_2=(6g_1+6B^2)h+d/\sqrt2.
```
[有理比较](unit.txt)给 $`m_j\lt1.1M_j`$。对 (1) 中每个有序长度串，两处用 Hilbert–Schmidt 范数和积分 Cauchy–Schwarz，其余用一致算子范数。于是对各长度串的迹先取绝对值、再积分、平均、求和，得到的量至多
```math
2.42[s^L] (-\log(1-M_1s-M_2s^2))
\le\frac{2.42}{L}(0.00784^L+0.0012^L).
\tag{2}
```
最后一步将二次式分解成 $`(1-ps)(1+ns)`$，比较两个正数 $`p,n`$ 即可。三轴各有 $`1/3`$ 权重。此界保留 $`B_j`$ 内部相消，未对原始逐面单项式取绝对和。$`L=6`$ 时 (2) 小于 $`937\cdot10^{-16}`$。将其乘以[纯度判据](../PURITY.md)中真空差的因子 $`16\cdot 3\cdot6^3\cdot6`$ 后小于 $`5827\cdot10^{-12}`$。

## 3. 真实的指数率

在 (1) 的符号内定义
```math
T_\omega(p)=K+C+6K^2+(D+6G_\omega+6K^3)/p,\qquad
\Phi(p)=\sup_\omega\sup_{\|v\|=1}\langle v,T_\omega(p)v\rangle-p.
```
因 $`F(q),V(q)\le6I`$ 且 $`K\ge0`$，$`B_1+B_2/p\le T_\omega(p)\otimes I_2`$ 对 $`p\gt0`$ 成立。$`q=0`$ 时 $`F,V`$ 都有对角元 2、非对角元 4，故对称方向达到这个界。取 $`p_0=0.0035`$。因 $`M_2\lt p_0^2`$，在 $`p\ge p_0`$ 上 $`\Phi`$ 连续严格递减，下降斜率绝对值至少 $`1-M_2/p_0^2`$。下一节证它有唯一零点
```math
0.00649\lt p_*\lt0.00655.
\tag{3}
```

**命题。** 存在 $`L_0`$，当 $`L\ge L_0`$ 时 $`S_L\gt0`$，且 $`\lim_{L\to\infty}S_L^{1/L}=p_*`$。

**证明。** 先用递增的有限秩正交投影压缩长度空间，强收敛到恒等，两方向取同一投影。记压缩后仍为 $`B_j`$。设
```math
M=\begin{pmatrix}B_1&B_2\\ I&0\end{pmatrix}.
```
由 $`\det(I-sM)=\det(I-s B_1-s^2 B_2)`$ 取负对数，得到 (1) 的方括号系数等于 $`\operatorname{Tr}M^L/L`$，因为 $`L\ge3`$ 时一次项无贡献。对固定 $`L`$，每个乘积至少含两个核，Hilbert–Schmidt 收敛和第 2 节的可积控制允许取回极限。

任一非零特征值 $`\mu`$ 给出某个单位向量 $`u`$，使
```math
(\mu^2I-\mu B_1-B_2)u=0,\quad
\mu^2=a\mu+b,\quad
a=\langle u,B_1u\rangle,\quad b=\langle u,B_2u\rangle .
```
$`a,b`$ 均实。非实根有 $`|\mu|^2=-b\le M_2`$。负根由 $`a\ge-c-6B^2`$ 和 $`p_0^2\gt(c+6B^2)p_0+M_2`$ 得 $`|\mu|\lt p_0`$。正根不超过 $`p_*`$，因为更大时 $`B_1+B_2/\mu-\mu I`$ 严格负定。由 Schur 三角化，
```math
\sum_i|\mu_i|^4\le\|M^2\|_{\rm HS}^2,\qquad
M^2=\begin{pmatrix}B_1^2+B_2&B_1B_2\\ B_1&B_2\end{pmatrix}.
```
右端的频率积分由第 2 节统一控制，与压缩维数、横截面和 $`q`$ 无关。因此总上界为 $`O(p_*^{L-4}/L)`$，其中负根和非实根的总贡献绝对值为 $`O(p_0^{L-4}/L)`$。

反向，任取 $`p_0\lt p\lt p_*`$，在一个正长度的有界闭频率区间内有同一试探态使 $`\langle v,T_\omega(p)v\rangle\gt p`$。这里用核对频率连续。严格不等式对充分大的压缩仍一致成立。在 $`q=0`$ 的对称方向上，$`B_1+B_2/x-xI`$ 的最大特征值在 $`x=p`$ 为正，在充分大的 $`x`$ 为负，于是存在一个正根大于 $`p`$。各横截面都含零动量且 $`N\le4L^2`$。因此正根部分至少为 $`c_p p^L/L^3`$，其中 $`c_p\gt0`$。减去上述非正贡献界，取回长度空间极限，最后令 $`p\uparrow p_*`$ 即得结论。

## 4. (3) 的区间证书

下界取 $`\omega=0`$ 的单位主态 $`v_0`$。用[三个零频区间](../defect/limit.txt)分别记 $`d_0/\beta^2,6g_0/\beta^2,c_0/\beta`$，其中 $`d_0,g_0,c_0`$ 是 $`D,G_\omega,C`$ 在该态的期望。算得
```math
\beta+c_0+6\beta^2+(d_0+6g_0+6\beta^3)/0.00649-0.00649
\ge793623\cdot10^{-12}.
```
上界取 $`P=0.00655`$。当 $`z=\omega^2\ge4`$ 时，用 $`\|K\|\le\sqrt{H(4)}`$ 和其余三项的范数直接代入，得到 $`\sup\operatorname{spec}T_\omega(P)\lt P`$，这里 $`H`$ 是[平方迹](../frequency/NORMS.md)。

当 $`0\le z\le4`$，取 $`K`$ 的单位主态 $`v`$ 和特征值 $`\lambda`$。在正交补上 $`K`$ 至多为 $`s_0=0.18 B`$，故 $`T_\omega(P)`$ 的相应压缩至多为
```math
R=s_0+c+6s_0^2+(d+g_*+6s_0^3)/P\lt P.
```
对每个区间 $`[a,b]`$，用[六个有理函数](../frequency/SPECTRUM.md)中 $`D_*/U,C_*/U,6G_*/U`$ 的 Bernstein 界，以及主态与试探态夹角正弦上界 $`\epsilon`$，得到三个正数
```math
-\langle D\rangle_v\ge d_1,\qquad
-\langle C\rangle_v\ge c_1,\qquad
6\langle G_\omega\rangle_v\ge g_2.
```
由试探态下界分别扣 $`2d\epsilon,2c\epsilon,g_*\epsilon`$ 即可。对 $`C,D`$ 用完整平方范数减去主对角平方，再除以二控制两块对称交叉项。正算子 $`J=6G_\omega`$ 则有 $`J^2\le g_*J`$。故交叉块范数至多
```math
E=\sqrt{(c^2-c_1^2)/2}
+\left[\sqrt{(d^2-d_1^2)/2}+\sqrt{y(g_*-y)}\right]/P,
\quad y=\max(g_*/2,g_2).
```
主对角项可用[有符号振幅](../frequency/SPECTRUM.md)合并为
```math
\lambda+6\lambda^2+(6\lambda-\rho(z))\lambda^2/P
+(1-\lambda/P)\langle C\rangle_v .
```
令 $`m=B/(1+0.129a),\,\rho_1=0.04295366+0.0008a-0.00018b^2`$。用 $`-c_1`$ 替代最后的期望，$`\rho_1`$ 替代 $`\rho(z)`$。此式对 $`0\le\lambda\le B`$ 递增，因为 $`2\rho_1 B\lt P`$。代入 $`m`$ 得上界 $`A`$。最后检查 $`P-A-E^2/(P-R)`$，向下取整如下。

| $`[a,b]`$ | 余量下界，单位 $`10^{-12}`$ |
| --- | ---: |
| $`[0,1/16]`$ | 7861784 |
| $`[1/16,1/4]`$ | 45291393 |
| $`[1/4,1]`$ | 161620989 |
| $`[1,4]`$ | 685075406 |

Schur 补给出全频率统一的严格上界，完成 (3)。这里没有假定最大频率就在零点。即使这个选取的每个周期都很小，从 (2) 也不能推出其余 Taylor 项在 $`r=1`$ 的和有界。
