# 用本征态的平均电能和四阶矩控制热迹

[结果](README.md) · [低序号的压缩](RANK.md) · [自由谱计数](../shear/COUNT.md) · [有理上界](fourth.py) · [反例](controls.txt)

在 $`A=(2,3,3)`$ 的无外荷物理空间，设
```math
G=h-rW,\quad q=4h,\quad W=\sum_p W_p,\quad W_p=\tfrac12\operatorname{Tr}\operatorname{Hol}_p,\qquad
B_A=-\min G.
```
这里 $`q`$ 也指相应的整数本征值。用 $`P`$ 投影到 $`4h\ge28`$，令
```math
H=P(G+c r^2)P\big|_{P},\quad c=4.469,\quad
\lambda=207/200,\quad B_*=54\cdot0.0901013.
```
在 $`0.68\le r\le R\le0.708`$ 取[短盒的比较](../lever/README.md)
```math
B_A\ge cr^2,\qquad
H\succeq m I,\quad H\succeq S,\qquad
m=\beta_{27}(R),\quad S(q)=s_q=q/4+cR^2-(R/\lambda)(q/4+B_*).
\tag{1}
```
$`\beta_{27}`$ 是去掉自由标号至 27 后的压缩下界，按[节点](../lever/targets.csv)插值。第二个算子比较来自 $`h+B_*-\lambda W\succeq0`$，相应的标量下界随耦合递减，因为 $`2cR\lambda\lt7+B_*`$。所有周期边都按出发点分别计数。

**引理。** 记 $`d_q`$ 为物理空间的自由重数，置
```math
\begin{aligned}
z_q&=\max(m,s_q),\qquad D_q=q/4+c(0.68)^2-z_q,\\ j&=\lfloor q/3\rfloor,\qquad V_j=(54+j)/4,\\ M_q&=4qR^2+R^4\left(V_j^2+4V_j+2V_j(56+j)/4\right),\\ a_q(t)&=\begin{cases}1+2t(m-s_q)/3,&s_q\lt m,\\ 11/10,&s_q\ge m.\end{cases}
\end{aligned}
```
对 $`t\ge8`$，有
```math
\operatorname{Tr}_P e^{-tH}
\le \sum_{q=28}^{60} d_q e^{-t z_q}a_q(t)
  \left(\frac{M_q}{D_q^2(D_q+3)^2}+\frac1{500000}\right)
  +\frac{11}{10}\sum_{q\ge61}d_q e^{-t s_q}.
\tag{2}
```
这是无限维压缩上的比较。与[磁能方差](../variance/TRACE.md)相比，新的因素有两个。低的 $`s_q`$ 可以升到 $`m`$，代价只随 $`t(m-s_q)`$ 线性增长。四阶矩还限制了高电能基矢进入低谱的权重。

## 1　一个切线估计

不能把 (1) 中两条界直接合成 $`H\succeq\max(mI,S)`$。取
```math
H=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\qquad m=1,\qquad S=\operatorname{diag}(0,3/2).
```
两次单独相减均半正定，减去逐点最大值后在 $`(1,1)`$ 上的二次型为 $`-1/2`$。

取 $`H`$ 的单位本征矢 $`u`$，本征值 $`\mu\ge m`$。对任一逐边自旋正交基 $`\{\varphi\}`$，由 $`\langle S\rangle_u\le\mu`$ 有
```math
 e^{-t\mu}\le
 \sum_\varphi |\langle\varphi,u\rangle|^2
 \left[1+\tfrac23 t(\mu-s_q)\right]_+e^{-t\mu}.
\tag{3}
```
方括号下标表示取正部。每个本征态有有限平均电能，因为势有界。压缩保持动能本征空间，故 $`H`$ 仍有紧预解式。可以在 (3) 的右侧交换两个非负级数。

固定 $`\varphi`$ 和 $`q`$。写 $`s=s_q,\ z=z_q,\ y=\mu-z`$。对所有实数 $`v`$ 有
```math
 [1+2v/3]_+e^{-v}\le 2\sqrt{e}/3\lt11/10.
```
第一个界在以下点取等， $`v=-1/2`$。最后一个上界用 $`e^{-1/2}`$ 的八项交错和验证。这已给 (2) 的无穷尾。

若 $`28\le q\le60`$，令 $`d=q/4+cr^2`$ 和
```math
 p(\mu)=\frac{(\mu-d)(\mu-d-3)}{(d-z)(d+3-z)} .
```
有 $`d-z\ge D_q\ge5`$。后一个比较可在两支分别验证，$`m\le\beta_{27}(0.68)\le2.25`$，且 $`q/4-s_q`$ 随 $`q`$ 递增。若 $`y\lt0`$ 则 $`z=s`$ 且 $`p(\mu)^2\ge1`$。若 $`0\le y\le2`$，则
```math
 -\frac{d}{dy}\log p(z+y)^2
 =\frac2{d-z-y}+\frac2{d+3-z-y}\le1 .
```
从而 $`p(z+y)^2\ge e^{-y}`$。同时，$`y\ge0`$ 时有
```math
 [1+2t(\mu-s)/3]_+ e^{-ty}
 \le (1+2t(z-s)/3)(1+2ty/3)e^{-ty}
 \le (1+2t(z-s)/3)e^{-ty/3}.
```
当 $`y\ge2`$，直接用中间一项的后两个因子至多为 $`(1+4t/3)e^{-2t}\le12e^{-16}\lt1/500000`$。合并三种情形，(3) 中的标量系数至多为
```math
 e^{-tz}a_q(t)\left(p(\mu)^2+1/500000\right).
```
求和后只需对每个 $`\varphi`$ 估计 $`\|(H-d)(H-d-3)\varphi\|^2`$。两个根分别对应初始电能和作用在四条空边上的一步跃迁。该基矢及任意有限次磁乘都在全部所需算子的定义域中。

## 2　一次磁乘

先证明单边事实。其余边固定时，$`W_p`$ 对任一边是左、右平移及可能取逆后的基本特征标的一半。这些操作保持自旋。对固定标号 $`n=2j_e`$ 的函数，乘一次 $`W_p`$ 后只出现 $`n+1,n-1`$ 两个分量，各分量范数至多为原范数的一半。

确实，把该边的函数写成 $`\operatorname{Tr}(A D_n(U))`$，范数平方为 $`\operatorname{Tr}(A^*A)/(n+1)`$。若 $`C_k:V_k\to V_n\otimes V_1`$ 是等距嵌入，新的系数矩阵为 $`C_k^*(A\otimes I)C_k/2`$。由 $`C_k C_k^*\preceq I`$，它的 Hilbert–Schmidt 范数平方至多为
```math
 \tfrac14\operatorname{Tr}\left((A^*A\otimes I) C_k C_k^*\right)
 =\frac{k+1}{4(n+1)}\operatorname{Tr}(A^*A).
```
最后用 Schur 引理，投影在第二因子上的偏迹为标量，迹为 $`k+1`$。再除以 $`k+1`$ 即得结论。于是只要固定一条边的标号，乘方格后的范数平方至多乘 $`1/2`$，有空边时至多乘 $`1/4`$。可对其余边积分，允许它们的任意纠缠。

置 $`U_p=P W_p P,\ U=\sum U_p`$。对固定全部标号的单位矢 $`\varphi`$，占据的边数至多为 $`j`$，因为每条贡献至少 3。每边在四张方格中，每个全占据方格需要四条边，因此至多 $`j`$ 张方格全占据。得
```math
 \sum_p\|U_p\varphi\|^2\le V_j .
\tag{4}
```

## 3　两次磁乘的正交分解

每条边可以独立作中心反号。$`P,h`$ 与这些反号对易，$`W_p`$ 翻转方格的四个奇偶标签。恒等、54 张单面、1431 对不同面的奇偶变化两两不同。[位串枚举](fourth.py)和[边集合枚举](direct.py)独立检查了这 1486 个变化。若把周期改为 $`2,2,3`$，630 对只给 621 种变化，以下分组要改变。

对 $`p\ne p'`$，$`U_{p'}\varphi`$ 在 $`p'`$ 外仍有固定标号。$`p`$ 至少有一条边在 $`p'`$ 外。把 $`p'`$ 的边全当作占据，至多有 $`j+4`$ 张方格没有已知空边，其中包括 $`p'`$。所以
```math
 \sum_{p\ne p'}\|U_p U_{p'}\varphi\|^2
 \le (56+j)\|U_{p'}\varphi\|^2/4
 \qquad (p'\ \text{固定}).
```
同一对的两个次序使用 Cauchy 不等式付出因子 2，不同对正交。

还须估计重面和 $`\sum_p U_p^2\varphi`$。令 $`\Pi`$ 投到原逐边标号的整个空间。由 (4)，$`0\preceq\Pi\sum_p U_p^2\Pi\preceq V_j\Pi`$，故回到原标号的范数平方至多为 $`V_j^2`$。其余每组输出标号中至少有一条边发生改变，只能由包含这条边的至多四面贡献。因此这部分的范数平方至多为
```math
 4\sum_p\|U_p^2\varphi\|^2\le4V_j .
```
这证明 $`\|U^2\varphi\|^2\le V_j^2+4V_j+2V_j(56+j)/4`$。

## 4　动能与磁乘之间的交叉项

方格的四条边互异，故 $`hW_p=3W_p`$ 作为函数恒等式。记 $`e=q/4`$。由乘积法则
```math
 (h-e-3)U_p\varphi=-\tfrac12P\sum_{\ell\in p}\nabla_\ell W_p\cdot\nabla_\ell\varphi.
```
单边上 $`W_p`$ 是单位三球面上的线性坐标，$`|\nabla_\ell W_p|\le1`$。单面内用四项的 Cauchy 不等式，面间用奇偶正交，于是
```math
 \|(h-e-3)U\varphi\|^2
 \le\sum_p\sum_{\ell\in p}\|\nabla_\ell\varphi\|^2=4q.
```
最后
```math
 (H-d)(H-d-3)\varphi=-r(h-e-3)U\varphi+r^2 U^2\varphi .
```
两项分别携带一个与零或两个不同的面，互相正交。故范数平方至多为 $`M_q`$，完成 (2) 的证明。
