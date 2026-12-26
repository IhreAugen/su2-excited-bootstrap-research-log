# 把所有剩余磁面同时加回

[定理与压缩几何](README.md) · [单元坐标](COORDINATES.md) · [两次旋转](ANGLES.md) · [有理数检查](budget.py)

在给定角速度下，对每个单元用[初末两端确定的坐标](COORDINATES.md)。固定这些坐标，加入 $`\lambda V=\sum_{p}r_p W_p`$，求和遍历所有未选强面的磁项，$`|r_p|\le\lambda`$。记 $`V_p=(r_p/\lambda)W_p`$，零耦合时连续解释。下面的估计对时间与体积一致。

## 1. 取对数的精确方程

用 $`\sigma`$ 标记非真空位置及每个位置的激发种类，即偶激发或奇激发。记 $`S_\sigma`$ 为非真空位置集，$`n_\sigma=|S_\sigma|`$，$`O_\sigma`$ 为奇位置集。无激发项为标量。向量系数的乘法规定为

* 支撑不相交时，取张量积并将因子放回原位置。
* 支撑相交时，乘积为零。

这是交换结合代数，正次数理想在有限体积时幂零。真空标量 1 记为 $`\mathbf1`$。非标量系数 $`a`$ 的乘法算符记为 $`\widehat a`$。用 $`e^{\widehat a}\mathbf1`$ 表示真空系数为一的态，对数与指数都是有限多项式。此处 $`a`$ 是态的对数，单元的固定椭球参数下文写成 $`a_0=59/500`$。

扣掉各单元已知的正向归一化。无弱磁势时，真空标量恒定，各 $`\sigma`$ 按各腿的 $`E(t,s)`$ 张量积 $`E_\sigma(t,s)`$ 传播。这一传播保持乘法。记 $`\mathcal V_p(t)`$ 为乘势 $`V_p`$ 在上述真空、激发坐标中的矩阵。定义

```math
F^p(a)=e^{-\widehat a}\mathcal V_p e^{\widehat a}\mathbf1,\qquad
F(a)=\sum_p F^p(a).
```

若态写成 $`e^\theta e^{\widehat a}\mathbf1`$，对指数求导后左乘逆指数，则

```math
\begin{aligned}
a_\sigma(t)&=\lambda\int_0^t E_\sigma(t,s)F_\sigma(a(s))\,ds
\quad(\sigma\ne\varnothing),\\ \theta(t)&=\lambda\int_0^t F_\varnothing(a(s))\,ds .
\end{aligned}
\tag{1}
```

初态为各边常数，末端对偶也为常数，故 $`\theta(T)=\log(Z_\lambda/Z_0)`$，这里 $`Z_\lambda`$ 是固定角速度下的条件配分函数。证明 (1) 也可利用短步的乘法保持性写出积分方程，不必对热传播取逆。有限图上从光滑初态出发，传播在各有限时间保持空间光滑，故对数方程在初始标量非零的区间成立。其余时刻的延拓见第 3 节。

任一单元的奇偶在无弱势传播下不变。一个弱面恰翻转四个单元，故 $`O_\sigma`$ 一定是若干四圈的对称差。乘法与对数均保留此性质。由[压缩图](README.md)无重边无自环，非空这样的集合至少有四条边，因为它有偶数条边且各顶点度数为偶数。角速度变分也保持此约束。

## 2. 一张面的范数

单个真空、激发投影及嵌入的范数均至多 $`d_0=\sqrt{1+2a_0}`$，在奇空间为一。一个输入模式经过 $`\mathcal V_p`$，每条腿有一侧是奇空间，所以每个指定输出模式的块范数至多

```math
D=25/16\ge d_0^4 .
```

若面上有 $`k`$ 个奇输入，只有这些位置可以选真空或偶激发，输出至多 $`2^k`$ 种。

从全真空出发或投到全真空时，可改用

```math
b=21/25=0.84 .
\tag{2}
```

证明如下。记 $`R(U)`$ 为伴随三维旋转，$`v`$ 为归一态 $`f`$ 或 $`l`$。对单元中实际使用的任一条边，有

```math
\left\|\int R(U) v^2\right\|\le
  2\sqrt{(1+a_0)a_0/3}+a_0\lt0.55 .
```

常数平方项平均为零；交叉项在任意两个单位向量间的矩阵元用 Cauchy 与 Haar 二阶矩 $`1/3`$；非常数平方项用 $`\|q\|^2\le a_0`$。逆边用转置，末端对偶另除以 $`b_0\ge1`$。四个单元不重合，用 $`4W_p^2=1+\operatorname{Tr}R(U_p)`$ 及独立积分，真空输入的像的平方范数至多

```math
\frac{(5/4)^4+3(0.55)^4}{4}\lt b^2 .
```

真空输出的行范数同理。

## 3. 局部绝对值和

记 $`\overline v_\sigma=\sup_{0\le t\le T}|v_\sigma(t)|`$，范数随时间取[各腿的度量](COORDINATES.md)。定义

```math
\|v\|_{\rm loc}=\max_x\sum_{\sigma:\,x\in S_\sigma} n_\sigma\overline v_\sigma,\quad
L(B)=\max_x\sum_{\sigma:\,x\in S_\sigma}\overline B_\sigma .
```

设 $`\|a\|_{\rm loc}\le A`$。在 $`F^p`$ 的左右两个指数中，只有与 $`p`$ 相交的系数需要保留，其他乘法算符与该面及所有乘法算符对易，前后抵消。对某个输入系数 $`a_\sigma`$，令 $`k=|O_\sigma\cap p|`$。右侧每项用 $`2^k`$ 加权，左侧无此费用。对固定面有

```math
\sum_{\sigma:\,S_\sigma\cap p\ne\varnothing}2^k\overline a_\sigma\le4 A .
\tag{3}
```

若 $`k\ge1`$，则 $`2^k\le4k\le n_\sigma |S_\sigma\cap p|`$。若 $`k=0`$ 也可用最后一个上界。对面上四点求和即得。左侧无权时同样成立。因此全部项的绝对值和受 $`D e^{8A}`$ 控制，两个指数都为零次时用 (2) 代替 $`D`$。

对指定位置 $`x`$，若面含 $`x`$，这样的面至多六张。否则输出含 $`x`$ 需要至少一个系数含 $`x`$ 且碰到该面，选出一个这样的因子。固定该因子，
$`\sum_{p:\,p\cap S_\sigma\ne\varnothing}2^{|O_\sigma\cap p|}\le24 n_\sigma`$，
因为 $`2^k\le4|p\cap S_\sigma|`$；无权时上界 $`6 n_\sigma`$。因而

```math
L(F)\le M(A)=6\left[b+D\left((1+5A)e^{8A}-1\right)\right].
\tag{4}
```

沿满足同一奇支撑约束的变化 $`w`$，将上述非负展开中的一个因子替换成 $`w`$，得 $`L(F'(a)w)\le M'(A)\|w\|_{\rm loc}`$，其中 $`M'=6D(13+40A)e^{8A}`$。此处和以下各式的上界逐单项取绝对值，故允许先取时间上确界再对模式求和。

[单元传播](COORDINATES.md)有 $`\|E_\sigma(t,s)\|\le e^{-c n_\sigma(t-s)}`$，$`c=9/25`$。所以

```math
\lambda M(A)\lt c A,\qquad \lambda M'(A)\lt c
\tag{5}
```

就保证 (1) 在此球内自映且压缩。由初始零解出发，也不能先碰球面。有限图上标量对数的导数有界，原标量不可能先到零。由此 (1) 在全部区间上成立，固定点即真实传播。

## 4. 一个任意方向和一个局部有界方向

对给定时刻记 $`N(u)=\sum_{\sigma\ne\varnothing} n_\sigma |u_\sigma|`$。沿任意方向 $`u`$，甚至允许其奇支撑不满足四圈约束，仍可固定被替换的因子，对所碰到的面用上述 $`24n_\sigma,6n_\sigma`$ 两个界。因此

```math
\begin{aligned}
\sum_\sigma |(F'u)_\sigma|&\le C N(u),\qquad C=30D e^{8A},\\ \sum_\sigma |(F''[u,w])_\sigma|&\le 8 C N(u)\|w\|_{\rm loc}.
\end{aligned}
\tag{6}
```

第二式的 $`w`$ 满足四圈约束，固定 $`u`$ 后在余下因子里选一次 $`w`$，再用 (3)。若只在单个时刻使用，可把 $`\|w\|_{\rm loc}`$ 中的上确界改为该时刻的值。

## 5. 标量和单个偶激发

记 $`p`$ 同时表示压缩图上四个单元的集合。$`a_{O_p}`$ 表示恰在这四处全奇，$`a_x`$ 表示仅在 $`x`$ 处有偶激发。右侧指数若要在面翻转后没有奇位置，必须含一个全奇覆盖 $`p`$ 的因子。因为输入系数支撑不交，任何非空奇支撑均至少为四，左侧乘法无法消去已有的奇位置。故标量恰为

```math
F_\varnothing=\sum_p L_p a_{O_p},\qquad \|L_p\|\le b .
\tag{7}
```

同一个四单元集合至多重复两次。对满足四圈约束的变化，$`|F'_\varnothing u|\le (b/2) N(u)`$，且二阶导数为零。

用 $`F_x`$ 表示单个偶激发。若 $`x\in p`$，有从 $`a_{O_p}`$ 到该位置的块，范数至多 $`D`$，另有左侧指数的一次项 $`-a_x L_p a_{O_p}`$。若 $`x\notin p`$，只有从单个系数 $`a_{O_p,E_x}`$ 收缩四条奇腿的项，范数至多 $`b`$。单独的 $`a_x`$ 因不碰该面已从左右消去。这给出

```math
\begin{aligned}
\max_x\overline F_x&\le M_1=\left(D/2+2b/5+b A/2\right)A,\\ \sum_x |(F'u)_x|&\le C_1 N(u),\qquad
 C_1=2D+b(2/5+5A/2) .
\end{aligned}
\tag{8}
```

逐项核对，固定 $`x`$ 时，含它的面上 $`\sum_p\overline a_{O_p}\le2A/4`$；面外单元用 $`2A/5`$。对第二行，面内有四个可选输出，面外的位置由输入指定。对二次项求导，替换 $`a_x`$ 花 $`bA/2`$，替换 $`a_{O_p}`$ 要再对四个位置求和，花 $`2bA`$。漏掉后一重计数会低估导数。
