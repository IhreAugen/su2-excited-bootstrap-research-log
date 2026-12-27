# 从每个固定超额阶到同一个过渡函数

[主结论](README.md) · [两支的推导](BANDS.md) · [有限步计数](returns.txt)

令 $`\Delta_L=P_L-P_{2L}`$，$`b_L=[r^{2L}]\Delta_L`$。定义
```math
\mathscr F_L(w)=\frac{\Delta_L(w/\sqrt L)}{b_L(w/\sqrt L)^{2L}},\qquad \mathscr F_L(0)=1 .
```
分母里的 $`b_L`$ 是一个数，乘以 $`(w/\sqrt L)^{2L}`$。由[完整压力的解析界](CLUSTER.md)，每个固定复紧集最终都落在定义域内。

## 1. 局部一致极限

令 $`\theta,\phi`$ 为两个独立均匀角变量，在 $`[-\pi,\pi]`$ 上取值。定义
```math
A=(2+2\cos\theta)(2+2\cos\phi)-4,\qquad X_*=\eta+\beta A .
```
则在任意复紧集局部一致地
```math
\mathscr F_L(w)\longrightarrow \mathbb E e^{w^2 X_*}.
\tag{1}
```

**证明。** 在[两支公式 (2)、(3)](BANDS.md)中令 $`t=w^2/L`$，频率取 $`\omega=y/\sqrt L`$。两个根的 $`L`$ 次幂除以 $`\beta^L`$ 后趋于
```math
e^{-\sigma y^2}\exp\left(w^2[\eta+\beta a_\pm(q)]\right).
```
这对有界 $`y`$ 及全部横向动量一致，两个根按无序对理解。零频小邻域可取 $`\lambda(\omega^2)\le\beta e^{-\sigma\omega^2/2}`$，而根相对 $`\lambda`$ 的模至多 $`1+C|w|^2/L`$，故有可积的高斯控制。较远频率按同一节的指数余量处理。分母中
$`b_L\sim\beta^L/(\sqrt{\pi\sigma}\,L^{3/2})`$，与积分的归一化相除后恰剩两支各一半权重。

取 $`q_1=\theta+\phi,q_2=\theta-\phi`$ 并对 $`2\pi`$ 取余。二维环面上的这个映射保持归一化 Haar 测度，原像有两点，相差 $`(\pi,\pi)`$。不折回时 $`2(\cos q_1+\cos q_2)=4\cos\theta\cos\phi`$，非对角元为 $`4(\cos\theta+\cos\phi)`$。折回可以改变非对角元符号，只交换两支。两个原像给出的 $`A`$ 正好是两个本征值。证毕。

## 2. 每个固定附加对数的极限

令 $`j`$ 为任意固定的非负整数。由 (1) 和 Cauchy 系数公式，
```math
\lim_{L\to\infty}\frac{[r^{2L+2j}]\Delta_L}{L^j b_L}
=\frac1{j!}\mathbb E X_*^j.
\tag{2}
```
每一个矩都有有限和
```math
\mathbb E A^m
=\sum_{i=0}^m\binom mi(-4)^{m-i}\binom{2i}{i}^2 .
```
因为 $`(2+2\cos\theta)^i=(1+e^{i\theta})^i(1+e^{-i\theta})^i`$，常数项为中心二项式系数。另一方面，$`\mathbb E A^m`$ 也等于从一条定向代表横边出发，经 $`m`$ 次换边回到自身的加权走法数。[程序](returns.py)按顶点、方格两套实际邻居分别扩展，与这个公式核对到 24 步。最先几个数为
```math
1,\quad 0,\quad 20,\quad 96,\quad 1188,\quad 10560 .
```
其中 $`20=4\cdot1^2+4\cdot2^2`$。它检出了若只沿原横边传播就会遗漏的正项。特别地
```math
\lim_{L\to\infty}\frac{[r^{2L+4}]\Delta_L}{L^2 b_L}
=\frac{\eta^2+20\beta^2}{2}
\in[0.0013178157885,0.0013178158139].
```

偶数矩严格为正。对奇数 $`j\ge1`$，写 $`X_*=X_+-X_-`$ 为正负部分的差。由 $`\mathbb E X_*=\eta`$ 和[区间界](returns.txt)
```math
\mathbb E X_-^j\ge(\mathbb E X_-)^j\ge(-\eta)^j
\gt(\eta+12\beta)^j\ge\mathbb E X_+^j .
```
所以每个固定 $`j`$ 的极限都非零，符号为 $`(-1)^j`$。给定 $`j`$ 后对充分大的 $`L`$，真系数也有该符号。这里并未给同时适用于所有 $`j`$ 的最小周期。

## 3. 两个极限的常数核对

记 $`F(x)=\mathbb E e^{x X_*}`$，$`x\ge0`$。$`F(0)=1`$，$`F'(0)=\eta\lt0`$。连续分布上端为正，且 $`F''(x)\gt0`$。因此 $`F`$ 有且只有一个最低点，随后恰好一次回到 1。由 $`A=12-4(\theta^2+\phi^2)+O(|(\theta,\phi)|^4)`$，
```math
F(x)\sim\frac{\exp[x(\eta+12\beta)]}{16\pi\beta x}\qquad (x\to+\infty).
```
将这个表达式与首项的常数及 $`x=Lr^2`$ 合并，得到的 $`1/(16\pi^{3/2}\beta r^2\sqrt\sigma)`$ 正是[固定小耦合前因子](BANDS.md)在 $`r\downarrow0`$ 时的首项。这里只核对两个渐近常数。固定耦合的定理由双根及解析余项另证，没有把紧集收敛外推到随 $`L`$ 增长的 $`w`$。

## 4. 最低点与再次穿过 1 的区间

令 $`h=4\beta-\eta`$，并对 $`j=0,1`$ 设
```math
S_j(t)=\sum_{m=0}^\infty\binom{2(m+j)}{m+j}^2\frac{t^m}{m!}.
```
则 $`F(x)=e^{-hx}S_0(\beta x)`$，导数的符号由 $`\beta S_1(\beta x)-h S_0(\beta x)`$ 决定。当 $`t\ge0`$，相邻项之比至多为 $`16t/(m+1)`$。截到 $`m=96`$，只需将第 97 项除以 $`1-16t/98`$ 就控制了全部尾项。计算分母的指数时将 16 换成 1。[区间程序](minimum.py)用有理数同时传播 $`\beta,\eta,x`$ 的端点，检查尾界分母正性和二分点符号，得[以下区间](minimum.txt)。

| 量 | 下界 | 上界 |
| --- | ---: | ---: |
| 使 $`F`$ 最小的 $`x`$ | 42.37660 | 42.37661 |
| 最小值 | 0.3998050 | 0.3998056 |
| $`F(x)=1`$ 的正根 | 105.27782 | 105.27785 |

第一行用导数在两端的符号，第二行用整个第一行区间上的值域包络，第三行用函数值与 1 的比较。它们描述的是极限函数。
