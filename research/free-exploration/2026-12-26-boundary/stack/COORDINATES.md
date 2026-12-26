# 单元的真空方向与衰减方向

[定理](README.md) · [单对强磁势的不等式](../curtain/PRIVATE.md) · [连通系数](EXPONENTIAL.md) · [角速度响应](ANGLES.md)

取给定实角速度，分段连续且有界，大小任意。所有常数与角速度的上界无关。一个双边单元在虚时间中按

```math
M(t)=-h+r\,U\cdot V+K(t),\qquad h=C_U+C_V
```

传播，其中 $`K(t)`$ 是移动侧 $`U`$ 上左右旋转的反自伴生成元之和。称同时翻转 $`U,V`$ 中心符号的两种本征空间为偶、奇。自由单元只有一条边，无势，翻转该边，下面的结论同样适用。用

```math
a=59/500,\qquad g=6/5,\qquad c=9/25.
```

双边奇空间上 $`h-r\,U\cdot V\ge c`$，偶空间去常数后 $`A_0=Q(h-r\,U\cdot V)Q\ge g`$。自由单元相应下界为 $`3/4,2`$。双边情形用[奇空间估计](../strip/GAP.md)与[偶空间主元](../curtain/PRIVATE.md)。所有流可先在光滑向量上计算。逐时刻消去实旋转后，动能不变，余下为光滑有界的时变乘势，热传播迭代给出解及其延拓。

## 1. 两端归一

在偶空间写 $`x=(p_x,q_x)`$，第一分量为 Haar 常数。记 $`[x,y]=p_xp_y-\langle q_x,q_y\rangle`$。从初端常数 1 正向传播，归一使 $`[f,f]=1`$、$`p_f\gt0`$；从末端常数 1 取伴随向后传播，作同一归一，得 $`l`$。记 $`f=(p,q)`$。由[单对椭球](../curtain/PRIVATE.md)，

```math
\|q\|^2\le a,\quad p^2\le1+a,\quad
\|Kq\|^2\le a,\qquad
\alpha=[f,Mf]=\langle q,A_0q\rangle\ge0 .
```

这里无时间参数的 $`K`$ 表示单位四元数弧长的任一左或右旋转方向，或这些方向的组合，系数绝对值之和至多一。椭球在连续实转动下也不变，因转动与其次数权对易。反向态满足同样的范数界。自由单元 $`f=l=1`$。

正向传播 $`S(t,s)`$ 除以 $`\exp\int_s^t\alpha`$ 后记为 $`R(t,s)`$。定义

```math
b_0=\langle l,f\rangle,\quad h^*=l/b_0,\qquad
1\le b_0\le1+2a .
```

下界用 $`p_lp-\|q_l\|\|q\|\ge1`$。于是 $`R(t,s)f(s)=f(t)`$，且 $`R(t,s)^* h^*(t)=h^*(s)`$。第二式因两边方向相同，分别与 $`f(s)`$ 配对均得一。$`h^*`$ 是向量，星号在此标出对偶方向。

## 2. 偶激发坐标

给去常数偶向量 $`z`$，在 $`f`$ 处的切向量和相应范数为

```math
D_f z=(\langle q,z\rangle/p,z),\qquad
|z|_f^2=\|z\|^2-\langle q,z\rangle^2/p^2 .
```

奇空间用原 Hilbert 范数。定义偶激发嵌入和投影

```math
T_f z=D_fz-f\langle h^*,D_fz\rangle,\qquad
\pi_f x=q_x-q[f,x] .
```

于是 $`x=f\langle h^*,x\rangle+T_f\pi_f x`$，$`\pi_f T_f=I`$，$`T_f`$ 的像为偶空间中与 $`l`$ 正交的向量。奇激发嵌入和投影均为恒等。令 $`d_0=\sqrt{1+2a}\lt1.12`$，则

```math
\|f\|,\ \|h^*\|,\ \|T_f\|,\ \|\pi_f\|\ \le d_0 .
\tag{1}
```

投影界由 $`\langle z,\pi_f x\rangle_f=-[D_fz,x]`$ 及 $`\|D_fz\|\le d_0|z|_f`$ 得到。对 $`x=T_f z`$，有 $`|p_x|\le\sqrt{a/(1+a)}\|q_x\|`$，故
$`|z|_f^2=[f,x]^2-[x,x]\ge\|x\|^2/(1+2a)`$。这给出嵌入界。

真空与激发的传播互不混合。偶激发传播 $`E(t,s)=\pi_{f(t)}R(t,s)T_{f(s)}`$，奇激发传播取 $`R(t,s)`$ 的奇限制。偶传播也等于归一态沿初始切向量 $`D_fz`$ 的导数取非常数分量，因为相差的真空倍数被 $`\pi_f`$ 消去。[切向方程](../curtain/ROTATION.md)给出

```math
-\tfrac12\partial_t|z(t)|_f^2
=\langle z,A_0 z\rangle+\alpha |z|_f^2
\ge g |z|_f^2 .
\tag{2}
```

奇空间右侧改为 $`\langle z,(h-r\,U\cdot V)z\rangle+\alpha\|z\|^2\ge c\|z\|^2`$。任意激发支撑 $`S`$ 上用这些空间的 Hilbert 张量积；奇偶模式固定。记 (2) 的各腿形式之和为 $`\mathcal D_S(v)`$。则乘积传播范数至多 $`e^{-c|S|(t-s)}`$，只含一个偶激发时可用 $`e^{-g(t-s)}`$。

## 3. 角动量在这一组坐标下的作用

把 $`K`$ 写成真空、激发两行两列的矩阵 $`k`$。它保持奇偶，奇激发上只有原角动量。在偶部分

```math
\begin{aligned}
k_{00}&=\langle h^*,Kf\rangle,& k_{10}&=Kq,\\ k_{01}z&=\langle h^*,KT_f z\rangle,&
k_{11}z&=Kz-Kq\langle h^*,D_fz\rangle-q\langle Kq,z\rangle .
\end{aligned}
```

用 $`\langle q,Kq\rangle=0`$、$`\|Kq_l\|\le\sqrt a`$ 及 (1) 得

```math
|k_{00}|\le a,\quad \|k_{10}\|\le0.35,\quad
\|k_{01}\|\le0.4,\qquad
\|k_{11}-k_{00}I-K\|+\|k_{01}\|\le1.
\tag{3}
```

最后一式中 $`Kz`$ 直接作用在非常数分量。事实上 $`|\langle h^*,D_fz\rangle|\le\sqrt{1-1/b_0^2}|z|_f\le0.6|z|_f`$，将 $`(p_l,-q_l)/b_0`$ 在 $`f`$ 方向和切平面分解即得。又 $`\|z\|\le\sqrt{1+a}|z|_f`$。所以最后一个差算子的范数小于 $`0.35\cdot0.6+a\cdot1.06+a\lt0.454`$。

以下两个估计分别处理积分响应和单次脉冲。先对每个激发位置 $`j`$ 任选一个单位方向 $`K_j`$，有

```math
\sum_{j\in S}|K_j v|\le
4\sqrt{|S|\mathcal D_S(v)}
\le \frac{20}{3}\frac{\mathcal D_S(v)}{|v|}.
\tag{4}
```

零向量处取零。确实单个方向有 $`\|Kz\|^2\le4\langle z,hz\rangle`$。由 (2)，该动能至多为该腿耗散的 $`1+\max((1+a)/g,1/c)\lt4`$ 倍。在其他腿固定的 Hilbert 正交基上求和，再用 $`\mathcal D_S\ge c|S||v|^2`$。

其次对任意单腿，有一个标量核 $`k(r)`$ 使

```math
\|K E(t,s)\|\le k(t-s),\qquad
\int_0^\infty k(r)\,dr\le15.
\tag{5}
```

当 $`0\lt r\le1`$ 时，在原坐标对 $`R T_f`$ 展开一次 Duhamel。自由动能、旋转和标量 $`-\alpha`$ 的传播经一次角导数的算子范数至多 $`(2/(er))^{1/2}\le r^{-1/2}`$。磁势模至多一。中间时刻的 $`R T_f=T_f E`$ 范数至多 $`d_0 e^{-cr}`$。最后取 $`K\pi_f x`$ 时多出 $`-Kq[f,x]`$。故可取

```math
k(r)=d_0(r^{-1/2}+2r^{1/2})+\sqrt a\,d_0^2 e^{-cr}.
```

当 $`r\gt1`$ 时用最后一个单位时间加上前段收缩，取 $`k(1)e^{-c(r-1)}`$。总积分至多 $`d_0(2+4/3+3/c)+\sqrt a\,d_0^2/c\lt15`$。其余腿的传播均为收缩，故 (5) 也适用于张量积的一个指定位置。
