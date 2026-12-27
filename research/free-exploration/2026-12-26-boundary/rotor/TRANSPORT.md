# 真空路径中带平行移动的横向传播

[模型和已证的物理界](README.md) · [磁能矩阵](MAGNETIC.md) · [绝对值与条件桥](MOVING_WALK.md) · [有理支撑](transport.txt) · [独立检查](transport_check.txt)

## 1. 控制的量

取原均匀三维周期格 $`L\ge6`$，$`r=1`$，$`G=-\sum_e\Delta_e/4-\sum_p W_p`$，$`W_p=\operatorname{Tr}(U_p)/2`$。真空为 $`\Omega`$，$`\mu=\Omega^2dU`$，正生成元 $`D=\Omega^{-1}(G-E_0)\Omega`$。横向二维周期格有 $`n=L^2`$ 个点。一层法向边记为 $`X_i\in S^3`$。对横向无向键 $`a=ij`$ 选择定向，相应磁面半迹为 $`X_i\cdot R_a X_j`$。$`R_a`$ 把一条法向边用两侧切向链路平移到另一条，形式为 $`x\mapsto UxV^{-1}`$。反向取逆。

以下取 $`\gamma\ge0`$。先看四维实向量。令 $`M_{ij}=R_a`$，$`M_{ji}=R_a^*`$，其余块为零。考虑

```math
 N=4I-M,\qquad
 \langle u,Nu\rangle=\sum_{a=ij}|u_i-R_a u_j|^2 .
\tag{1}
```

$`N`$ 在本文是联络 Laplace 算符，与[静态磁能估计](MAGNETIC.md)中用到的平方根分开记。每条键还可将 $`R_a`$ 乘以一个预定的正负号，故结论同时覆盖 $`4I+M`$。不要求偶周期。

**定理。** 在向量场的整个 $`L^2(\mu)`$ 空间上有如下二次型下界，其中 $`D`$ 逐分量作用，$`N`$ 按当前场取值。

```math
 \boxed{D+\gamma N\succeq c(\gamma)I,\qquad
 c(1)=0.541057,\quad c(2)=0.817032,\quad c(4)=1.076125 .}
\tag{2}
```

$`c`$ 是可取的下界，更多值见第 5 节。这些常数也适用于以 $`S^3`$ 上任意次数 $`\ell\ge1`$ 的球谐空间替换四维向量、以相应正交表示替换 $`R_a`$。允许所有非平凡次数的直和。场本身可依赖全部当前链路，证明不要求系数是预定方向或规范单态。

在真空过程 $`U(s)`$ 中定义 $`P_{a,b}`$ 为 $`e^{-\gamma N(U(s))\,ds}`$ 的有序乘积，早时刻的矩阵放在左边。下标 $`a,b`$ 在这里指时刻。对任意端点向量场，

```math
 \left|\mathbb E\left\langle F(U(0)),P_{0,T}H(U(T))\right\rangle\right|
 \le e^{-c(\gamma) T}\|F\|_2\|H\|_2 .
\tag{3}
```

这由 (2) 和有界矩阵势的乘积公式得到。有限次数上，先在确定网格应用 Markov 性，再用路径连续性和逐步收缩取极限。无限直和先取有限投影，利用统一收缩延拓。式 (3) 平均了带旋转的所有行走。[第二篇](MOVING_WALK.md)在每对站点把路径上的矩阵先取范数再作真空平均，还允许预先固定全部法向历史。

物理隙问题需要控制没有插入 $`P_{0,T}`$ 时的激发态。这里的 $`N`$ 来自原模型的平行移动，但把它加入生成元改变了所检验的传播。去掉它时 (2) 的常数趋于零。

## 2. 为什么只需每条键的两条切向链路

令 $`q`$ 为当前构型对乘积 Haar 的密度，$`\mathcal T`$ 是两张切向面上的链路。证明只用到每条参与求导的边 $`e`$ 上

```math
 -\Delta_e\log q\le17 .
\tag{4}
```

在真空中，按[单链路正负转动](../reveal/SCREEN.md)第 2 节，取支撑为 $`[-3,3]`$ 的时间函数

```math
 h(s)=\frac{\sinh(\sqrt2(3-|s|))}{\sinh(3\sqrt2)}
 \quad (|s|\le3).
```

单个球上沿每个单位方向的负对数 Hessian 至多为 $`2\int(h')^2+4\int h^2=4\sqrt2\coth(3\sqrt2)`$。这里“负对数 Hessian”指 $`-\nabla_e^2\log q`$。取迹得 $`12\sqrt2\coth(3\sqrt2)\lt17`$。正负转动不改变任何别的链路，故在距两端各至少 3 的磁倾斜桥上仍成立。仅一侧切向链路在动时也可用。其余历史固定后每条活动边仍只遇到四张半迹面。在球上作左右平移的线性系数均保单位长度。这给出 (4) 所需的同一二阶估计。

以下允许每条键有 $`k`$ 条活动边。$`k=2`$ 时用两侧，$`k=1`$ 时只用一侧。每条活动边恰属于一条横向键。令

```math
 s=\tfrac14\int\sum_{e\in\mathcal T}|\nabla_e F|^2q,\qquad
 v=\tfrac14\int\langle F,MF\rangle q,\qquad
 \int|F|^2q=1 .
```

积分省略乘积 Haar，$`\mathcal T`$ 只含所选活动边。于是 $`|v|\le1`$，$`\int\langle F,NF\rangle q=4(1-v)`$。归一化取 4 来自横向格的度数。

## 3. 一条键的分部积分

对键 $`a=ij`$ 和它的一条活动边，记

```math
 f=(F_i,F_j),\qquad
 C=\begin{pmatrix}0&R_a\\ R_a^*&0\end{pmatrix},\qquad
 B_\alpha=\partial_\alpha C,\qquad
 S=\nabla_e\log q .
```

$`\partial_\alpha`$ 是该边三球上三个正交不变导数，$`\Delta_e=\sum_\alpha\partial_\alpha^2`$。以下写 $`[\cdot]`$ 表示先按 $`q`$ 积分，再对全部键及其活动边求和，最后除以 $`4k`$。特别地，

```math
 [|f|^2]=1,\qquad [f^* C f]=v,\qquad
 d=[|\nabla_e f|^2]\le s/k .
\tag{5}
```

第三式只在相应边上计入两端分量，其余分量的梯度平方非负。取实向量场，复化时对内积取实部。四维表示给出

```math
 C^2=I,\qquad \Delta_e C=-3C,\qquad
 \sum_\alpha |B_\alpha f|^2=3|f|^2 .
```

令 $`b_\alpha=f^*B_\alpha f`$。任意单位方向导数 $`B_u`$ 保长度，且与 $`C`$ 反对易。因而 $`B_u f`$ 与 $`C f`$ 正交。把 $`f`$ 在 $`C f`$ 方向的投影先减去，取方向上确界，得到

```math
 |b|^2\le |f|^4-(f^*C f)^2,\qquad
 [|b|^2/|f|^2]\le 1-v^2 .
\tag{6}
```

零向量处按零取值。第二步用 Cauchy–Schwarz 和 (5)。这保留了近乎平行时角度变化小的事实。

将 $`\Delta_e C`$ 的一个导数移到 $`q`$ 和两份 $`f`$ 上，再对 $`S`$ 的散度分部积分，有

```math
\begin{aligned}
3v&=2[\langle\nabla_e f,B f\rangle]+[S\cdot b],\\ J+2[\langle\nabla_e f,S f\rangle]&=K,\quad
J=[|S|^2|f|^2],\quad K=[-(\Delta_e\log q)|f|^2]\le17 .
\end{aligned}
\tag{7}
```

对任意 $`0\lt\theta\lt t`$，用第二式消去第一式中新增的 $`2\theta[\langle\nabla_e f,S f\rangle]`$，即

```math
 3v=2[\langle\nabla_e f,(B-\theta S)f\rangle]
        +[S\cdot b]+\theta(K-J).
```

第一项用 $`t d+t^{-1}[|(B-\theta S)f|^2]`$。展开后剩下的两项
$`(1-2\theta/t)[S\cdot b]-\theta(1-\theta/t)J`$ 按 $`S`$ 配方，再用 (6)。得到

```math
\boxed{\begin{aligned}
3v&\le \frac{t s}k+\frac3t+17\theta+H(1-v^2),\\ H&=\frac{(1-2\theta/t)^2}{4\theta(1-\theta/t)} .
\end{aligned}}
\tag{8}
```

没有把带 $`|f|^2`$ 权的漂移平方直接换成真空 Fisher 信息。后者只能对固定振幅这样用。式 (7) 保留了振幅导数。光滑函数的证明由形式域稠密性延拓。

## 4. 高次球谐的系数

在次数 $`\ell`$ 的球谐空间，记 $`A=\ell(\ell+2)`$。沿任一侧群元取 Laplace 算符时 $`\Delta_e C=-A C`$，且 $`\sum_\alpha |B_\alpha f|^2=A|f|^2`$。前式来自三球球谐的 Laplace 本征值，后式也可对 $`C^2=I`$ 作用一次 Laplace 算符得到。

任一单位方向上的旋转在实四维空间是两个速度绝对值为 1 的平面旋转。对 $`\ell`$ 次齐次多项式的作用只有绝对值不超过 $`\ell`$ 的整数频率。限制到调和部分后仍成立，因此 $`\|B_u\|\le\ell`$。式 (6) 第二项的右侧要乘 $`\ell^2`$，不能照搬基本表示。

记 $`a=3\ell/(\ell+2)\ge1`$。在原配方中用 $`at,a\theta`$ 替换 $`t,\theta`$，得到

```math
 A v\le at s/k+A/(at)+17a\theta+
             (\ell^2/a)H(1-v^2).
```

乘 $`3/A`$ 后，梯度项和 $`17\theta`$ 项的系数多出 $`9/(\ell+2)^2\le1`$，常数项变成 $`3/(at)\le3/t`$，末项恰好不变。因此 (8) 统一成立。$`\ell=0`$ 时常数分量可沿所有边无损传播，不能包含进来。

## 5. 下界的有理验算

取 $`k=2`$。从 (8) 得

```math
 s+4\gamma(1-v)\ge
 4\gamma(1-v)+\frac2t
  \left[3v-\frac3t-17\theta-H(1-v^2)\right] .
\tag{9}
```

右端是 $`v`$ 的凸二次式。下表给出区间 $`[-1,1]`$ 上最小值的向下舍入。$`t,\theta`$ 是配方参数，与物理时间无关。

| $`\gamma`$ | $`t`$ | $`\theta`$ | $`c(\gamma)`$ |
|---:|---:|---:|---:|
| $`1/16`$ | 70.681 | 0.06984 | 0.046727 |
| $`1/8`$ | 36.024 | 0.06837 | 0.091289 |
| $`1/4`$ | 18.711 | 0.06551 | 0.174353 |
| $`1/2`$ | 10.085 | 0.06018 | 0.319020 |
| 1 | 5.824 | 0.05107 | 0.541057 |
| 2 | 3.770 | 0.03811 | 0.817032 |
| 4 | 2.817 | 0.02442 | 1.076125 |
| 8 | 2.384 | 0.01388 | 1.262382 |
| 16 | 2.185 | 0.00738 | 1.374266 |

表中各对输入由浮点搜索选出。下界由[分数极小化](transport.py)从输入重算，[独立检查](transport_check.py)只将输出视为候选证书，清分母后在逐次二分的小区间上以 Bernstein 系数证明非负，不使用前者算出的顶点。还对一至三十二次的实调和多项式直接用四元数乘法和乘积法则检查 Casimir，见[原始分数与检查数](transport_check.txt)。有限检查不代替第 4 节的一般证明。

任意两点之间可线性内插，因为形式关于 $`\gamma`$ 仿射。补入 $`c(0)=0`$，最后一点之后可由 $`N\succeq0`$ 保持常数。只用一侧时 (8) 的动能系数加倍，取整个二次型的一半比较即得

```math
 c_k(\gamma)=\frac k2 c(2\gamma/k)\qquad(k=1,2).
\tag{10}
```

因此即便另一面被预先固定为任意连续历史，$`\gamma=1`$ 的系数仍可取 $`0.408516`$。
