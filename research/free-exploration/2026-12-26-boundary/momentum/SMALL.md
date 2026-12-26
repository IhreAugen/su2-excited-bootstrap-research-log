# 单边概率比体积平方根的倒数再小任意个对数因子

[主定理](ZERO.md) · [第一个上界](DENSITY.md) · [求和消去](CANCEL.md) · [滤波](FILTER.md)

在[单边估计](DENSITY.md)的条件下，以 $`M=L^3`$ 计体积，取能量 $`\lambda\le a_0\lt d_L/4`$ 的动量、通量归一本征态 $`\psi=f\Omega`$ 和它在乘积表示的像 $`\phi=U^*\psi`$。令

```math
p=\max_e\langle\phi,Q_e\phi\rangle,\qquad
Q_e=I-|1_e\rangle\langle1_e|.
```

对每个固定 $`k`$，

```math
p\le C_k M^{-1/2}(\log M)^{-k}.
\tag{1}
```

由顶点占据投影的并集界，测得非空的顶点数均值至多 $`3Mp`$。本页只做证明用的局部近似，不给模型的单边空间加截断。

## 1. 近似一个真空湮灭投影

固定达到最大值的边，写 $`A=U Q_e U^*`$。取 $`J=\lfloor(\log M)^{1/5}\rfloor`$，用[谱流局域界](FILTER.md)近似为支撑在半径 $`J`$ 区域 $`Y`$ 的自伴收缩 $`B`$，误差 $`\eta_J\le C e^{-c\sqrt J}`$，$`|Y|\le C(1+J)^3`$。可按顶点群和中心平均。因为谱流在构型表示为实，可取实算符。这里 $`|Y|`$ 可按边计，常数至多差三倍。

尾部 $`T=A-B`$ 取谱流的后续各半径差。按[单边估计第 2 节](DENSITY.md)对其平移平均作能量差滤波并用[真空消去](CANCEL.md)，有

```math
|\langle T\rangle_\psi-\langle T\rangle_\Omega|\le\epsilon_J p,
\qquad \epsilon_J\longrightarrow0 .
\tag{2}
```

具体地，须用同一族嵌套半径近似逐层作差，各层统一范数上界为 $`C e^{-c\sqrt j}`$，因此该节的加权和对所有这些 $`J`$ 成立。不能把 (2) 换成单纯的 $`2\eta_J`$，后者还远大于 (1) 的尺度。

在 $`Y`$ 上令 $`\Pi`$ 投影到每边 $`2j\lt n=\lceil\log M\rceil`$，取 $`B_*=\Pi B\Pi`$。有

```math
\|(I-\Pi)\Omega\|+\|(I-\Pi)\psi\|=O(M^{-\infty}).
\tag{3}
```

此处表示对任意固定负幂成立。事实上单边 $`2j\ge l`$ 的投影 $`R_l`$ 满足 $`H-E_0\ge C_e-4`$，由删掉此边和相接面的变分比较见[高自旋尾](../probe/LIMIT.md)。只有这四个面的乘法能跨过截止，每次只改变 $`2j`$ 一步。对 $`\xi=\psi,\Omega`$ 用本征方程即得

```math
[l(l+2)/4-4-a_0]\|R_l\xi\|\le4\|R_{l-1}\xi\|.
```

从固定的大 $`l`$ 开始相乘给出 $`\exp[-2n\log n+O(n)]`$。对 $`Y`$ 作并集界得 (3)。故把 $`B`$ 的两态对角元换成 $`B_*`$ 只有该级误差，且 $`\|B_*\Omega\|\le\eta_J+O(M^{-\infty})`$。

## 2. 在坐标核里做二次消去

在 $`Y`$ 内截断的 Peter–Weyl 子空间维数为 $`D_Y=(\sum_{l=0}^{n-1}(l+1)^2)^{|Y|}`$。单边正交投影核对角为常数，等于相应维数。两侧 Cauchy–Schwarz 给 $`B_*`$ 在归一化 Haar 下的实对称积分核 $`K(u,v)`$ 满足 $`|K|\le D_Y`$。

固定外部构型 $`z`$，记 $`\rho=|f|^2`$。交换 $`u,v`$ 后，

```math
\begin{aligned}
&\langle\psi,B_*\psi\rangle-\langle\rho\Omega,B_*\Omega\rangle\\ &=-\tfrac12\int dz\,du\,dv\,\Omega(u,z)\Omega(v,z)
 K(u,v)|f(u,z)-f(v,z)|^2 .
\end{aligned}
\tag{4}
```

复函数的虚交叉项因实对称性消去。由[单边比较](../compression/README.md)，给定外部时 $`\Omega^2`$ 的条件密度 $`q_z`$ 相对 Haar 至少为 $`\exp(-64|Y|/3)`$。把 (4) 中 $`\sqrt{q_z(u)q_z(v)}`$ 换成 $`q_z(u)q_z(v)`$，代价至多 $`\exp(64|Y|/3)`$。再用条件 Poincaré 比较和每一取向的平移均匀，绝对值至多

```math
D_Y e^{128|Y|/3}\frac{4|Y|\lambda}{3M}
=M^{-1+o(1)}\ O(1).
\tag{5}
```

因为 $`|Y|\log n=O((\log M)^{3/5}\log\log M)=o(\log M)`$。这一步把前一版本的平方根损失改成整次条件方差。若仅在一个支撑上直接用算符范数控制 (4) 的积分核，不保证有这样的逐点界。

## 3. 真空到非真空项

用全部平移的平均 $`\overline B_*`$。$`\rho`$ 平移不变，且由[秩证明](RANK.md)有 $`\|\rho-1\|_2\le1`$。因此

```math
|\langle(\rho-1)\Omega,B_*\Omega\rangle|
\le\|(\overline B_*-\langle B_*\rangle_\Omega)\Omega\|.
```

右侧平方是 $`M^{-1}`$ 乘各平移的连通协方差之和。距离不超过 $`6(J+1)`$ 时，每项绝对值至多 $`\|B_*\Omega\|^2`$，总数至多 $`C(1+J)^3`$。更远时分别共轭回乘积表示，截断到新增半径为中心距离的四分之一，支撑已分离。[局域估计](FILTER.md)给每项至多 $`C |Y|\exp(-c\sqrt l)`$，其中 $`l`$ 是中心距离。按壳求和吸收多项式得到

```math
\|(\overline B_*-\langle B_*\rangle_\Omega)\Omega\|
\le C M^{-1/2} e^{-c'\sqrt J}+O(M^{-\infty}) .
\tag{6}
```

固定 $`J`$ 的普通聚类只能给平方根阶。此处利用的额外信息是被截断的 $`A`$ 本身严格湮灭真空。

最后 $`p=\langle A\rangle_\psi-\langle A\rangle_\Omega`$，用 (2) 至 (6) 得

```math
(1-\epsilon_J)p\le
M^{-1+o(1)}+C M^{-1/2}\exp[-c''(\log M)^{1/10}] .
```

从而 (1) 成立。两个半径要区分，此处的 $`J`$ 只用于控制坐标核代价，随后[选区](PIN.md)中的 $`R`$ 要大得多。
