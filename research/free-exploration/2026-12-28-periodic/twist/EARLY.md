# 从三种接缝读出最大分组权重

[结论](README.md) · [短盒估计](SIGNED.md) · [第一次伸长](FIRST.md) · [两时刻检验](physical.py)

取 $`A=(2,3,3),\ B=(3,3,3),\ p=3/2`$。固定实际时间 $`v`$。短盒有四种磁边界 $`\eta=(\eta_y,\eta_z)`$，按 $`j=\eta_y+\eta_z`$ 记热迹 $`Z_j`$、短向电中心为正的部分 $`Z_j^+`$ 和负真空能 $`B_j`$。立方盒用 $`Z_B,B_B`$。设[短盒两式](SIGNED.md)成立。要控制的是完全周期、保留所有物理态的
```math
H_B(v)=\log Z_B(v)-vB_B.
```

## 1　同一个空间核的八个子空间

先取 $`N`$ 个虚时间片，$`4\mid N`$，公共片宽 $`v/N`$。沿 $`x`$ 方向取[含两端半层权的核](../PURITY.md) $`K`$。每层有 $`y,z`$ 空间边和时间边。空间 Wilson 权的特征标系数非负，时间热核亦然，顶点 Haar 平均给出正交投影。因此 $`K`$ 为实、半正定、改善正性的 Hilbert–Schmidt 算符。长度 $`a\ge2`$ 的未扭转切分迹是 $`\operatorname{Tr}K^a`$。两层时两次积分的法向边相互独立。

在一层中分别把穿过一道固定 $`y,z`$ 或时间接缝的该向链路乘 $`-I`$，记相应对合为 $`J_y,J_z,J_t`$。三个对合彼此对易。层内每个面穿过同类缝零次或两次，同时翻转两层对应的边也保持层间核，故它们都与 $`K`$ 对易。

在 $`\operatorname{Tr} K^2`$ 中插入 $`J_y`$，会在接合处翻转每个时间片上相应的一列 $`xy`$ 面。插入 $`J_z`$ 给另一列 $`xz`$ 面。插入 $`J_t`$ 把选定时间接缝与 $`x`$ 接缝相交处的时间面热核改成 $`k_\tau(-U)`$。从时间传递看，这正是对短盒的热迹插入 $`Z_x`$，见[接合计算](../../2026-12-26-boundary/flux/TRACE.md)。这里逐一用了接合核的表达式，未引用要求长周期的通量排序定理。两种磁扭转均不影响这一步。

对 $`a\in\{0,1\}^3`$，记 $`J^a=J_y^{a_1}J_z^{a_2}J_t^{a_3}`$。所有 $`\operatorname{Tr}J^a K^2`$ 都非负，因为它们是正标量核的接合积分。按三个对合的联合特征标 $`\chi`$ 分组，有
```math
0\le\operatorname{Tr}P_\chi K^2
=\tfrac18\sum_a\chi(a)\operatorname{Tr}J^a K^2
\le\operatorname{Tr}P_{\rm triv} K^2 .
```
右端是四种磁边界下的 $`Z_j^+`$ 在切分上的平均。正电通量投影只用于这一组的上界。

## 2　保留全部谱的三次幂迹

令 $`k_i`$ 为 $`K`$ 的全部特征值，含最大项，令 $`x_i=k_i^2 e^{-vB_B/p}`$。取连续时间极限后，
```math
\begin{aligned}
\lim_N\sum_i x_i^p&=e^{H_B(v)},\\ \lim_N\sum_i x_i&=e^{-vB_B/p} Z_0(v)\le A_v,\\ \lim_N\sum_{i\text{ in triv}} x_i
&=\tfrac14 e^{-vB_B/p}(Z_0^+(v)+2 Z_1^+(v)+Z_2^+(v))\le D_v ,
\end{aligned}
```
其中可取
```math
\begin{aligned}
w_j(v)&=e^{v\epsilon_j/p},\qquad A_v=(1+U(v))w_0(v),\\ D_v&=(1+U_+(v))\,(w_0(v)+2w_1(v)+w_2(v))/4 .
\end{aligned}
```
这里的 $`w_j(v)`$ 是指数因子，表头 $`w0,w1,w2`$ 是[压力上界](SIGNED.md)的多项式系数。所有有限切分使用同一组真空能常数。极限只涉及有限个迹，连续有界磁势及正时间的自由热核给支配收敛。

若 $`A_v/2\le D_v\le A_v`$，则
```math
e^{H_B(v)}\le D_v^p+(A_v-D_v)^p .
\tag{1}
```
确实，每个单项至多是平凡特征标组的总量。对任意 $`\xi\gt0`$，足够细的切分使每项至多 $`D_v+\xi`$，总量至多 $`A_v+\xi`$。按非增次序，首项和所有部分和分别受 $`(D_v+\xi,A_v-D_v,0,\ldots)`$ 控制。将较小项填入较大项直至触顶，只会增加 $`p`$ 次幂和。对有限截断先做此操作，再取上确界，最后令 $`\xi\downarrow0`$。可以直接采用经检验满足同一相对次序的上舍入总量及分组上界。

## 3　分开使用早晚两次比较

给定基准时间 $`T`$，初始指数 $`x`$，费用 $`s`$。若 $`0\lt u\le T`$ 且
```math
D_u^p+(A_u-D_u)^p\lt 1+e^{-xu/T},
\tag{2}
```
则 $`H_B(tT)\le \ell(tx)`$ 对 $`t\ge1`$ 成立，$`\ell(z)=\log(1+e^{-z})`$。这是把全部激发权重各自升至 $`tT/u`$ 次幂再相加。

另检验
```math
2T\epsilon_0+pU(2T)\lt 2s,\qquad
2T\epsilon_2+pU(2T)\lt 3s/2.
\tag{3}
```
设 $`F_j=\log Z_j,\ F_B=\log Z_B`$。相对真空热迹的对数至多 $`U`$，且对每种实静态势，$`F_j(v)/v`$ 随 $`v`$ 不增。这来自正时间半群特征值的幂和。于是 $`t\ge2`$ 时
```math
\begin{aligned}
pF_0(tT)-tT B_B&\lt ts,\\ pF_2(tT)-tT B_B&\lt 3ts/4 .
\end{aligned}
\tag{4}
```
将左侧 $`tT B_B`$ 换为更大的 $`F_B(tT)`$ 仍成立。第一行也在后续不同横截面按[周期密度单调性](../separate/PROOF.md)使用。第二行只在横截面尚为 $`3\times3`$ 的[第一次伸长](FIRST.md)中使用。
