# 一个试探态为什么过不了相邻盒检验

[能量基准](../face/README.md) · [条件协方差](TILT.md) · [动能代价](KINETIC.md) · [计算表](estimate.txt)

取原三维均匀周期格，$`r=1`$，$`G=-\tfrac14\sum_e\Delta_e-\sum_p W_p`$，$`W_p=\operatorname{Tr}U_p/2`$。以 $`P_L=-E_0(G_L)/(3L^3)`$ 表示压力。$`\Psi=\prod_p\phi(W_p)`$ 始终指[边长四的这个有理多项式乘积](../face/trial.json)，$`p_\Psi`$ 为其负能量每面。

**命题。** 存在同一盒上显式的光滑、正、规范不变波函数 $`\widetilde\Psi`$，满足
```math
192(p_{\widetilde\Psi}-p_\Psi)\gt0.0005142455,\qquad
P_3\ge P_4\gt0.0820499502.
\tag{1}
```
从而
```math
\log Z_3^{[7]}(8)-648p_\Psi\gt0.00152405 .
\tag{2}
```
这里 $`Z_3^{[7]}`$ 是保留 $`2j\lt7`$ 的压缩 Hamiltonian 在无外荷物理空间中的全热迹。[已证的充分条件](../entropy/README.md)需要左端至多 0.00102245。即使精确算出这个试探态和小盒热迹，代入该条件也不能得证。原始两盒热迹比是否达标仍待确定。

**为什么 (1) 推出 (2)。** 完整热迹密度按[空间传递](../PURITY.md)对每个边长不增，取零温极限即有 $`P_3\ge P_4`$。用[热迹损失上界](../entropy/README.md) $`\delta=0.000211479647`$，保留真实基态一项，得
```math
\begin{aligned}
\log Z_3^{[7]}(8)-648p_\Psi
&\ge648(P_3-p_\Psi)+\log(1-\delta)\\ &\ge \frac{648}{192}\,192(p_{\widetilde\Psi}-p_\Psi)-\frac{\delta}{1-\delta}.
\end{aligned}
```
原试探态在两侧精确消掉。只有 (1) 的绝对压力下界要用[给定积分区间](../face/README.md)的左端。这个比较没有假定截断模型也满足空间传递正性。

## 1. 在同一张面内至多选一条边

以下 $`\mathbb E`$ 使用经典密度 $`\Psi^2/\|\Psi\|^2`$。取所有起点坐标和为偶数、方向为第一轴的正边，组成 $`S`$，共 32 条。每张面至多含其中一条。条件于所有外边 $`S^c`$ 后，$`S`$ 上的四元数 $`q_a`$ 相互独立，各自有[四条绕路条件分布](TILT.md)。记条件均值为 $`m_a`$，$`u_a=q_a-m_a`$。

对 $`a,b\in S`$，只在下列情形将无序对 $`ab`$ 加入 $`\mathcal E`$。存在唯一一对面 $`p\ni a,\ q\ni b`$ 共用一条边 $`e`$。在边长 4 的周期格上，这恰好要求起点位移为第一轴的 $`\pm1`$ 加一条带符号的单位横向步。两个纵向坐标相隔一格时，只有横向边可能共用，故两个纵向面必须沿同一横向段拼接。在同一纵向层时只能共用纵向边，横向距离为两步的起点有两条最短路，含沿同轴绕行的情形。不同纵向层相隔两格则没有公共边。故 $`\mathcal E`$ 有 $`32\cdot8/2=128`$ 对。[逐面检查](pairs.py)也列出另外 96 对双重连接，全部保留在原 Hamiltonian 中。

对所选的一对，关于公共边的欧氏四元数坐标写
```math
W_p=e^{\mathsf T}L_a q_a,\quad W_q=e^{\mathsf T}L_b q_b,\qquad
M_{ab}=L_a^{\mathsf T}(I-ee^{\mathsf T})L_b.
```
这里以 $`e`$ 同时记边和它的单位四元数。四元数乘法和取逆给出正交矩阵 $`L_a,L_b`$，它们只依赖各自余下两边。于是 $`q_a^{\mathsf T}M_{ab}q_b=\nabla_e W_p\cdot\nabla_e W_q`$。设
```math
B_{ab}=u_a^{\mathsf T}M_{ab}u_b,\qquad B=\sum_{ab\in\mathcal E}B_{ab},
\quad \tau=1/500,\qquad
\widetilde\Psi=\Psi\sqrt{1+\tau B}.
```
等价地，$`B_{ab}`$ 是梯度内积减去分别对两条边作条件积分的两项，再加回两边都积分的一项。故它规范不变，且在任一所选端点积分都为零。分母正且定义在紧流形，所有条件均值光滑。$`\mathbb E B=0`$，两波函数范数相同。[条件均值界](TILT.md)给出 $`|B|\le128(1.59)^2`$，因而根号内处处至少为 0.3528064。

## 2. 只留对应的一项

令 $`\mathcal L=G\Psi/\Psi`$。对 $`\Psi\sqrt{1+\tau B}`$ 作一次分部积分得精确等式
```math
192(p_{\widetilde\Psi}-p_\Psi)
=-\tau\,\mathbb E[B\mathcal L]
-\frac{\tau^2}{16}\mathbb E\frac{\sum_c|\nabla_c B|^2}{1+\tau B}.
\tag{3}
```
$`\mathcal L`$ 除各面的单体项外，只有
```math
-\frac12\sum_e\ \sum_{p\lt q:\ e\in p\cap q}
 f'(W_p)f'(W_q)\,\nabla_e W_p\cdot\nabla_e W_q,\qquad f=\log\phi .
```
与 $`B_{ab}`$ 相乘时，缺少 $`a`$ 或 $`b`$ 的项因条件中心化全消。由唯一性，只剩给出 $`M_{ab}`$ 的一项，单面波函数的电残差也全部消失。不同所选对可以共用端点。

## 3. 一对面的收益

固定外边，在公共边的同一正交切向标架记 $`Y_a=\nabla_e W_p`$，$`Y_b=\nabla_e W_q`$，两者是各自四元数的三维等距行投影。以上标 $`\circ`$ 表示减去条件均值。设 $`A_a,A_b`$ 是两个 $`Y`$ 的协方差。由[单边界](TILT.md)，
```math
V=\mathbb E[B_{ab}^2\mid S^c]=\operatorname{tr}(A_a A_b),
\qquad t(t+2s)=0.0704\le V\le3u^2 .
```
这里 $`s=0.112,\ t=0.176,\ u=0.281`$。下界来自两协方差各至少为 $`tI-(t-s)vv^{\mathsf T}`$，$`|v|\le1`$。依次将两因子换成这些半正定下界，迹不增，展开后舍去非负的最后一项。

写 $`3f'(W_p)Y_a=\alpha Y_a+R_a`$，$`\alpha=0.99`$。由 $`|Y_a|^2=1-W_p^2`$，[斜率估计](TILT.md)给出 $`|R_a|\le\eta=0.046`$。端点 $`b`$ 同理。由于双中心化，算与 $`B_{ab}`$ 的内积时每个向量都可取中心化版本。一次误差对应的 $`R_a^\circ\cdot Y_b^\circ`$ 的条件平方均值至多 $`u\eta^2`$。两次误差项的内积绝对值至多 $`u\eta^2`$，因为每个 $`\operatorname{Cov}(Y,R)`$ 的 Frobenius 范数至多 $`\sqrt u\,\eta`$，可逐列用 Cauchy 不等式。于是
```math
-\mathbb E[B_{ab}\mathcal L\mid S^c]
\ge\frac{\alpha^2V-2\alpha\eta\sqrt{uV}-u\eta^2}{18}
\gt 0.00308855829 .
```
右端在上述 $`V`$ 区间上递增。对所有端点对求和，再用[完整动能估计](KINETIC.md)代入 (3)。一次收益超过 0.000790670923，代价低于 0.000276425415，得 (1)。

## 4. 复现

```sh
python3 -BOS replay.py
python3 -BOS replay.py --full
```

第二条还重建试探输入、相邻盒及热态截断的标准库核验。[独立的宽松常数](independent.py)保留 $`0.00051`$ 的净收益和 $`0.00150`$ 的检验量下界。[步长对照](estimate.txt)中，$`1/1000`$ 的收益下界不足以排除，$`3/1000`$ 的动能上界过大，$`4/1000`$ 则失去正性保证。它们记录同一套估计的适用范围，不能据此判断各试探态的真实能量次序。
