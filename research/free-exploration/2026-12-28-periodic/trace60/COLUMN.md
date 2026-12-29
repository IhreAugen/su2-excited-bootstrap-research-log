# 末列分层把体积一致下界延伸到 0.716

[旧证书与模型](README.md) · [参数](716.json) · [逐行检验](caps716.txt) · [原始图](raw716.txt) · [端点向量](trials716.json) · [主计算](proof716.txt) · [独立计算](cross716.txt) · [核验记录](verification716.txt)

**定理。** 在[原来的均匀模型](README.md)上，固定格距、连续时间，在无外荷且保留所有中心通量的物理空间中，
```math
 0\le r\le179/250,\quad L\in\mathbb Z,\quad L\ge3
 \quad\Longrightarrow\quad m_L\ge 2/625 .
```
这里 $`m_L`$ 用 $`G_L=H_L/\kappa`$ 的能量单位。周期真空极限在物理 GNS 表示中有同一下界。相比原证书，右端从 0.715 提高到 0.716，新增的计算只用到总次数 15。

[原对偶引理](../variance/DUAL.md) · [内积恢复](../eighth/moments8.py) · [有理检验](forms8.py) · [另一种配方检验](cross.py)

## 分层内积如何改善短盒压力

原压力检验需要 $`\langle\psi_n,W\psi_n\rangle`$。计算最后这个矩阵元时，通常先在各电能层上求值，再把它们加起来。保留分层值，就能在**每一层分别修改辅助向量**。这里只对短盒作此修改，立方盒仍用同一组 $`n+1`$ 个试探列。

## 1　为什么已有积分足够

所有列属于零中心通量，按 Haar 常数归一。令 $`P_q`$ 为 $`4h=q`$ 的谱投影。写
```math
 M_{ij}(q)=\langle\psi_i,P_q\psi_j\rangle,\qquad
 W_j(q)=\langle P_q\psi_n,W\psi_j\rangle .
```
令 $`p_l`$ 为该接缝下的负真空能形式系数。用波方程逐项取系数，
```math
 W_j(q)=\frac{q}{4}M_{n,j+1}(q)+
 \sum_{l=2}^{j+1}p_l M_{n,j+1-l}(q),
 \qquad 0\le j\le n .
```
因此除了 $`i,j\le n`$ 的表，只需 $`M_{n,n+1}(q)`$。并不需要 $`\|\psi_{n+1}\|^2`$ 或任何微扰级数收敛性。

用 $`z`$ 标记 $`q`$，把双次数重叠级数的对数记作 $`C`$，则 $`M=\exp C`$。由左变量的 Euler 导数，
```math
 n M_{n,n+1}(z)=
 \sum_{i=1}^n\sum_{j=1}^{n+1} i\, C_{ij}(z) M_{n-i,n+1-j}(z).
```
当 $`j=n+1`$ 且 $`i\lt n`$ 时，右侧相应项含 $`M_{n-i,0}=0`$。因此总次数 $`2n+1`$ 只用中间一组 $`(n,n+1)`$。对称的 $`C_{ij}`$ 由[磁扭转计数](../eighth/PREFIX.md)恢复。程序逐项检验 $`\sum_q W_j(q)=\langle\psi_n,W\psi_j\rangle`$。另一程序对连通级数直接取有限次幂，用电能变量求导独立恢复末列。

## 2　可以加回一个平方

沿用[对偶引理](../variance/DUAL.md)。$`Q`$ 在中性空间去掉常数，$`F=h-rW+b`$。以下 $`S`$ 已经含有给压力检验的额外移位。假设
```math
 0\preceq J=QFQ-S\preceq D,\qquad
 L=S-\beta D\succ0,\qquad \alpha=\frac{\beta}{1+\beta},
```
其中 $`S,D`$ 是按电能层取值的严格正算符。$`v`$ 的常数分量为 1，$`u=Qu`$，$`z_0=QFv`$。原来的充分条件是
```math
 \mathcal R(u)=F[v]+\alpha J[u]-\beta D[u]
 -\|L^{-1/2}(z_0+\beta Du)\|^2\ge0.
```
取 $`v`$ 到第 $`n-1`$ 列，$`u`$ 到第 $`n`$ 列。令 $`a_q=P_q\psi_n`$，只取 $`\mu_q=\|a_q\|^2\gt0`$ 的正层，记
```math
 u_q=\langle a_q,u\rangle,\quad
 Z_q=\langle a_q,z_0\rangle,\quad J_q=\langle a_q,Ju\rangle .
```
这些量由第 1 节的表逐层给出。对 $`w=\sum_q t_q a_q`$，把 $`u+w`$ 代入原引理。唯一没有直接算出的项是 $`\alpha J[w]`$，它非负。其余二次项均能用电能层正交性分开。展开并用 $`L_q+\beta D_q=S_q`$ 得
```math
 \mathcal R(u+w)\ge \mathcal R(u)+
 \sum_q\frac{2\operatorname{Re}(\overline{t_q} A_q)
             -\beta D_q S_q\mu_q |t_q|^2}{L_q},
```
```math
 A_q=\alpha L_q J_q-\beta D_q(Z_q+S_q u_q).
```
取 $`t_q=A_q/(\beta D_q S_q\mu_q)`$。故下式足以保证 $`F\succeq0`$，
```math
 \mathcal R(u)+\sum_q\frac{|A_q|^2}{\beta D_q S_q L_q\mu_q}\ge0 . \tag{1}
```
这里只用 $`J[w]\ge0`$，没有假设 $`J`$ 保持电能层，也不要求新方向与原辅助空间线性无关。

## 3　核验

参数文件中的 `last_layer` 为真时使用 (1)。主程序将每个平方前面的正系数向下取至 $`10^{-8}`$ 的整数倍，随后在整个闭区间上验证有理 Bernstein 系数。这样能避免相加时引入许多互素分母。取整只会降低左侧，平方内的多项式保持原值。

第二程序用 FLINT 计算未取整的系数，从原残量的投影 $`Z_q+\beta D_q u_q`$ 出发，再完成一次配方。所加的量为
```math
 \frac{L_q}{\mu_q\beta D_q S_q}
 \left|\alpha J_q-\beta D_q\left(u_q+
 \frac{Z_q+\beta D_q u_q}{L_q}\right)\right|^2 .
```
利用 $`L_q+\beta D_q=S_q`$ 可见这正是 (1) 的同一项。它用 $`R-r`$ 的幂逐小段检验符号。两种方法共享原始积分数据，分别重建末列、计算平方并核验符号。

## 4　七阶实例与区间延拓

取 $`A=(2,3,3)`$，$`B=(3,3,3)`$。将第 1 节用于 $`n=7`$，读取[第八列](../eighth/PREFIX.md)至总次数 15。三组磁接缝的短盒数据和无扭转立方盒数据均与原七阶表相容。[分层重建](../eighth/wave7.txt)在每个电能层比较矩阵，并核对对称性、秩和半正定性。半正定检验利用实对称矩阵 $`G`$ 的 $`\det(tI+G)`$ 各项系数非负当且仅当 $`G\succeq0`$。必要性由乘积展开得到。反之，负特征值会给出正实根，而各项非负的首一多项式不可能在正半轴为零。

取 $`R=0.716`$。在 $`[0.707,R]`$ 上沿用[原证明](README.md)的压缩、通量计数、第四矩和弦插值，重新生成[17 组整数权重](716.gz)。记 $`c=4.469`$，$`S_0`$ 为未加压力移位的中性压缩下界。用[新参数](716.json)
```math
 \beta=0.059,\quad B_j\ge cr^2+0.0065,\quad
 cr^2+0.0072\le b_j\le 4.486r^2,
```
```math
 S=S_0+0.0072,\qquad
 D=h+4.486R^2+N_R-S,\qquad
 N_R=(R/1.06)(h+54\cdot0.09459).
```
这里 $`B_j`$ 是短盒真实负真空能，$`b_j`$ 是十五阶多项式加上第 $`j`$ 个 `offset_1e9` 除以 $`10^9`$。先用原七阶见证验真空下界，再对 $`F=G_{A,j}+b_j`$ 验证 (1)。[区间符号记录](proof716.txt)中每个符号组合按顺序给出真空见证、两个移位条件、修正后的对偶余量、立方盒范数和整盒压力比较的下界，按 $`10^{12}`$ 放大并向下取整。由此
```math
 B_j\le b_j,\qquad
 \tfrac32 B_j-B_B\le\epsilon_j,\qquad
 (\epsilon_0,\epsilon_1,\epsilon_2)=10^{-9}(1472570,1235956,1000785).
```

[逐项对照](residual716.txt)固定多项式和向量，仅撤去新平方项。下表给右端点的原余量和加回后的余量，均按 $`10^{12}`$ 放大后向下取整。

| 磁接缝数 | 原余量 | 加回后 |
| ---: | ---: | ---: |
| 0 | -26075231 | 378003 |
| 1 | -24385315 | 376854 |
| 2 | -27553598 | 377235 |

这个对照只说明这些固定向量需要修正。它没有对原来全部向量做优化排除。

## 5　从两盒比较到任意周期

在[同一递推路径](../balance/path710.json)取
```math
 T=165/16,\quad u=252/25,\quad
 s=0.0152,\quad x=4.178850224064,\quad \gamma=0.68 .
```
[相对热迹](proof716.txt)在 $`u`$ 的完整和正电通量上界分别为 $`0.005523063084`$ 和 $`0.002585448741`$。[接缝判据](../balance/README.md)的早时刻、晚时刻、双磁缝三个余量依次至少为
```math
 10^{-12}(49722077,\ 28143081,\ 30708706).
```
[独立检查](cross716.txt)给出相同的三个向下取整值。[热迹对照](controls716.txt)中，合并电通量、恢复旧切线、恢复旧第四矩、撤销无限尾改进、去掉额外真空移位，分别会使这组参数的早时刻检查失败。

这就满足[第一次联合伸长](../balance/JOINT.md)的全部输入。包括这一步在内的 63 次单轴伸长、3003 个中间周期和加倍入口与[前一证明第 4 节](README.md)使用同一证书。$`g=0.033`$，故 $`m_L\ge g/T=2/625`$。在 $`r\le0.707`$ 时用[既有结果](../twist/README.md) $`21/5591\gt2/625`$。局部极限所需的 $`g t_*\ge19`$、$`g t_*/(4h_*)\ge1/300`$ 均保持，故可用[谱测度传递](../limit/GNS.md)。证毕。

## 复算入口

在本目录执行。第一行只用标准库。第二行核验两种矩阵构造、各层特征多项式、区间符号与热迹。第三行从原始轨道图核对压缩并重新选取权重和向量。总次数 15 的输入可按[连通积分复算说明](../eighth/PREFIX.md)独立重建。

```sh
python3 -BOS replay.py --case 716
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --case 716 --alternate
python3 -BO replay.py --case 716 --raw --design
```
