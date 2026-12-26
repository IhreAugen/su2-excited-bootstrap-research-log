# 沿途只检验一个方向的零动量

[研究记录](../../../2026-12-26-boundary.md) · [单边概率估计](DENSITY.md) · [真空消去引理](CANCEL.md) · [中性版本](../flux/UNWIND.md) · [三步路径](../probe/README.md)

采用原三维均匀周期模型 $`H_L(s)=h-sV`$，$`L\ge6`$，且保留完整单边 Hilbert 空间。在无外荷物理空间上，中心变号给出三个位的通量 $`b`$，能量均减去唯一真空能。记 $`m_L`$ 为全物理谱隙。用 $`M=L^3`$ 表示顶点数，本节的计数以顶点为单位。

本页从单轴开始。[全部零动量](ZERO.md)与[完全立方标量](SCALAR.md)继续缩小所需输入。[磁量版本](MAGNETIC.md)分开沿途与终点，[谱重版本](WEIGHT.md)还允许沿途有一小部分低能谱权。[薄片配对](PAIR.md)只问局域极限，[坐标子群](AXIS.md)与[混合表示](MIXED.md)保留各自的有限格条件。

## 1. 条件定理

令 $`K_L`$ 为平移群的一个子群，$`q_L=|K_L|`$。记 $`\delta_L(s)`$ 为同时满足**零中心通量和对 $`K_L`$ 不变**的去真空谱隙。可以取沿第一轴的全部平移，此时 $`q_L=L`$，仅固定一个动量分量 $`k_x=0`$。对任意目标序列 $`0\le r_L\le1`$，若

```math
\liminf_L\inf_{0\le s\le r_L}\delta_L(s)\gt0,\qquad
q_L=O(M^{1/2-\epsilon})\quad\text{对某个 }\epsilon\gt0 ,
\tag{1}
```

则有

```math
\liminf_L m_L(r_L)\ \ge\,
\tfrac14\liminf_L \delta_L(r_L).
\tag{2}
```

这把[沿途只检验中性隙](../flux/UNWIND.md)进一步缩小到了一个方向零动量。取最小隙点为目标，得沿整段的体积一致正隙等价。已有[小参数界](../../2026-12-26-gap/DRIFT.md)使 $`r_L=1`$ 时只需在 $`[2/9,1]`$ 验证 (1)。用[三步探针核](../probe/README.md)时，把第二个窗口在 $`K_L`$ 上平移取平均即可。每个非负谱权变成该能级中群平均投影的模平方，原来的稠密性投影后保留。

还可以把第二个条件换成较弱的计数。在每个目标点，若存在与体积无关的 $`a\lt\liminf_L\delta_L(r_L)/4`$，只考虑相对能量在 $`[0,a]`$ 的谱。若在任一固定通量中，其维数至多 $`O(M^{1/2-\epsilon})`$，则 $`\liminf m_L(r_L)\ge a`$。这个版本也允许取全部平移群。第 2 节在 (1) 下自动给所需维数，**不使用强耦合的带计数**。取三个动量分量均为零时，仅靠该节还不能满足这个维数条件。

## 2. 每个平移特征最多一个低态

固定格和一个耦合点。记 $`\delta=\delta_L`$。在真空变换后用 $`d\mu=\Omega^2dU`$ 和 $`D=\Omega^{-1}(H-E_0)\Omega`$。正二次型为 $`\mathcal E(f)=\frac14\int|\nabla f|^2d\mu`$，复函数取 Hermitian 模。任取同一通量、同一 $`K_L`$ 特征的两个正交归一复本征函数 $`f,g`$，能量上界为 $`\lambda`$。把它们作成列 $`F=(f,g)^t`$，取

```math
R=FF^*,\qquad h_F=F^*F .
```

每个矩阵元都落在不变空间，$`\mathbb E R=I_2`$。因为 $`\int h_F^2d\mu\ge4`$，将不变隙用于矩阵元得

```math
\tfrac{\delta}{2}\int h_F^2d\mu
\le \delta\left(\int h_F^2d\mu-2\right)
\le \sum_{i,j}\mathcal E(R_{ij}).
```

对每个实导数 $`\partial`$ 有

```math
\|\partial R\|_{\rm HS}^2=
2 h_F|\partial F|^2+2\operatorname{Re}\big((F^*\partial F)^2\big)
\le 2h_F|\partial F|^2+\tfrac12|\partial h_F|^2 .
```

以 $`h_F F`$ 测试本征方程取实部，得到

```math
\frac14\int h_F|\nabla F|^2d\mu
\le\lambda\int h_F^2d\mu-\tfrac12\mathcal E(h_F).
```

合并后右侧矩阵能量至多 $`2\lambda\int h_F^2d\mu-\mathcal E(h_F)/2`$，所以 $`\lambda\ge\delta/4`$。两个函数可以有不同能量。使用 $`u^2`$ 的实符号证明不能直接用于复平移特征，这里的外积避免了这个问题。

在指定通量内，所有平移在物理空间保持该限制，彼此对易。故低于 $`\delta/4`$ 的每个 $`K_L`$ 特征至多贡献一维，而且该直线一定也是**所有平移**的本征线。对单个归一态 $`f`$，用 $`|f|^2 f`$ 测试本征方程和 $`|\nabla|f|^2|^2\le4|f|^2|\nabla f|^2`$ 得

```math
\delta(\|f\|_4^4-1)\le\mathcal E(|f|^2)
\le\tfrac43\lambda\|f\|_4^4,\qquad \|f\|_4^4\le3/2
\quad(\lambda\le\delta/4).
\tag{3}
```

## 3. 过滤一个单边投影

固定 $`0\lt a_0\lt a\lt\liminf\delta_L(r_L)/4`$，以下只看足够大的体积。沿途真空导数只用不变子空间。[谱流的公式](../flux/LOCAL.md)仍给保持规范、中心和平移的酉 $`U`$，把乘积常数 $`\mathbf0`$ 变成真实真空 $`\Omega`$。其正反共轭在体积上一致准局域。切回乘积表示，记

```math
D'=U^*(H-E_0)U,\quad Q_e=I-|1_e\rangle\langle1_e|,
\quad Q_B=I-\prod_{e\in B}(I-Q_e).
```

这里 $`1_e`$ 是单边归一 Haar 常数。$`Q_B`$ 检测盒内至少有一条非零自旋边。与[绕行检验](../flux/CROSS.md)不同，整数自旋也包括。每个投影都保持规范和中心。对目标点指定通量、能量不超过 $`a`$ 的每个归一平移本征态 $`\phi_i=U^*(f_i\Omega)`$，有[单边估计](DENSITY.md)

```math
p_i=\max_e\langle\phi_i,Q_e\phi_i\rangle\le C M^{-1/2}.
\tag{4}
```

记这些态的联合投影为 $`P`$。真空若在其中则 $`p=0`$。假设有一个正能量不超过 $`a_0`$ 的态 $`\phi_i`$。选达到 $`p_i`$ 的边，固定一个实偶 Schwartz 核 $`b(t)`$，其 Fourier 变换支撑于 $`(-(a-a_0),a-a_0)`$，零点为 1，绝对值至多 1。令

```math
A=\int b(t)e^{itD'}Q_e e^{-itD'}dt .
```

按能级差及对称性，

```math
A\phi_i=P A\phi_i,\qquad
\|A\phi_i\|\le\sqrt{p_i},\qquad
\langle\phi_i,A\phi_i\rangle=p_i .
\tag{5}
```

$`A`$ 自伴且 $`A\mathbf0=0`$，这个结论直接来自 $`Q_e\mathbf0=0`$。按[局域传播](../flux/LOCAL.md)对两次谱流共轭和中间实时间演化逐步截断，半径 $`R`$ 盒 $`B`$ 内有近似 $`A_B`$，误差 $`\eta_R\le C_k(1+R)^{-k}`$，任意 $`k`$。可把总半径分成三份，实时间部分在 $`|t|\le cR`$ 内用有限传播，其余用 $`b`$ 的尾。前后近似的支撑体积只产生多项式因子。因真空为乘积，$`\|A_B\mathbf0\|\le\eta_R`$ 等价于 $`\|A_B(I-Q_B)\|\le\eta_R`$。自伴近似下得 $`\|(I-Q_B)A\|\le2\eta_R`$。于是

```math
\begin{aligned}
p_i&\le2\eta_R+\|Q_B\phi_i\|\,\|Q_B P\|\,\|A\phi_i\|\\ &\le 2\eta_R+ |B|\left(\sum_{j\in P}p_j\right)^{1/2}p_i .
\end{aligned}
\tag{6}
```

这里 $`\|Q_B P\|^2\le\operatorname{Tr}(P Q_B)`$，并用了投影的并集界。即使有近简并，也没有对每个能级之间的微小间隔作滤波。

## 4. 结束证明

由第 2 节及 (4)，指定通量内 $`\sum_{j\in P} p_j=O(M^{-\epsilon})`$。取 $`R=\lfloor M^{\epsilon/12}\rfloor`$，可先减小 $`\epsilon`$ 到不超过 $`1/2`$。则 (6) 的反馈系数是 $`O(M^{-\epsilon/4})`$，并有 $`p_i\le4\eta_R=o(1/M)`$。然而 $`\phi_i`$ 正交于乘积真空，至少一条边必须非零，故 $`1\le\sum_e\langle Q_e\rangle_i\le3M p_i`$，矛盾。取 $`a_0`$ 逼近目标即得 (2)。若只假设低维数界，则取 $`a_0\uparrow a`$。

第 3 节说明还可以只要求所有低态单边概率**之和**以某个幂次趋于零。若知道某个低态在所保持的通量内有固定间隔，则可把滤波支撑进一步缩小到仅保留该直线。此时只需 $`p_i\to0`$，因为 (6) 中可取 $`R=\lfloor p_i^{-1/12}\rfloor`$，并用 $`p_i\ge1/(3M)`$。这给出了[奇通量结论](../flux/UNWIND.md)的另一个证明，甚至不需检测绕行几何。

本页是条件定理。还未证明在原均匀 $`r=1`$ 上，式 (1) 的不变隙沿途有正下界。
