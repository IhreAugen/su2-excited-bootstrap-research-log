# 用少量占据位置选出一个可以制备低态的稀疏区域

[主定理](ZERO.md) · [局域滤波](FILTER.md) · [占据上界](SMALL.md) · [双副本](DOUBLE.md) · [小规模检查](pinning.py)

写 $`R=\lceil(\log M)^6\rceil`$。凡顶点集大小对每个固定 $`k`$ 都至多 $`C_k\sqrt M/(\log M)^k`$，下文称为稀疏集。取固定次数的半径 $`R`$ 增厚后仍然稀疏。几何不要求连通，也不依赖选择某一条空间轴。

假设有[主定理](ZERO.md)中的正能量 $`\lambda\le a_0`$ 本征态。在乘积表示记为 $`\phi`$，能量算符 $`D'`$，动量 $`k_0`$，通量 $`b_0`$。在 $`\phi`$ 上同时测量所有顶点的 $`Q_x`$，记随机占据集合为 $`S`$。它几乎必然非空，因为 $`\phi`$ 正交于乘积常数。由[单边概率](SMALL.md)，$`\mathbb E |S|`$ 满足稀疏集的大小上界。

**要证**存在一个确定稀疏集 $`Y`$、顶点 $`z`$ 及归一物理向量 $`v`$，满足

```math
P_{Y^c}v=v,\qquad (I-P_{\{z\}^R})v=v,\qquad
\|[I-\mathbf1_{(0,a_1]}(D')]v\|=O(M^{-\infty}).
\tag{1}
```

其中 $`P_B`$ 表示 $`B`$ 内处处未占据，$`v`$ 仍有通量 $`b_0`$，允许改变动量。条件一要求所有激发都在 $`Y`$，条件二要求有一个已知的位置附近必有占据。最后的误差比任意固定负幂更小。

## 1. 所有概率足够大的小图样都能在同一个样本中找到

令 $`m=\lceil\log_2 M\rceil+1`$，$`\theta=(4M)^{-m}`$。取顶点集 $`A`$，$`|A|\le m`$，记

```math
F_A=\prod_{x\in A}Q_x,\qquad
p_A=\Pr(A\subset S).
```

若 $`p_A\ge\theta`$，则一个样本不含 $`A`$ 的任何半径 $`R`$ 近似平移副本的概率至多

```math
\left(Cm e^{-c\sqrt R}/\theta\right)^2 .
\tag{2}
```

这里副本要求有一个平移 $`y`$，使每个 $`x+y,\ x\in A`$ 距某个占据顶点不超过 $`R`$。允许同一占据顶点满足多项。

为证 (2)，先对 $`F_A`$ 取所有平移的平均 $`\overline F_A`$，保持动量、通量和规范。[同扇区隔离](RANK.md)给出一个固定宽度，$`\phi`$ 在该宽度内只有自己。用[第一种频率核](FILTER.md)取支撑小于该宽度的滤波。因为 $`\phi`$ 是平移特征态，有精确等式

```math
\mathcal F_b(\overline F_A)\phi=p_A\phi .
\tag{3}
```

设 $`J_A`$ 是不存在上述副本的事件投影。对每一个 $`y`$，它投到至少一个 $`\{x+y\}^R`$ 完全空的空间，故对任意向量 $`w`$ 有

```math
\|J_Aw\|\le\sum_{x\in A}\|P_{\{x+y\}^R}w\| .
```

把 $`w`$ 取成 $`\tau'_t(\alpha_y F_A)\phi`$，其中 $`\alpha_y`$ 是平移共轭。演化后的单点因子彼此对易且范数至多 1，可把指定点的因子移到最左。对 $`|t|\le c_1R`$ 用[滤波文的式 (4)](FILTER.md)；更长时间用核的快速尾。对平移取平均得到 $`\|J_A\mathcal F_b(\overline F_A)\phi\|\le Cm e^{-c\sqrt R}`$。由 (3) 得 (2)。

小图样总数至多 $`(m+1) M^m`$。对 (2) 用并集界，失败概率趋零，因为 $`\sqrt R\ge(\log M)^3`$，对数损失只到 $`O(\log^2 M)`$。与此同时，$`|S|\le 2\mathbb E|S|`$ 的概率至少为一半。取一个同时满足这两类条件的样本 $`S_0`$。于是

```math
D=S_0^R\ \text{稀疏},\qquad
\mathcal V(A)=\{y:A+y\subset D\}\ne\varnothing
\quad(|A|\le m,\ p_A\ge\theta).
\tag{4}
```

无需对整个随机支撑取得单个高概率模式。

## 2. 每加一个顶点至少减半一次

从 $`A=\varnothing`$ 开始，此时 $`p_A=1,\ |\mathcal V(A)|=M`$。给定已选 $`A`$，定义确定集合

```math
X_A=\left\{x:|\{y\in\mathcal V(A):x+y\in D\}|
\ge\tfrac12|\mathcal V(A)|\right\}.
```

按平移数两次数点，$`|X_A|\le2|D|`$。如果存在 $`x\notin X_A`$ 满足

```math
\Pr(x\in S\mid A\subset S)\ge1/(4M),
```

就将它加入 $`A`$。这一步使 $`|\mathcal V(A)|`$ 严格降到之前的一半以下，同时保留 $`p_A\ge(4M)^{-|A|}`$。由 (4) 不能降为零。因此至多 $`\lceil\log_2 M\rceil`$ 步必停。大格上初始 $`X_\varnothing`$ 为空，因 $`|D|/M\to0`$。而 $`S`$ 非空，所以至少进行了一步。

令 $`X=X_A`$ 为停止时集合，选 $`z\in A`$。由并集界，

```math
\Pr(A\subset S\subset X)\ge\tfrac34 p_A\ge\tfrac34\theta .
\tag{5}
```

这是把随机稀疏变成固定稀疏支撑的关键。仅知道 $`\mathbb E|S|`$ 小，不能直接将状态截到一个预选区域。

## 3. 截取后重新滤波

令 $`E=F_A P_{X^c}`$ 为 (5) 的投影。截取本身可能升高能量。取[第一种核](FILTER.md)使 $`\widehat b(0)=1`$ 且支撑在 $`(-(a_1-a_0),a_1-a_0)`$，并令

```math
w=\int b(t)e^{it(D'-\lambda)} E\phi\,dt .
```

它不含真空，因为 $`A\ne\varnothing`$，能量在 $`(0,a_1]`$，而且

```math
\|w\|\ge|\langle\phi,w\rangle|
=\langle\phi,E\phi\rangle\ge3\theta/4.
\tag{6}
```

这一步可以改变动量。所有占据投影和动力学都保留规范及通量，故这些标签不变。

取 $`Y=X^R`$。若 $`y\notin Y`$，则 $`P_{\{y\}^R}E=E`$，由[投影局域界](FILTER.md)，

```math
\|Q_y e^{itD'}E\phi\|=\|\tau'_{-t}(Q_y) E\phi\|
\le C e^{-c\sqrt R}\qquad(|t|\le c_1 R).
```

同理，因 $`Q_z E=E`$，有 $`\|P_{\{z\}^R}e^{itD'} E\phi\|\le C e^{-c\sqrt R}`$。积分、对至多 $`M`$ 个点求和、除以 (6)，总误差仍为 $`O(M^{-\infty})`$。将 $`w/\|w\|`$ 正交投到 (1) 前两条件并归一化，向量只变该量级，即得所需 $`v`$。
