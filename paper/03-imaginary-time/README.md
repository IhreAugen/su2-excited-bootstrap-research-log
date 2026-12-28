# 第三篇　有限精度的虚时间观测能否看见所有慢态

[三篇的分工](../README.md) · [原稿](../no-band-counting-2026-12-27/manuscript.pdf) · [窗口与反例](../../research/free-exploration/2026-12-26-boundary/reveal/README.md)

**[周期热迹主稿](PERIODIC.md)**　[定理 3 的两盒输入](ENERGY.md)给出 $`0\le r\le0.66069`$ 的全体积结果。[定理 4](HALF.md)利用奇时间频率配对，将范围推进到 $`0\le r\le0.69154`$。可手核的四向传播和双时间证书分列。[整数程序](four_axes.py)只依赖标准库。下文保留有限精度观测这一独立方法和反例。

**方法分稿。** 给定一段虚时间的粗读数，窗口两端还能共享多少信息？若残留足够小，慢本征函数就必须在这些读数上留下信号。这给出排除漏态的条件判据。均匀 $`r=1`$ 模型中，两段读数自身的相关还没有得到所需的一致估计。

## 1　两个不同的相关量

三维周期格上取 $`G=h-rW`$ 的正真空 $`\Omega`$。令 $`D=\Omega^{-1}(G-E_0)\Omega`$，$`\mu=\Omega^2dU`$。用 $`e^{-tD}`$ 的平稳可逆路径。目标谱隙 $`\lambda`$ 取在选定对称群的不变空间去掉常数以后。只平均规范群时得到物理隙，再平均中心翻转时得到中性隙。

在 $`[0,R]`$ 内按时间反射对称的日程读一个有限字 $`Y`$，在 $`[3R,4R]`$ 内反向读字 $`Y'`$。**第一种量** $`\gamma`$ 要对每个正概率的原始字，控制其条件律下两个端点完整构型的最大相关。**第二种量** $`\rho`$ 控制两窗读数任意中心化非线性函数的相关，采用以下群平均。只保留概率 $`p_i\gt0`$ 的字，设

```math
v_i=\sqrt{p_i},\qquad u_i=1_{\{Y=i\}}/v_i,\qquad
M_{ij}=\mathbb E[(\mathcal A u_i)(\mathcal A u_j)'],\qquad
\rho=\lVert M-vv^\top\rVert .
```

每个窗口用同一个群元素作用于整段构型后读字。两窗的群积分相互独立。若按每个采样时刻分别平均，可能抹掉原有的慢信号。单点概率仍用未平均前的字概率，$`\mathcal A`$ 作为路径空间上的正交投影工作。

## 2　可见性及最优性

令 $`z=e^{-R\lambda}`$。若 $`0\le\gamma\lt1`$，则

```math
z^2\frac{(z-\gamma)_+}{1-\gamma}\le\rho\le z^2.
```

**证明。** 写 $`w_c=\sum_i c_i u_i`$，$`g_c=\mathbb E[\mathcal A w_c\mid U(R)]`$。时间反射与 Markov 性给出 $`c^\top M d=\langle g_c,e^{-2RD}g_d\rangle_\mu`$。于是 $`M\succeq0`$ 且 $`Mv=v`$。对 $`c\perp v`$，$`g_c`$ 中心化并在目标不变空间中，范数至多 $`\lVert c\rVert`$，得上界。

取实归一最低非恒定本征函数 $`f`$，记 $`f_s=f(U(s))`$。时间反射给出 $`a=\lVert\mathbb E[f_R\mid Y]\rVert_2^2=\lVert\mathbb E[f_0\mid Y]\rVert_2^2`$。先分解全协方差，再对条件方差用 Cauchy–Schwarz，

```math
z=\mathbb E[f_0 f_R]\le a+\gamma(1-a).
```

若 $`a\gt0`$，以 $`\mathbb E[f_R\mid Y]/\sqrt a`$ 作为记录向量。由于 $`f_R`$ 群不变，平均后对应的 $`g_c`$ 与 $`f`$ 的内积是 $`\sqrt a`$。Gram 表示中只保留这个方向，得 $`\rho\ge z^2a`$。若 $`a=0`$，上式已给出 $`z\le\gamma`$。

在平稳二态链上读窗口中点的符号，再乘均值为 $`s`$ 的独立符号噪声。直接算得 $`a=zs^2`$、$`\gamma=(z-a)/(1-a)`$、$`\rho=z^2a`$。因此仅凭逐字条件相关，不能普遍改善所得三次根。见[逐步推导](../../research/free-exploration/2026-12-27-independent/OBSERVATION.md)和[有理算例](../../research/free-exploration/2026-12-27-independent/evidence/windows.txt)。

## 3　怎样实现条件混合

在每条边可见时，令 $`N=3L^3`$，取

```math
\tau=(128\max(1,r))^{-1},\quad
\delta=\tau/128,\quad
m=2(1+\lceil\log_2(500NL)\rceil),\quad R=m\tau .
```

只在内部时刻 $`j\tau`$ 读直径至多 $`\delta`$ 的球面格。给定窗口两端以及全部内字，整段更新一条边的条件路径。两行热核乘未来权后，因对数似然比振幅至多 $`3/8`$，一步失配率可取 $`1/8`$。将第 $`j`$ 段失配率按 $`2^{\min(j,m-1-j)}`$ 加权。共面邻边的总影响至多 $`(12/128)(19/3)=19/32`$。反复轮流更新得加权上界 $`64/13`$。对中段和全部边取并集界，再利用给定中点后左右两侧的条件独立性，得到 $`\gamma\le1/(100L)`$。从中点的总变差到端点最大相关还使用双向条件核的收缩，详见[完整证明第 2 节](../../research/free-exploration/2026-12-27-independent/OBSERVATION.md)。

允许隐藏有界共面连通块时，改用[分块桥](../../research/free-exploration/2026-12-26-boundary/reveal/BRIDGE.md)和[稀疏字母表](../../research/free-exploration/2026-12-26-boundary/reveal/ALPHABET.md)。用坐标平面构造时须取整数间距参数 $`a\ge3`$。$`L=7,a=7/2`$ 的 [108 条隐藏边反例](../../research/free-exploration/2026-12-27-independent/evidence/geometry.txt)说明不能直接推广这个计数。

## 4　物理目标还差什么

若 $`R/\log L\to C\in(0,\infty)`$，上面的双向不等式给出

```math
\rho_L\le L^{-\alpha}\quad\Longrightarrow\quad
\liminf_L\lambda_L\ge C^{-1}\min(1,\alpha/3).
```

反向由上界立即得到。若群平均只保留中性扇区，还要独立控制[单通量](../../research/free-exploration/2026-12-26-boundary/flux/README.md)。另一种选择是[单时刻、变精度对照](../../research/free-exploration/2026-12-27-independent/SNAPSHOT.md)。它允许固定时间，却要求很大的字母表。

已有[真实稀有坏块](../../research/free-exploration/2026-12-26-boundary/reveal/RARE.md)排除了直接取随机掩码下最坏分量预测力的做法。送审前应在有相互作用的区间独立控制真实记录矩阵，或给出有实质约束力的可算例子。用已经知道的谱隙反推记录衰减再代回判据，会形成循环。
