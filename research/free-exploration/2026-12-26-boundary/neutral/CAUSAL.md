# 用过去的路径选转动方向

[研究记录](../../../2026-12-26-boundary.md) · [静态输入](README.md) · [局部时间窗法](FREQUENCY.md) · [常数](causal.py) · [输出](causal.txt) · [全路径检验](../innovations/FORCE.md)

在原均匀周期格 $`L\ge6,\ r=1`$ 的真空中，取任意一组面 $`\mathcal P`$，令 $`A`$ 为其边的并。只看下式的信号，外部仍可用所有其他边在整个时间轴上的任意函数。

```math
F=\sum_{p\in\mathcal P}\int a_p(t)(W_p(U_t)-w)\,dt .
```

时间权可以各不相同。下面给出 $`\rho(F,\mathcal B)`$ 的上界。前三个频率栏指每个系数的频率支撑，最后一栏仅要求所有系数支撑在同一个长为 1 的窗，且每张面的积分为零。

| 取面范围 | $`\lvert\omega\rvert\ge1`$ | $`\lvert\omega\rvert\ge4`$ | $`\lvert\omega\rvert\ge100`$ | 单位窗零积分 |
| --- | ---: | ---: | ---: | ---: |
| 单面 | 0.98899761 | 0.89163496 | 0.27287995 | 0.95951760 |
| 单一平面 | 0.99395539 | 0.93038198 | 0.31676837 | 0.97399324 |
| 任意平行平面 | 0.99415577 | 0.93163859 | 0.31690280 | 0.97445423 |
| 位置、方向任意 | 0.99801843 | 0.97286247 | 0.42416409 | 0.98948436 |

单位窗中不要求积分为零时，单面有 0.97593320，单平面横向两个余弦非正时有 0.98944429。任意取向一行即使所有基本面都能出现、权重在不同区域不同，也不损失体积因子。选面铺满全格时外部可能为空，此时真正有用的是下面的谱密度下界。

## 1. 路径得分的精确平方模

用 [SCORE](SCORE.md) 的标架，左乘导数记为 $`E_i`$，同边结构常数 $`c_{ijk}=-2\epsilon_{ijk}`$。令

```math
S_i=E_i\log\Omega,\qquad h_{ij}=E_j S_i,\qquad
V=\sum_p W_p,\qquad G_i=E_i V,\qquad M_{ij}=E_j G_i .
```

$`D=-\Delta/4-S\cdot E/2`$ 是正的真空生成元。过程的右对数微分为 $`dB=dB^0+S\,dt/2`$，$`B^0`$ 的各分量独立且二次变差为 $`dt/2`$。$`h`$ 不是对称矩阵。记 $`K=(h-h^t)/2`$，每边有 $`|K_e v_e|\le |S_e||v_e|`$。

取支撑在 $`A`$ 的转动 $`y(t)`$，有紧时间支撑，绝对连续，$`\dot y`$ 平方可积。现在允许它适应**全构型的过去**。相应随机变量为

```math
Z_y=2\int \dot y\cdot dB-\int y\cdot G\,dt,\qquad
\mathbb E[H Z_y]=\mathbb E[D_y H] .
\tag{1}
```

其中第一项用 Itô 积分。先取 $`\dot y`$ 为每段起点已知的阶梯函数，每项是过去的系数乘以后续一个确定转动。转动在该系数可见的时间上为零，故没有系数导数。可在较长区间允许各单项在末端不回零，按确定方向公式加上末端的 $`-y\cdot S`$ 边界项，相加后边界消失。适应的平方可积导数用阶梯函数逼近，在固定有限格和固定窗内漂移有界，端点项也收敛。对任意外部函数有 $`\mathbb E[Z_y\mid\mathcal B]=0`$，先测圆柱函数再取闭包。

**对数真空方程给出消去二阶导数的恒等式**

```math
D S=G,\qquad D h=M+\tfrac12 h h^t .
\tag{2}
```

第一式由 $`\Delta\log\Omega+|S|^2=-4(V+E_0)`$ 沿标架求导，利用 $`E_i`$ 与 $`\Delta`$ 对易及 $`(h-h^t)S=0`$。对任意光滑 $`f`$，

```math
\begin{aligned}
D E_j f-E_j D f
&=\tfrac12\sum_k (E_j S_k) E_k f+
\tfrac12\sum_{k,l} S_k c_{jkl} E_l f\\ &=\tfrac12\sum_l h_{jl}E_l f .
\end{aligned}
```

这里 $`\sum_k S_k c_{jkl}=h_{jl}-h_{lj}`$。取 $`f=S_i`$ 即得 (2) 的矩阵次序。

对 $`S(U_t)`$ 用 Itô 公式并分部积分，得 $`Z_y=\int(2\dot y-h^t y)\cdot dB^0`$。再对 $`y^t h y`$ 取导并积分，期望给出

```math
\mathbb E\int y^t(M+hh^t/2)y\,dt
=\mathbb E\int\dot y^t(h+h^t)y\,dt .
```

将其代入鞅等距，得到

```math
\boxed{\displaystyle
\mathbb E Z_y^2
=\mathbb E\int\big(2|\dot y|^2+2\dot y^t K y-y^t M y\big)\,dt .}
\tag{3}
```

若把不变导数当成对易偏导数，会漏掉中项。右端没有真空 Hessian 的范数。

## 2. 过去的指数平均

先固定空间方向 $`f=\sum_p u_p(W_p-w)`$，置 $`Y=(E_i f)_i`$，其余量沿用[单时刻矩](README.md)。$`m=\mathbb E|Y|^2`$。对 $`D`$ 的向量谱测度，总质量是 $`m`$，平均谱值为 $`v/4`$，以下用 $`\mu`$ 表示其统一上界。每个非零分量在某个出发顶点按伴随表示变换，所以支撑下端至少 $`d=2/6=1/3`$，见[单顶点 Casimir 比较](../SEPARATOR.md)。这是带荷量的下端，与物理单态隙无关。

给定 $`b\gt0`$，令

```math
X(t)=\int_{-\infty}^t e^{-b(t-s)}Y(U_s)\,ds,\qquad
J=\mathbb E(Y\cdot X)=\langle Y,(b+D)^{-1}Y\rangle .
```

可逆性给 $`\mathbb E[X\mid U_t]=(b+D)^{-1}Y(U_t)`$。由 $`\dot X=Y-bX`$、平稳性和 Jensen，

```math
J\ge m/(b+\mu),\qquad
\mathbb E|X|^2=J/b,\qquad
\mathbb E|\dot X|^2=m-bJ\le\mu J .
```

若 $`\mathbb E|K^t Y|^2\le A_*m`$，利用反对称性和带荷下端，

```math
\begin{aligned}
|\mathbb E\dot X^t K X|
&=|\mathbb E Y^t K[(b+D)^{-1}Y-(J/m)Y]|\\ &\le\sqrt{A_*m}\sqrt{J/(b+d)-J^2/m}
\le J\sqrt{A_*(\mu-d)/(b+d)} .
\end{aligned}
```

这里在取条件期望之后才减去平行分量。

## 3. 所有面上的不同时间权

把 $`m,J`$ 视作作用在面系数向量上的二次型矩阵。设 $`y(t)=\sum_p v_p(t) X_p(t)`$，每张面的 $`X_p`$ 按上一节单独构造，$`v_p`$ 是确定的光滑紧支撑权。平稳可逆性使 $`\mathbb E\, X_p\cdot \dot X_q=0`$，因为 $`\mathbb E\, X_p\cdot Y_q=J_{pq}=J_{qp}`$。还需要处理 (3) 中的 $`\dot v_p v_q`$ 项。若不同位置、方向的系数任意，不能仅凭反对称性删去这项。

实际有 $`\mathbb E X_p^t K X_q=0`$。异面若无公共边，由 $`K`$ 的单边分块立即可知。若有公共边，恰有一条。取保持该边方向、交换两面的格点等距变换。共面时反射横向轴，垂直时交换带符号的两条横向轴。公共边标架不变，$`K_e`$ 不变，两个梯度分量交换，整个真空路径律不变。结果由反对称性为零。这一步只用于均匀各向同性周期格。

若沿观测边有 $`-M\preceq C I`$（只取对称部分），由 (1)、(3) 有

```math
\begin{aligned}
\mathbb E F Z_y &=\int a^t J v\,dt ,\\ \mathbb E Z_y^2 &\le \frac{2}{b}\int
(\dot v^t J\dot v+B^2 v^t J v)\,dt ,\\ B^2&=b\mu+C/2+b\sqrt{A_*(\mu-d)/(b+d)},\qquad
\alpha=b/(b+\mu).
\end{aligned}
```

对第一行减去外部预测，作 Cauchy–Schwarz，并取 $`v=(-\partial_t^2+B^2)^{-1}a`$，可先用紧支撑光滑函数在一阶 Sobolev 范数逼近。这个选取只沿时间卷积，空间支撑不扩大。由 $`bJ\succeq\alpha m`$，剩余与原始的谱密度矩阵满足

```math
S_\perp(\omega)\succeq
\frac{\alpha\, m}{2(B^2+\omega^2)},\qquad
S(\omega)\preceq \frac{m}{2\omega^2}\quad(\omega\ne0).
\tag{4}
```

第一式作为积分不等式对所有测试成立，因此在几乎处处成立。后式是[原始谱的一阶矩](FREQUENCY.md)。取 $`b=|\omega|`$，故高频处最大相关为 $`O(|\omega|^{-1/2})`$。对固定频带下端 $`\omega_0\gt0`$，用同一个 $`b`$ 时方差比例至少为 $`\alpha\omega_0^2/(B^2+\omega_0^2)`$。

有限窗的核比较仍用[时间窗证明](FREQUENCY.md)第 3 节，替换那里谱下界中的常数。即使对于不同面权重，也可将原协方差写成 $`\sum_\lambda K_\lambda\otimes\nu_\lambda`$，其中 $`\nu_\lambda`$ 是各个本征投影在这组信号上的正半定 Gram 矩阵，且 $`\sum_\lambda \lambda\nu_\lambda=m/4`$。标量核比较与每个正矩阵作张量积再求和即可，不需要不同能级的矩阵同时对角化。

## 4. 输入常数及不同方向的抵消

下表固定 $`\sum_p u_p^2=1`$。前两行的静态量见[单时刻矩](README.md)。各平行平面上的面来自不相交的切向边，故导数矩阵分块。多平面时，一条边碰到的四张面中活动边数至多 $`4,4,2,2`$，须用 $`C=12`$。所有情形中 $`A_*`$ 可用 $`6k/m_{\min}`$，其中 $`k`$ 是同时在一条边上出现的观测面数上界。确实，$`|Y_e|^2\le k\sum_{p\ni e}u_p^2`$，而[每边压力估计](../pressure/README.md)给出 $`\mathbb E|S_e|^2\le1.5`$。

| 面 | $`m`$ 至少 | $`\mu`$ 至多 | $`C`$ | $`k`$ |
| --- | ---: | ---: | ---: | ---: |
| 一个 | 2.508 | 3.784689 | 7 | 1 |
| 一个平面 | 1.782 | 5.12289563 | 10 | 2 |
| 平行平面 | 1.782 | 5.12289563 | 12 | 2 |
| 任意取向 | 1.25707385 | 9.72380177 | 16 | 4 |

**任意取向。** 对每条固定边 $`e`$，把它的四个面上的梯度 $`Y_{ep}=\nabla_e W_p`$ 分别看成对边 $`i_p`$ 的线性函数。这里的对边指面内与 $`e`$ 平行的另一条边。这四条对边互异且不共面。对每个 $`Y_{ep}`$ 的三个分量，用 [SCORE](SCORE.md) 第 2 节的不可预测变量，只转动 $`i_p`$，得三维列 $`Z_p`$。另一个面的 $`Y_{eq}`$ 以及 $`Z_q`$ 都不依赖 $`i_p`$，后者因为磁导数只用与 $`i_q`$ 共面的边。故不同 $`Z_p`$ 正交，且 $`\mathbb E Y_{eq}\cdot Z_p=0`$。

将三个分量的 (4) 式合计。混合导数平方为 $`2+W_p^2`$，其均值 $`2+z`$；只沿 $`i_p`$ 的三个 Hessian 模平方之和是 $`3(1-W_p^2)`$。因[自旋 1 正性](CURRENT.md)给 $`z\ge1/4`$，相应 $`v\le2+3(1-z)/(2+z)\le3`$。对每个滞后时刻，三分量磁项之和至多 $`4(2w+z)`$，这里用 $`W_q\le1`$。故可用 $`C_0=4(2w+z)/(2+z)\le 4(2\cdot0.455+0.373)/(2+0.373)`$。按 [SCORE](SCORE.md) 取指数权，Bessel 不等式给出

```math
\mathbb E\Big|\sum_{p\ni e}u_p Y_{ep}\Big|^2
\ge\sum_{p\ni e}u_p^2\frac{(\mathbb E Y_{ep}\cdot Z_p)^2}{\mathbb E|Z_p|^2}
\ge \frac{9/4}{3+2\sqrt{2 C_0}}\sum_{p\ni e}u_p^2 .
```

每张面出现四次，得到表中下界。各面混合二阶导数来自不同有序边对，平方和均值为 $`12(2+z)`$。同边 Hessian 块为负的面加权和乘三维单位阵，Cauchy–Schwarz 给出总平方均值至多 $`48z`$。所以 $`4\mu`$ 可取 $`2+(24+60z)/m_{\min}`$。

## 5. 零频仍须核实什么

若所有原始信号有 $`S(0)\preceq S_0 I`$，由正谱表示 $`S(\omega)\preceq S(0)`$。把这个界与 (4) 的高频上界取较小值，则所有时间权的剩余方差比例至少为

```math
\frac{\alpha}{1+2B^2 S_0/m_{\min}}.
```

证明只需用 $`m\succeq m_{\min} I`$，分频率比较。任意方向取 $`b=3`$ 时可以用 $`0.23577858/(1+94.14375533 S_0)`$。下一步[把全部这一类信号的零频问题化为一个数](KUBO.md)。下界 (4) 在零附近有用，但不能独自上界 $`S(0)`$。

```bash
python3 -BOS causal.py
```
