# 全强度观测的窗端误差和只用边缘分布的判据

[索引](README.md) · [条件层、观测及投影算符](GAUSS.md) · [细网格正删减的障碍](SLAB.md) · [常数核验](endpoint.py)

沿用[逐渐揭示](GAUSS.md)第 1、2 节。固定 $`r=1`$，格子边长 $`L\ge6`$，每张法向层有 $`n=L^2`$ 个站。层外全部历史为 $`Y`$，条件层为 $`\nu`$，当前行为 $`S=X(0)`$。下文的 $`H`$ 是正整数半窗长。

本页走到观测强度 $`s=1`$。第一步显式控制任意单时刻函数的后验方差。第二步把达到这个终点之前的方差损失写成只用各强度**边缘分布**的检验。它不需要跟踪同一套随机记录的首次越界，也不必在每个强度上先满足 $`1/L`$ 的失败率。

## 1. 完全抵消层内耦合

每个横向邻边 $`ij`$ 的信号为 $`Z_e=X_i+R_e X_j`$，观测为 $`O_s=s Z+W_s^0`$，噪声在强度轴上为标准柱状 Brownian 运动。写 $`V_s=\operatorname{Var}_s F(S)`$，固定 $`Y`$，对真实层与观测平均。记

```math
 C_1=\tfrac43 e^{64/3},\qquad \theta_1=e^{-27}.
```

**定理。** 对任意连续外部、任意单时刻实形式域信号 $`F`$，

```math
 \boxed{\displaystyle
 \mathbb E V_1
 \le C_1\mathcal E_A^\nu(F)
  +2n e^{-\theta_1 H}\operatorname{Var}_\nu F .}
\tag{1}
```

窗长系数仍很大。与[弱剩余耦合界](GAUSS.md)相比，动能系数缩小十六倍，这里不保留正的剩余耦合。还可以让 $`H`$ 趋于无穷，选用同一个整轴白噪声的限制。条件期望的鞅收敛使整轴观测的残差只剩第一项。

**内部项。** 固定观测记录 $`O=O_1`$ 和全层两端 $`D=(X(-H),X(H))`$。因为 $`\frac12|Z_e|^2=1+W_e`$，层内磁权被观测似然抵消，条件历史按站点独立。两端原有的任意联合消息已经固定。方差张量化给

```math
\begin{aligned}
 \mathbb E\operatorname{Var}(F\mid O,D)
 &\le\sum_i\mathbb E\operatorname{Var}(F\mid O,D,S_{-i})\\  &\le\sum_i\mathbb E_\nu\operatorname{Var}(F\mid S_{-i})
 \le C_1\mathcal E_A^\nu(F).
\end{aligned}
\tag{2}
```

$`S_{-i}`$ 是其他站的当前值。第二行先减少条件信息，再用原条件单站密度比和三球谱隙，见[单站比较 (2)](GAUSS.md)。对任意给定的极端观测无需验证单站 Poincaré 常数。还剩 $`\mathbb E\operatorname{Var}(\mathbb E[F\mid O,D]\mid O)`$。

## 2. 保留端点权的单站传播

先在一个单位时间段 $`[0,1]`$ 书写。这个区间局部平移自物理时间，与强度参数无关。每个站在四份观测中出现，记 $`A_{ie}=I`$ 或 $`R_e`$，$`B(t)=\sum_{e\ni i}\int_0^t A_{ie}^{\mathsf T}dO_e`$，$`B_c=B-\int_0^1 B`$，$`J=\int_0^1|B_c|^2`$。单站核是[前页 (11)](GAUSS.md)。分部积分，去掉入口和出口各自的正因子，得

```math
 \widetilde K(x,y)=p_1(x,y)\,
 \mathbb E_{\rm br}^{x,y}
 \exp\!\left(-\int_0^1 B_c\cdot dX_i\right).
```

入口出口因子可以依赖记录，后续估计只用交叉比，故它们消去。分部积分先在独立参考噪声与自由桥的乘积空间中作，常向量 $`\int_0^1 B`$ 乘的是 $`X_i(1)-X_i(0)`$。给定几乎每条记录后，被积函数确定，后半段可反向积分。参见[空段桥的处理](GAUSS.md)第 3.2 节。

写 $`P=\sup p_{1/2}`$，$`p=\inf p_1`$，$`a(J)=3\sqrt J/4+J/2`$。有

```math
 \frac{p^2}{P} e^{-a(J)}
 \le\widetilde K(x,y)\le P e^{a(J)}
 \quad\text{几乎处处}.
\tag{3}
```

对桥均值用 Cauchy 分成两个半段。任一半段相对从该端出发的自由运动，密度不超过 $`P/p_1(x,y)`$。两倍积分在一半上的漂移绝对值至多 $`\frac32\int_{\rm half}|B_c|`$，二次变差至多 $`2\int_{\rm half}|B_c|^2`$。对指数用鞅估计，再将两段的上界取几何平均，得上侧。对负号作同一估计，由正负指数均值乘积至少为一得下侧。

三球自由核满足

```math
 P\lt 12,\qquad p\gt 0.0088,\qquad \log(P/p)\lt7.25 .
\tag{4}
```

对角为最大，对径为最小。后者例如用交换两个候选终点的赤道反射，起点在较近一侧，首次命中之后的贡献相同，未命中部分只增加同侧核。[有理证书](endpoint.py)按 $`\sum_{k\ge0}(\pm1)^k(k+1)^2e^{-k(k+2)t/4}`$ 取部分和并包住尾项。

给定对端固定的终端消息，改变起点后，一步正变换的任意两行的密度比最大最小之比不超过 $`R^2`$，其中

```math
 R=(P/p)^2 e^{2a(J)} .
```

这是因为正变换中对端消息在行比中消失，(3) 给出交叉比。按[总变差与似然比](../reveal/BRIDGE.md)第 2 节的估计，总变差至多

```math
 \tau=\frac{R-1}{R+1}\le 1-1/R .
\tag{5}
```

对末端精确固定的桥，向当前行推进时，未走的核已经给出正消息。反方向同理。这里所用的是端点几乎处处的估计，所有有限节点的条件联合律有密度。

现在给定第一份真实物理路径 $`X`$。每个单位段的 $`B`$ 等于漂移速率模至多 8 的确定路径加上四维标准 Brownian 运动的两倍。从而

```math
 \mathbb E[J\mid X,Y]
 =\tfrac12\iint\mathbb E[|B(t)-B(u)|^2\mid X,Y]\,dt\,du
 \le \tfrac{64}{12}+\tfrac{16}6=8 .
```

各单位段的 $`\tau`$ 对同一站独立。由 Jensen，

```math
 \mathbb E(1-\tau\mid X,Y)
 \ge\exp(-2\log(P/p)-\tfrac32\sqrt8-8)
 \ge\theta_1 .
\tag{6}
```

这一步保留了实际带漂移的记录律。同一时间邻站共用观测，没有要求其相互独立。

## 3. 从端点的总变差回到任意信号

固定 $`Y,O`$。改变一端而保留另一端，沿链向零推进，每一步总变差乘以 (5)。两端轮流改变，再对不同站的乘积律求并，得到从 $`D`$ 到 $`S`$ 的核任意两行的总变差至多

```math
 \eta(O)=\min\left(1,\sum_i
   \left[\prod_{j=-H}^{-1}\tau_{ij}
        +\prod_{j=0}^{H-1}\tau_{ij}\right]\right).
```

于是条件于 $`O`$ 时，

```math
 \operatorname{Var}(\mathbb E[F\mid D,O]\mid O)
 \le\eta(O)\operatorname{Var}(F\mid O).
\tag{7}
```

确实令 $`T`$ 为从 $`S`$ 函数到 $`D`$ 函数的条件期望，$`T^*`$ 为反向条件期望。$`TT^*`$ 在端点空间自伴非负，有界函数的振幅收缩因子至多 $`\eta`$。对中心化有界函数迭代 $`k`$ 次，二范数因此至多为原始振幅乘 $`\eta^k`$。谱定理和稠密性给出中心化子空间的算子范数至多 $`\eta`$，即 (7)。

令 $`b=\mathbb E_\nu F`$。在 (7) 右边用 $`\mathbb E[(F-b)^2\mid O]`$ 代替方差，再条件于第一份物理路径。由 (6)，$`\mathbb E[\eta\mid X,Y]\le2n e^{-\theta_1 H}`$。这给出 (1) 的第二项，结合 (2) 即得。不能先丢掉两端消息再作张量化。

同样，在全格先固定切向历史，再独立观察各法向层。对给定记录后的各层作方差张量化，同[全层重建 (35)](GAUSS.md)，

```math
 \mathbb E|f-\widehat f_1|^2
 \le C_1\mathcal E_{\rm all}(f)+2L^3 e^{-\theta_1 H}\|f\|_2^2 .
\tag{8}
```

这里 $`\widehat f_1`$ 只用切向历史和观测，不给法向窗端。

## 4. 按剩余方差选择观测记录

仍令 $`\lambda=m_{100,L}`$，$`\delta=m_{0,L}`$。均匀选一张法向层，固定其他路径，观测只加给该层。外层期望包括选层、真空和观测。记

```math
 A_s=\|\operatorname{Cov}_s(\mathbb E_s[Z\mid S])\|_{\rm op},
 \qquad u_s=\mathbb E V_s .
```

直接用 $`\mathbb E A_s`$ 乘 $`u_s`$ 会漏掉相关。例如单个等概率正负号 $`F`$，信号 $`Z=F`$，观测 $`sF+W_s`$。此时 $`A_s=V_s`$ 是随机量，对 $`s\gt0`$ 有 $`-u'_s=\mathbb E V_s^2\gt u_s^2`$。这个二点计算检验概率步骤。以下保留真正的联合分布。

先取 $`|F|\le1`$。由[方差导数](GAUSS.md)式 (5)、(7) 和 $`0\le V_s\le1`$，对任意 $`q\gt0`$，

```math
 \begin{aligned}
 -u'_s/u_s &\le\mathbb E[A_s V_s]/u_s\\  &\le q^{-1}\log\big(\mathbb E[e^{qA_s}V_s]/u_s\big)
 \le q^{-1}(\log M_s+\log(1/u_s)),\\  M_s&=\mathbb E e^{qA_s}.
 \end{aligned}
\tag{9}
```

第二行是在概率权 $`V_s/u_s`$ 下的 Jensen。有限格上 $`A_s\le16nH`$，从 $`u_0\gt0`$ 出发不会在有限强度归零。记

```math
 B_q=\frac1q\int_0^1 e^{(1-s)/q}\log M_s\,ds .
```

对 $`\log(1/u_s)`$ 乘积分因子，得

```math
 u_1\ge u_0^{\,e^{1/q}}e^{-B_q}.
\tag{10}
```

与路径越界检验不同，$`M_s`$ 只需在各自的强度计算。也可将 $`q`$ 换成正的分段常数 $`q_s`$，把 $`e^{1/q}`$ 换为 $`\exp(\int_0^1 q_s^{-1}ds)`$，被积权换为 $`\exp(\int_s^1 q_t^{-1}dt)/q_s`$。

### 4.1 普通真空

令 $`f`$ 为归一最低单通量态的真空比值。若 $`\lambda\le\delta/4`$，取 $`F=\max(-1,\min(f,1))`$。由[中性比较与截断](GAUSS.md)第 6 节，$`u_0=\mathbb E_\mu F^2\ge1/2`$。这里用了给定外部后所选层仍可整层取负。动能不增，且各法向层动能之和至多为全格动能。因此 (1)、(10) 给

```math
 \boxed{\displaystyle
 \lambda\ge \min\left\{\frac{\delta}4,\,
 \frac L{C_1}\left(2^{-e^{1/q}} e^{-B_q}-2L^2e^{-\theta_1 H}\right)_+\right\}.}
\tag{11}
```

例如，若 $`B_q\le\log L+b`$，令 $`c=2^{-e^{1/q}}e^{-b}`$，在同一个整数窗长

```math
 H\ge\theta_1^{-1}\big(3\log L+\log(4/c)\big)
```

上检验，则 $`\lambda\ge\min(\delta/4,c/(2C_1))`$。更强但直观的输入为

```math
 \sup_{s\in[0,1]} M_s\le C L^{\,1/(e^{1/q}-1)}.
\tag{12}
```

任何固定 $`q\gt0`$ 都可用。特别地，只要 $`M_s`$ 对某个固定的小指数一致有界，(10) 给出的平均残差就不会随体积消失。简单的单次指数 Markov 界在 $`q\lt1`$ 时不能仅凭这个输入把超过 $`\log L`$ 的概率压到 $`O(1/L)`$。

### 4.2 允许无界波函数

令 $`F=f`$ 不截断。把 $`M_s`$ 换成

```math
 M_s^{\rm cur}=\operatorname*{ess\,sup}_{x\sim\mu}
       \mathbb E[e^{qA_s}\mid U(0)=x] .
```

(9) 前两步照用，末步改为

```math
 \mathbb E[e^{qA_s}V_s]\le
 \mathbb E[e^{qA_s}\mathbb E_s f^2]
 =\mathbb E[e^{qA_s} f^2]\le M_s^{\rm cur}.
```

于是 $`u_0=1`$，若用新矩计算 $`B_q^{\rm cur}`$，有

```math
 \lambda\ge \frac L{C_1}
  \left(e^{-B_q^{\rm cur}}-2L^2 e^{-\theta_1 H}\right)_+ .
\tag{13}
```

这里不要求中性输入。未证明给定任意当前构型时的矩界，也不能把普通真空矩直接放入 (13)。

## 5. 不要求一致指数矩的分位数版本

对普通真空及截断的 $`F`$，令 $`a_s(t)`$ 为 $`A_s`$ 的从大到小分位数，$`0\lt t\lt1`$。一个更直接的不等式为

```math
 -u'_s\le\int_0^{u_s}a_s(t)\,dt .
\tag{14}
```

确实，把 $`A_s`$ 写为尾事件积分，在每一层有 $`\mathbb E[V_s\mathbf1_{A_s\gt z}]\le\min(u_s,\Pr(A_s\gt z))`$。即使有原子也得到 (14)。只在 $`u_s`$ 未低于目标之前应用即可。

例如，若对 $`t\in[1/L,1]`$ 有

```math
 \frac1t\int_0^t a_s(v)dv
 \le b_s\,(2+\log(1/t))\log(2+\log(1/t)),\qquad b_s\ge0,
\tag{15}
```

则考虑 $`z_s=2+\log(1/u_s)`$。由 (14)，从 $`u_0\ge1/2`$ 出发，首次降到 $`1/L`$ 之前有

```math
 \log\log z_s\le\log\log(2+\log 2)+\int_0^s b_r\,dr .
```

若右边在强度 1 时严格小于 $`\log\log(2+\log L)`$，就有 $`u_1\gt1/L`$。选 $`2L^2e^{-\theta_1 H}\le1/(2L)`$，得到 $`\lambda\ge\min(\delta/4,1/(2C_1))`$。(15) 的左边仍须计入上端最罕见的记录，只允许对其余分位数不作单独要求。这个增长尺度允许比通常的指数尾更重的尾部。

对无界 $`f`$ 也有对应的分位数检验。取

```math
 Q_s(t)=\inf_{c\ge0}\left\{ct+
 \operatorname*{ess\,sup}_{x\sim\mu}
 \mathbb E[(A_s-c)_+\mid U(0)=x]\right\}.
```

由 $`\mathbb E[(A_s-c)_+ V_s]\le\mathbb E[(A_s-c)_+ f^2]`$，得 $`-u'_s\le Q_s(u_s)`$。在 (15) 左边用 $`Q_s(t)/t`$，并用 $`u_0=1`$，首次下降检验的起点就是 $`\log\log2`$。通过时得 $`\lambda\ge1/(2C_1)`$，无需中性输入。

对原均匀模型，本文无条件证明的是 (1)、(8) 及各方差比较。$`A_s`$ 只由坐标响应组成，但可按每份记录选取最大方向。目前尚无涵盖全部强度的 (12)、(13) 所需矩界或 (15) 的合格界。保留有向记录避开了[单表删减的障碍](SLAB.md)，剩下的是控制真实后验的最大响应。
