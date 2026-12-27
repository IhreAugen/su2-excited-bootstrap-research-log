# 单通量观测中的异常方向如何计入动能

[索引](README.md) · [真实外场下的短时饱和](LABEL.md) · [任意外场的加强](UNIFORM.md) · [全观测和分位数](ENDPOINT.md)

接续[保留相消](GAUSS.md)，模型仍为均匀 $`r=1`$ 的三维周期立方格、无外荷、完整表示和连续虚时间。

大协方差可能来自一个小块内的涨落，也可能来自整层共享的取向。前者可以用局部动能支付，后者即使只有四个方向也可能保留很强的预测力。单凭异常空间的维数，无法判断它对物理单通量的贡献。

* **选择性消去。** 每个观测强度都可以按已知记录重新选择异常方向。在这些方向上，只保留块外能预测的响应。删去部分的总代价由原始局部条件方差控制。即使大特征值很高、持续时间很长，也不按它的大小收费。一般形式允许把整张截面同时作局部重抽。式 (12) 保留 $`\log L`$ 前的系数。
* **只检验一个符号。** 对局部重抽后的构型，给定它与整层反号构型组成的无序对。此时观测需要区分的只剩一个二元变量。式 (20) 给出每个无序对内部秩一协方差迹的强度积分上界 $`2\log 2`$，式 (21) 给出上界为 1 的加权版本。若实际真空下积分与饱和值有固定差距，则单通量隙有式 (24) 的下界。检验用共同符号的两种后验均值，不含最低态。
* **反例边界。** 对任意大的偶周期，真实外场有正概率进入一类邻域。即使每站平均作 $`L`$ 次单站重抽，固定四个方向仍贡献至少 $`c\log L`$ 的平均积分迹。第 6 节同时估计其余方向在零强度时的大小。这里没有得到该邻域的体积一致概率，也没有证明真空平均的符号检验失败。
* **真实真空的规范平均。** 预定 $`r`$ 维空间至多带走平移平均后初始信号方差的 $`r/(4L^2)`$，固定方向的积分协方差还有式 (37) 的指数尾界。反向比较 (43) 表明，靠规范平均即可删去的方向也很难显著降低最大特征值的积分尾部。真正随外场协变的谱投影仍需单独处理。
* **重抽顺序会改变符号检验。** 对独立 Poisson 钟，若 $`\tau\le a\log\log(L^2)`$，固定 $`a\lt 3/2`$，则式 (44) 对所有外部都给出 $`Q_\tau(Y)\le C e^{-cL}`$。这一范围内从无序对中几乎总能辨认出共同符号。[单面反演](LABEL.md)先在真实外场平均下、[奇球谐外推](UNIFORM.md)再对所有连续外部，把时间推进到任意固定 $`a\lt 1/3`$ 的 $`a\log n`$。第 9 节改为逐站完整重抽，消除未更新站点。每轮的动能系数有体积无关的上界。

下文出现维数或四元数变量时沿用局部记号，模型中的耦合始终固定为 1。

## 1. 输入和归一化

设 $`L\ge6`$，$`n=L^2`$，每条链路在单位三球上。记

```math
G=-\tfrac14\sum_e\Delta_e-\sum_p\tfrac12\operatorname{Tr}U_p,\qquad
\mu=\Omega^2dU,\qquad
\mathcal E_{\rm all}(f)=\tfrac14\int|\nabla f|^2d\mu .
```

$`\Omega`$ 为正归一化真空，$`\lambda=m_{100,L}`$ 为单通量谱底，$`\delta=m_{0,L}`$ 为中性去真空谱底。均取相对真空的能量。选一张 $`x`$ 法向层 $`A`$，给定其余边的完整路径 $`Y`$。记层路径为 $`X`$，条件律为 $`\nu=\nu_Y`$，零时刻行 $`S=X(0)`$ 的律为 $`\pi`$。$`\nu`$ 使用真实双向消息，见[层条件分解](../membrane/SIGN.md)第 2 节。下文固定 $`Y`$ 时也使用适用于任意连续外部的那个版本。$`\pi`$ 在 $`S\mapsto-S`$ 下不变。写

```math
\mathcal E_A^\pi(F)=\tfrac14\mathbb E_\pi\sum_i|\nabla_i F|^2 ,
```

对部分站点同样定义。所有信号可取实值。给定 $`Y`$ 后单通量函数 $`f(U(0))`$ 是 $`S`$ 的奇函数 $`F`$，因为每道平行截面的整层翻转只差顶点中心规范变换。

### 1.1 观测和两个已用估计

在 $`[-H,H]`$ 上，令 $`e=ij`$ 遍历横向邻边，$`R_e(t)`$ 为由 $`Y`$ 决定的正交矩阵，触层半迹是 $`X_i\cdot R_e X_j`$。记

```math
Z_e(t)=X_i(t)+R_e(t)X_j(t),\qquad
\mathcal H=L^2([-H,H]\times E_\perp,\mathbb R^4).
```

取独立于路径的标准柱状 Brownian 运动 $`B_s`$，按强度 $`s`$ 给观测 $`O_s=sZ+B_s`$。等式按 $`\mathcal H`$ 中的确定测试向量解释。用 $`\mathbb E_s`$ 表示固定 $`Y`$ 后再给定截至 $`s`$ 的记录的期望，$`O_s`$ 为充分统计量。物理虚时间用 $`t`$，后文还用 $`\tau`$ 表示辅助重抽的时间。三者分开使用。

设 $`V_s=\operatorname{Var}_s F`$，$`U_s=\mathbb E V_s`$，此处外层平均固定 $`Y`$。由[前稿](GAUSS.md)式 (5)、(10)，

```math
dV_s=dM_s-\|\operatorname{Cov}_s(F,Z)\|_{\mathcal H}^2 ds,\qquad
U_{s_*}\le C_E\mathcal E_A^\pi(F)+\eta U_0,
\tag{1}
```

其中 $`M_s`$ 为鞅，$`K=e^{64/3}`$，$`C_E=64K/3`$，$`s_*=1-\epsilon_*`$，$`\eta=4n e^{-\theta H}`$。$`\epsilon_*,\theta\gt 0`$ 用前稿的保守常数。第一式先对有界函数使用，积分后的二次型按截断延拓。第一式只用高斯后验，第二式使用弱剩余耦合的两份交换估计。若改用 $`s_*=1`$，第二式由条件方差随信息增加而平均下降仍成立。以下任选其中之一。若取 $`s_*=1`$，还可按[全强度证明](ENDPOINT.md)把本式及其直接推论中的 $`C_E,\eta`$ 换成 $`4K/3,2n\exp(-e^{-27}H)`$。

原来的投影协方差为

```math
D_s(S)=\mathbb E_s[Z\mid S],\qquad
C_s=\operatorname{Cov}_s(D_s(S)).
\tag{2}
```

前稿用 $`\|\operatorname{Cov}_s(F,Z)\|^2\le \|C_s\|_{\rm op}V_s`$。这里要找出哪些方向的损失可以另行计算。

## 2. 先扣除局部条件涨落，再计算剩余算符

### 2.1 任意辅助变量的恒等式

固定有限族 $`W_1,\ldots,W_m`$。每个 $`W_j`$ 由 $`S`$ 经过指定的概率核产生，可以依赖已知 $`Y`$。给定 $`S,Y`$ 后，所用随机数独立于整条物理路径和观测噪声。先选定这族核，暂不选方向。假定对所需函数有

```math
\sum_{j=1}^m\mathbb E\operatorname{Var}(F\mid W_j)
\le B_{\rm loc}\mathcal E_A^\pi(F).
\tag{3}
```

式 (3) 是给定 $`Y`$、尚未观测时的比较。第 3 节将给出无需任何隙假设的核。

定义

```math
\begin{aligned}
D_s^{(j)}(S)&=\mathbb E_s[\mathbb E_s[Z\mid W_j]\mid S],\\ b_{j,s}(F)&=\mathbb E_s[\operatorname{Cov}_s(F,Z\mid W_j)].
\end{aligned}
```

由条件协方差分解，且 $`F`$ 只依赖 $`S`$，

```math
\operatorname{Cov}_s(F,Z)
=\operatorname{Cov}_s(F,D_s^{(j)})+b_{j,s}(F).
\tag{4}
```

先给定 $`W_j`$ 再作同一高斯观测，给定物理路径的噪声律没有改变。因此 (1) 的第一式也适用于这个先验。条件 Jensen 和积分恒等式给

```math
\begin{aligned}
\int_0^{s_*}\mathbb E\|b_{j,s}(F)\|^2ds
&\le \int_0^{s_*}\mathbb E\|\operatorname{Cov}_s(F,Z\mid W_j)\|^2 ds\\ &=\mathbb E\operatorname{Var}(F\mid W_j)
   -\mathbb E\operatorname{Var}_{s_*}(F\mid W_j).
\end{aligned}
\tag{5}
```

这一步按整段强度的实际方差下降收费。若改为逐点乘以 $`\|C_s\|_{\rm op}`$，就会把待消去的大值乘回来。

### 2.2 大方向可以按已见记录重新分组

在观测强度 $`s`$ 选一族正交投影 $`P_{0,s},\ldots,P_{m,s}`$，彼此正交且和为 $`I_{\mathcal H}`$。投影只用 $`Y`$ 和截至 $`s`$ 的观测，取联合可测的适应版本。$`P_{0,s}`$ 指原样保留的方向。对其他每组用相应的 $`W_j`$，定义

```math
\begin{aligned}
D_s^{\rm rem}&=P_{0,s}D_s+\sum_{j=1}^m P_{j,s}D_s^{(j)},\\ a_s&=\|\operatorname{Cov}_s(D_s^{\rm rem})\|_{\rm op},\qquad
d_s=\sum_{j=1}^m\|P_{j,s} b_{j,s}(F)\|^2 .
\end{aligned}
\tag{6}
```

由 (3)、(5)，$`\int_0^{s_*}\mathbb E d_s ds\le B_{\rm loc}\mathcal E_A^\pi(F)`$。即使一组包含很多方向，也只付一次对应核的费用。对每个 $`u\gt 0`$，由 (4) 和正交性，

```math
\|\operatorname{Cov}_s(F,Z)\|^2
\le(1+u)a_s V_s+(1+u^{-1})d_s .
\tag{7}
```

$`a_s`$ 的定义保留了各组之间的交叉项。若只需要一个标量上界，令 $`P_0`$ 保留 $`C_s`$ 中最大的 $`r`$ 个方向以外的部分，$`P_j`$ 分配这 $`r`$ 个方向，可用

```math
a_s\le \lambda_{r+1}(C_s)+
 \sum_{j=1}^m\operatorname{Tr}
 [P_{j,s}\operatorname{Cov}_s(D_s^{(j)})P_{j,s}].
\tag{8}
```

因为对单位方差信号，投影后各组协方差向量的平方范数逐项相加，保留组用算符范数，其余用迹。这里 $`\lambda_k(C_s)`$ 是按降序计重数的特征值。该算符迹有限，因 $`\|Z\|^2\le16nH`$。

若 $`W_j=S_{J^c}`$，则 $`D_s^{(j)}=\mathbb E_s[Z\mid S_{J^c}]`$。所以只要异常方向在给定块外当前行后没有可预测的中心化响应，它就能从 (8) 完全消失。若有剩余，只计这个剩余部分。单凭特征向量的站点支撑包含在 $`J`$ 内，不能推断条件均值为常数。

### 2.3 保留积分前的系数

取 $`B\gt 0`$，$`\Lambda_s=\int_0^s a_v\,dv`$，在 $`\Lambda_s`$ 首次到达 $`B`$ 或 $`s_*`$ 时停止，停止强度记为 $`\sigma`$。记 $`\mathcal B=\{\Lambda_{s_*}\ge B\}`$。若在 (7) 固定取 $`u=1`$，需要按 $`2\Lambda_s`$ 放大。改用

```math
u(x)=e^{(x-B)/2},\qquad
\Gamma(x)=x+2(e^{(x-B)/2}-e^{-B/2}).
```

对 $`0\le x\le B`$ 有

```math
\Gamma'(x)=1+u(x),\qquad
e^{\Gamma(x)}\le e^{B+2},\qquad
e^{\Gamma(x)}(1+u(x)^{-1})\le 2e^{B+2}.
\tag{9}
```

把 $`u(\Lambda_s)`$ 代入 (7)，对 $`e^{\Gamma(\Lambda_s)}V_s`$ 用乘积法则。至停止时漂移下界为 $`-2e^{B+2}d_s\,ds`$。故

```math
U_0\le e^{B+2}
\left(\mathbb E V_\sigma+2 B_{\rm loc}\mathcal E_A^\pi(F)\right).
```

事件 $`\mathcal B=\{\Lambda_\sigma=B\}`$ 在停止时已知。该事件上，$`V_\sigma`$ 至多为给定已见记录的 $`(F-\mathbb E_\pi F)^2`$ 条件均值。其余样本用 $`U_{s_*}`$ 控制。代入 (1) 得

```math
\boxed{\quad
(C_E+2B_{\rm loc})\mathcal E_A^\pi(F)
\ge (e^{-B-2}-\eta)\operatorname{Var}_\pi F
-\mathbb E[\mathbf1_{\mathcal B}(F-\mathbb E_\pi F)^2].
\quad}
\tag{10}
```

有界函数的停止论证只需用到停止前权重有界。一般形式域函数可截断后延拓。$`\mathcal B`$ 与投影规则均可预先定义，无需最低态。

## 3. 两类可直接使用的核

### 3.1 块外当前行

对任意预定块族 $`\mathcal J`$ 取 $`W_J=S_{J^c}`$。由单边密度比 $`K`$，给定块外，条件 Haar 密度比至多 $`K^{|J|}`$。与三球乘积谱隙比较，(3) 可取

```math
B_{\rm loc}=\frac43\max_i\sum_{J\ni i}K^{|J|}.
\tag{11}
```

可以将所有大小不超过 $`m_0`$ 的连通块都放入候选族。含给定站点的 $`k`$ 点连通集至多 $`16^{k-1}`$ 个，按一棵生成树的 $`2(k-1)`$ 步往返编码即可。因此 $`B_{\rm loc}\le(4/3)\sum_{k\le m_0}16^{k-1}K^k`$。若只用互不相交的块，费用至多 $`(4/3)K^{m_0}`$。固定块族以后，哪一组异常方向交给哪个块可以随记录变化。

设 $`0\le\gamma\le1`$，取 $`B=\gamma\log L+b`$，$`b\gt 0`$ 固定，窗长取到 $`\eta\le e^{-B-2}/4`$，令 $`D=C_E+2B_{\rm loc}`$。若 $`D\le D_0 L^{1-\gamma}`$，则普通真空下有以下判据，概率包括均匀随机的一层、真实外部、层路径和观测噪声。

```math
\boxed{\quad
\Pr(\mathcal B)\le e^{-B-2}/4
\quad\Longrightarrow\quad
\lambda\ge\min\left\{\frac{\delta}{4},
        \frac{e^{-b-2}}{8D_0}\right\}.
\quad}
\tag{12}
```

证明时只需考虑 $`\lambda\le\delta/4`$。取单通量第一实态的归一真空比值 $`f`$，截断为 $`g=\max(-1,\min(f,1))`$。由 $`|f|`$ 中性和 Cauchy–Schwarz，

```math
1-\mathbb E_\mu g^2
=\tfrac12\mathbb E_\mu|1-f^2|
\le\sqrt{1-\mu(|f|)^2}
\le\sqrt{\lambda/\delta}\le1/2 .
```

$`g`$ 在每层为奇。代入 (10) 并平均，左侧至多 $`D\lambda/L`$，右侧至少 $`(3/8-1/4)e^{-B-2}`$。这给出 (12)。若相同坏事件概率界在给定 $`U(0)`$ 后几乎处处成立，则直接用归一 $`f`$，得到 $`\lambda\ge e^{-b-2}/(2D_0)`$，无需 $`\delta`$。

例如可取 $`\gamma=1`$ 处理任意多个固定大小的局部块。取 $`\gamma\lt 1`$ 时可用所有大小至多 $`\lfloor(1-\gamma)\log L/\log(16K)\rfloor`$ 的连通块。被删方向数与每个方向的原特征值都没有单独出现在费用里。仍需检验 (6) 中未能由局部条件化消去的响应。

### 3.2 同时扰动全层

给定 $`Y`$，在当前行的真实概率 $`\pi`$ 上，令 $`K_i`$ 将第 $`i`$ 个变量按给定其余当前值的条件律重抽。作为算符，$`K_i`$ 是条件期望正交投影。取

```math
\mathscr L=\sum_{i=1}^n(I-K_i),\qquad
P_\tau=e^{-\tau\mathscr L}.
\tag{13}
```

$`P_\tau`$ 对应每站速率 1 的独立 Poisson 钟，依次按 $`K_i`$ 重抽，保持 $`\pi`$ 且可逆，并与整层反号对易。这是辅助概率核，物理虚时间仍由 $`G`$ 给出。设 $`W`$ 从 $`P_\tau(S,dw)`$ 产生。于是

```math
\begin{aligned}
\langle F,\mathscr L F\rangle_\pi
 &=\sum_i \mathbb E_\pi\operatorname{Var}(F\mid S_{\ne i})
 \le \kappa\mathcal E_A^\pi(F),\qquad \kappa=4K/3,\\ \mathbb E|F(S)-F(W)|^2
 &=2\langle F,(I-P_\tau)F\rangle_\pi
 \le 2\kappa\tau\mathcal E_A^\pi(F).
\end{aligned}
\tag{14}
```

只用非负谱上的 $`1-e^{-\tau x}\le\tau x`$，未假设 $`\mathscr L`$ 有任何一致谱隙。以 $`F(W)`$ 预测 $`F(S)`$ 即知 (3) 可取 $`B_{\rm loc}=2\kappa\tau`$。因此可以取 $`\tau=L^{1-\gamma}`$，用一个 $`W`$ 处理所有异常方向，哪怕这些方向遍布整张截面。

还可直接写出 (6) 中的响应。设 $`\ell_s`$ 为 $`S`$ 的后验边缘相对 $`\pi`$ 的密度。对每个 $`h\in\mathcal H`$，由可逆性，

```math
\langle h,\mathbb E_s[Z\mid W=w]\rangle=
\frac{P_\tau(\ell_s\langle h,D_s\rangle)(w)}
     {P_\tau\ell_s(w)} .
\tag{15}
```

再沿 $`P_\tau`$ 从 $`S`$ 积分一次就是 $`D_s^{(1)}`$ 的相应分量。该分母是局部重抽后的真实后验密度。对原始特征向量简单乘一个热衰减率会漏掉它。

## 4. 把整个奇通道的检验压到一个二元变量

继续用 (13) 的 $`W`$，暂时可取任意 $`\tau\ge0`$。以下推导只依赖 (1)、(14)，不要求 (12) 的积分尾界。

### 4.1 两种后验均值

再给观测者 $`R=[W]=\{W,-W\}`$。在每个无序对上选一个可测代表 $`w_R`$，写 $`W=\sigma w_R`$，$`\sigma=\pm1`$。给定 $`Y,R`$，$`\sigma`$ 初始等概率，因为 $`W`$ 的边缘为 $`\pi`$。该变量由原始 $`S`$ 重抽得到，不能在给定观测后将它当作独立符号。

定义

```math
p_s=\Pr(\sigma=+1\mid Y,R,O_s),\qquad
m_{\pm,s}=\mathbb E[Z\mid Y,O_s,W=\pm w_R],\qquad
\Delta_s=m_{+,s}-m_{-,s}.
\tag{16}
```

$`m_{\pm,s}`$ 可由 (15) 在两个点求出。对固定记录和无序对，下面的协方差秩至多一，

```math
T_{s,R}=p_s(1-p_s)\Delta_s\otimes\Delta_s,\qquad
\operatorname{Tr} T_{s,R}=p_s(1-p_s)\|\Delta_s\|^2 .
\tag{17}
```

在给定 $`Y,O_s`$ 的条件下，先对 $`R`$ 取平均有

```math
0\preceq\mathbb E_s T_{s,R}
\preceq \operatorname{Cov}_s(\mathbb E_s[Z\mid W])
\preceq C_s .
\tag{18}
```

前一个比较是给定无序对的全方差公式。后一个使用 $`\mathbb E_s[Z\mid W]=\mathbb E_s[D_s(S)\mid W]`$，由辅助核给定 $`S`$ 后与其余数据条件独立得到。秩一只对逐个无序对成立。平均后可以有很多方向，因此下面先在每对内部取迹。

### 4.2 两个总量的精确上限

在给定 $`Y,R`$ 的滤过内重做高斯创新公式，令 $`I_s^R`$ 为相应创新，则

```math
dp_s=p_s(1-p_s)\langle\Delta_s,dI_s^R\rangle,\qquad p_0=1/2.
\tag{19}
```

对二元熵 $`h(p)=-p\log p-(1-p)\log(1-p)`$，由 $`h''(p)=-1/[p(1-p)]`$ 得

```math
\boxed{\quad
\int_0^{s_*}\mathbb E\operatorname{Tr} T_{s,R}\,ds
=2\log2-2\mathbb E h(p_{s_*})\le2\log2 .
\quad}
\tag{20}
```

可以先在 $`p`$ 离开 $`[a,1-a]`$ 时停止，再令 $`a\downarrow0`$。熵有界，迹非负，有限窗内两种信号的高斯记录律都与同一个参考噪声律等价。即使在端点按吸收值延拓也给同一等式。

另取 $`v_s=4p_s(1-p_s)`$。用 $`v''=-8`$ 得

```math
\boxed{\quad
Q_\tau(Y)=\mathbb E v_{s_*}
=1-\int_0^{s_*}\mathbb E[v_s\operatorname{Tr} T_{s,R}]\,ds .
\quad}
\tag{21}
```

(20)、(21) 对每个固定 $`Y`$ 成立，所有期望包含 $`W`$ 与观测。没有对记录的罕见大值作尾部假设。还可在每个固定 $`R`$ 下写同一恒等式。由于 $`h(p)\le2\sqrt{p(1-p)}`$，若 (20) 在真实外部平均后与 $`2\log2`$ 至少相差 $`d`$，便有 $`\mathbb E_Y Q_\tau(Y)\ge d^2/4`$。熵比较只需用 $`\log(1+x)\le\sqrt x`$ 分别估计两项。直接检验 (21) 时无需平方损失。

这个上限控制了所有方向的共同符号信息。它允许无序对本身透露大量中性信息，也允许某个方向单独很大。真正要证明的是，积分并不耗尽整个初始符号方差。

### 4.3 从未辨认的符号到能量下界

取任意单层奇函数 $`F`$。有 $`F(W)=\sigma F(w_R)`$。先给 $`Y,O_{s_*}`$，再给 $`R`$，条件方差只能平均下降。因此

```math
\begin{aligned}
\mathbb E[v_{s_*} F(W)^2]
&\le\mathbb E\operatorname{Var}(F(W)\mid O_{s_*},Y)\\ &\le 2\mathbb E|F(W)-F(S)|^2+2U_{s_*}(F)\\ &\le (4\kappa\tau+2 C_E)\mathcal E_A^\pi(F)
       +2\eta\|F\|_{2,\pi}^2 .
\end{aligned}
\tag{22}
```

第二行选 $`\mathbb E_{s_*}F(S)`$ 预测 $`F(W)`$，第三行用 (1)、(14)。这一步保留了信号振幅与难辨认事件的相依性。

令 $`\bar Q_\tau`$ 为 $`Q_\tau(Y)`$ 在真空与均匀随机法向层下的平均。记 $`U^W`$ 为将全格当前构型的所选层换成 $`W`$ 后的构型。由平稳性 $`U^W\sim\mu`$。定义

```math
q_\tau(u)=\mathbb E[v_{s_*}\mid U^W=u],\qquad
D_\tau=\frac{4\kappa\tau+2C_E}{L}.
```

给 (22) 代入任意实归一单通量 $`f`$ 并平均，

```math
\int q_\tau f^2\,d\mu\le D_\tau\mathcal E_{\rm all}(f)+2\eta .
\tag{23}
```

于是给定更新后当前构型的充分条件是
$`\lambda\ge(\operatorname*{ess\,inf}_\mu q_\tau-2\eta)_+/D_\tau`$。仅用真实平均时，选第一单通量真空比值 $`f`$，由 $`|f|`$ 的中性 Poincaré 不等式得 $`\int(|f|-1)^2d\mu=2(1-\mu|f|)\le2\lambda/\delta`$。用 $`1\le2f^2+2(|f|-1)^2`$ 及 $`0\le q_\tau\le1`$，得到

```math
\boxed{\quad
\lambda\ge\frac{(\bar Q_\tau-4\eta)_+}{2D_\tau+4/\delta}.
\quad}
\tag{24}
```

特别取 $`\tau=L`$，$`H=\lceil5\log L/\theta\rceil`$，此时 $`D_\tau`$ 一致有界，$`\eta\le4L^{-3}`$。若 (21) 的真实平均积分上界是 $`1-d`$，$`d\gt 0`$ 一致，则 $`\lambda\ge c(d)\min(1,\delta)`$ 对大体积成立。反之，若同时有 $`\lambda\to0`$ 和 $`\lambda/\delta\to0`$，则加权迹积分必须趋于 1，未加权迹积分也必须趋于 $`2\log2`$。这两个饱和条件适用于 $`\tau=O(L)`$，没有假定真实条件层本身已经混合。

## 5. 用单站重抽检查差额从何处增长

这里的检验也能完全放到固定强度 $`s_*`$ 和固定观测记录上。写 $`\ell=\ell_{s_*}`$，$`a_\tau=P_\tau\ell`$。固定 $`Y,O_{s_*}`$，定义

```math
m_\tau(w)=\tfrac12[a_\tau(w)+a_\tau(-w)],\qquad
d_\tau(w)=\tfrac12[a_\tau(w)-a_\tau(-w)],\qquad
u_\tau=d_\tau/m_\tau .
```

$`u_\tau`$ 是一个奇函数，等于把 $`w`$ 当代表时的后验符号均值。$`m_\tau`$ 是偶密度，$`|u_\tau|\le1`$。把 (21) 对无序对作积分给出

```math
Q_\tau(Y)=1-\mathbb E_{O\mid Y}
   \int \frac{d_\tau^2}{m_\tau}\,d\pi
=\mathbb E_{O\mid Y}\int
  \frac{2a_\tau(w)a_\tau(-w)}{a_\tau(w)+a_\tau(-w)}\,d\pi(w).
\tag{25}
```

可直接以 (25) 的调和平均重合为检验。若只看正负差的普通二次矩，
$`\int d_\tau^2\,d\pi=\langle\ell_{\rm odd},P_{2\tau}\ell_{\rm odd}\rangle_\pi`$，
其中 $`\ell_{\rm odd}(w)=(\ell(w)-\ell(-w))/2`$。此处的平方积分有限。由参考噪声下记录边缘似然至少 $`e^{-8nH}`$，单份似然二次矩至多 $`e^{16nH}`$，再给定当前行用 Jensen，有 $`\mathbb E_{O\mid Y}\int\ell^2d\pi\le e^{24nH}`$。这条等式用到可逆性，但它没有 (25) 的分母，因此一般不等于符号辨认率。

令 $`K_i(w,dw')`$ 表示 (13) 的单站条件重抽。则

```math
\boxed{\quad
\frac{d}{d\tau}Q_\tau(Y)=
\mathbb E_{O\mid Y}\sum_i
\int m_\tau(w)\,\pi(dw)K_i(w,dw')
      [u_\tau(w')-u_\tau(w)]^2 .
\quad}
\tag{26}
```

按积分形式理解，导数几乎处处存在。确实 $`m_\tau,d_\tau`$ 都满足 $`\partial_\tau a=-\mathscr L a`$。对 $`\int d_\tau^2/m_\tau`$ 求导得到
$`\int[-2u_\tau\mathscr L d_\tau+u_\tau^2\mathscr L m_\tau]\,d\pi`$。利用 $`d_\tau=m_\tau u_\tau`$，把 $`\mathscr L`$ 移到另一个因子上，逐站配平方即得负的右侧。分母可先加常数 $`\zeta\gt 0`$，因 $`m_\tau+\zeta`$ 仍满足同一方程且 $`|d_\tau|\le m_\tau`$，在紧 $`\tau`$ 区间积分后可用支配收敛令 $`\zeta\downarrow0`$。固定格上生成元在 $`L^1`$ 有界，右侧至多 $`4n`$。

因此只要能在一段长度成比例于 $`L`$ 的辅助时间上，证明 (26) 的真实平均再作时间平均至少为 $`c/L`$，就能使 (24) 的分子有固定余量。若同时 $`\lambda\to0`$、$`\lambda/\delta\to0`$，则 $`Q_{2L}`$ 的真实平均趋零，(26) 在 $`[L,2L]`$ 上的真实平均积分也必须趋零。这里测试的是由观测记录指定的一族后验函数，无需先找物理最低态。

## 6. 原格中不能凭秩小就舍弃的四个方向

### 6.1 先看固定方向能达到的上限

给定任意 $`Y`$，令 $`\Sigma=\operatorname{Cov}_{\nu} Z`$。对所有 $`s`$ 有

```math
\mathbb E C_s\preceq \mathbb E\operatorname{Cov}_s Z
\preceq\Sigma(I+s\Sigma)^{-1},\qquad
\int_0^{s_*}\mathbb E C_s\,ds\preceq\log(I+s_*\Sigma).
\tag{27}
```

对任意确定的 $`h`$，用
$`O_s((I+s\Sigma)^{-1}\Sigma h)`$ 线性预测 $`\langle h,Z\rangle`$。这里 $`Z`$ 在先验下均值为零。展开均方误差恰为 $`\langle h,\Sigma(I+s\Sigma)^{-1}h\rangle`$，条件均值的误差至多为此。按谱积分得第二式。因此任意由 $`Y`$ 预选、与记录无关的 $`r`$ 维子空间，其平均积分迹至多 $`r\log(1+16nH)`$。这一步不能把算符范数移到期望和积分内。

用 (13) 的一个 $`W`$ 处理全部方向，记

```math
\widetilde C_s=\operatorname{Cov}_s\!\left(
 \mathbb E_s[\mathbb E_s[Z\mid W]\mid S]\right).
```

两次条件期望都是平方平均收缩，故 $`\widetilde C_s\preceq C_s`$。取 $`\tau=L`$，$`H=\lceil5\log L/\theta\rceil`$。对 $`v\in\mathbb R^4`$ 写 $`h_v(e,t)=v/(2\sqrt{nH})`$，这给出等距的四维子空间 $`\mathscr U`$。

**结论。** 存在绝对常数 $`c,C\gt 0`$，对每个足够大的偶数 $`L`$，有一组正真空概率的真实 $`Y`$ 同时满足

```math
\begin{aligned}
\lambda_4(\widetilde C_0)&\ge c nH,\qquad
\lambda_5(C_0)\le C(LH+H^2),\\ \inf_{|v|=1}\int_0^{s_*}
 \mathbb E\langle h_v,\widetilde C_s h_v\rangle\,ds
&\ge c\log L .
\end{aligned}
\tag{28}
```

最后的期望仍固定 $`Y`$。即使先平均再取范数，四维压缩也能达到 (27) 的对数阶。特征值分离只在 $`s=0`$ 断言，未要求正强度的特征向量一直停在 $`\mathscr U`$。

### 6.2 冻结层的转动给出观测后的下界

先令两侧切向场恒等。这时条件 Hamiltonian 为
$`-\sum_i\Delta_i/4-\sum_{ij} X_i\cdot X_j`$，路径律平稳且有整体 $`O(4)`$ 对称。令

```math
M(t)=n^{-1}\sum_i X_i(t),\qquad
\bar M=(2H)^{-1}\int_{-H}^H M(t)\,dt .
```

用下标 $`v`$ 表示沿单位向量 $`v`$ 的实分量，也写 $`M_v(S)=M_v(0)`$。由[冻结切面](../SHEET.md)第 2、3 节的红外界，

```math
\mathbb E M_v(0)^2\gt 1/24,\qquad
\mathbb E|M_v(t)-M_v(0)|^2\le3|t|/(8n).
\tag{29}
```

第二式也直接由动能 $`3/(16n)`$ 和 $`1-e^{-x}\le x`$ 得到。故
$`e_0=\mathbb E|\bar M_v-M_v(S)|^2\le3H/(16n)`$，对大 $`L`$ 有 $`\mathbb E\bar M_v^2\ge1/48`$。每站入射四键，因而 $`\langle h_v,Z\rangle=4\sqrt{nH}\bar M_v`$。

取单位 $`w\perp v`$，整体转动生成元 $`J`$ 满足 $`J\bar M_v=\bar M_w`$、$`J\bar M_w=-\bar M_v`$。在固定记录下，似然
$`\exp(O_s(Z)-s\|Z\|^2/2)`$ 的对数沿此转动的导数为
$`\zeta=(O_s-sZ)(JZ)`$。给定真实路径，$`\zeta`$ 的均值为零，二次矩为 $`s\|JZ\|^2\le16snH`$。写 $`\widehat m=\mathbb E_s\bar M_v`$。对
$`\bar M_w(\bar M_v-\widehat m)`$ 乘似然后作先验转动分部积分，再对参考记录积分，得到

```math
\mathbb E\bar M_w^2
=\mathbb E[(\bar M_v-\widehat m)(\bar M_v-\bar M_w\zeta)].
```

求导时固定记录和预测值。转动轨道中的 $`Z`$ 是有限个向量的三角线性组合，且范数有界，所以可在先验与参考高斯记录的乘积积分内求导。仅先验需旋转不变。用 $`\mathbb E\bar M_v^2=\mathbb E\bar M_w^2`$ 和 $`\zeta`$ 的条件矩，Cauchy–Schwarz 给

```math
\mathbb E\operatorname{Var}_s(\bar M_v)
\ge\frac{\mathbb E\bar M_v^2}{1+16snH}
\ge\frac{1}{48(1+16snH)}.
\tag{30}
```

### 6.3 重抽后仍留下对数积分

对任意 $`Y`$，单站条件方差直接给
$`\langle M_v,\mathscr L M_v\rangle_\pi\le 1/n`$，故
$`\mathbb E|M_v(W)-M_v(S)|^2\le 2\tau/n`$。在冻结场取 $`D=\bar M_v`$，有
$`e_1=\mathbb E|D-M_v(W)|^2\le 2e_0+4\tau/n`$。若 $`N=\mathbb E_s[D\mid W]`$，两次投影各减去一个均方误差，

```math
\begin{aligned}
\mathbb E\operatorname{Var}_s(\mathbb E_s[N\mid S])
&\ge\mathbb E\operatorname{Var}_s D-e_1-\mathbb E|N-M_v(S)|^2\\ &\ge\mathbb E\operatorname{Var}_s D-3e_1-2e_0.
\end{aligned}
```

第一步以 $`M_v(W)`$ 和 $`M_v(S)`$ 分别作预测，第二步在差中插入 $`D`$。由 (30)，

```math
\mathbb E\langle h_v,\widetilde C_s h_v\rangle
\ge16nH\left[\frac1{48(1+16snH)}-\frac{16(H+\tau)}{n}\right].
\tag{31}
```

在 $`s=0`$ 右侧至少为 $`nH/6`$，这里和下文均取充分大的偶 $`L`$。只在 $`[0,1/(H(H+\tau))]`$ 积分，余下部分用非负性，得

```math
\int_0^{s_*}\mathbb E\langle h_v,\widetilde C_s h_v\rangle\,ds
\ge \frac1{48}\log\!\left(1+\frac{16n}{H+\tau}\right)-256 .
\tag{32}
```

还可把三个正交方向的转动同时使用。令 $`m=\mathbb E\bar M_v^2`$，选 $`v^\perp`$ 的标准正交基 $`w_a`$，记相应生成元为 $`J_a`$。把第 6.2 节的分部积分恒等式相加，得

```math
 3m=\mathbb E[(\bar M_v-\widehat m)
 (3\bar M_v-\sum_a\bar M_{w_a}\zeta_a)] .
```

固定路径，$`\sum_a \bar M_{w_a}J_a`$ 是 $`v`$ 与横向向量 $`\sum_a\bar M_{w_a}w_a`$ 张成的平面内的反对称算符，其算子范数平方为 $`\sum_a\bar M_{w_a}^2`$。故噪声和的条件二次矩至多 $`16snH\sum_a\bar M_{w_a}^2`$，且与 $`3\bar M_v`$ 的交叉项平均为零。Cauchy 给 $`\mathbb E\operatorname{Var}_s\bar M_v\ge m/(1+16snH/3)`$。保留原重抽误差，积分至 $`3m/[256H(H+\tau)]`$，得到

```math
 \int_0^{s_*}\mathbb E\langle h_v,\widetilde C_s h_v\rangle ds
 \ge 3m\left[\log\left(1+\frac{mn}{16(H+\tau)}\right)-1\right].
```

由 (29)，$`\sqrt m\ge1/\sqrt{24}-\sqrt{3H/(16n)}`$。在 $`\tau=L`$ 时，(28) 第二行的常数可取任意固定 $`c\lt1/8`$，也可按第 6.5 节传到充分小的外部邻域。这个系数和邻域概率尚不足以否定以 $`\log L`$ 为门槛的真空尾判据。

### 6.4 其余方向在零强度的上界

对单位 $`h\perp\mathscr U`$，记 $`\mathsf B_t X=(X_i+X_j)_{ij}`$，$`a(t)=\mathsf B_t^{\mathsf T}h(t)`$，$`b(t)=n^{-1/2}\sum_i a_i(t)`$。有 $`\int\sum_i|a_i|^2\le8`$，$`\int|b|^2\le8`$，并且 $`\int b=0`$。分解
$`a_i(t)=a_i^\perp(t)+b(t)/\sqrt n`$。由[冻结切面](../SHEET.md)第 2 节，非零动量的单分量等时协方差至多 $`\sqrt{3/(32\epsilon(k))}`$，其中 $`\epsilon(k)\ge16/L^2`$ 是二维格 Laplacian 特征值。平移和整体旋转使各 Fourier 分量按动量与实坐标正交。因此

```math
\mathbb E\left|\int\sum_i a_i^\perp(t)\cdot X_i(t)\,dt\right|^2
\le 2H\int CL\sum_i|a_i^\perp(t)|^2\,dt\le C'HL .
```

空间常数部分写成 $`\int b(t)\cdot\sqrt n(M(t)-M(0))\,dt`$，由 (29) 和 Cauchy–Schwarz，二次矩至多 $`C''H^2`$。于是 $`\operatorname{Cov}_\nu Z`$ 在 $`\mathscr U^\perp`$ 上的压缩范数至多 $`C(LH+H^2)`$。由 $`C_0\preceq\operatorname{Cov}_\nu Z`$ 及极小极大原理得到第五特征值上界。第四特征值下界则用 (31) 在 $`\mathscr U`$ 上的压缩。两步都无需 $`\mathscr U`$ 为不变子空间。

### 6.5 迁到真实外部

固定 $`L,H,\tau`$，对任意所需精度，可先取 $`T\gt H`$，再要求 $`[-T,T]`$ 内两侧切向路径足够接近恒等。此时 $`[-H,H]`$ 的条件层路径律在总变差中一致接近冻结律。具体地，每单位时间的层核由严格正热核和有界磁势夹在两个正数之间。给下一时刻任意正权后，归一化转移的每行都支配同一概率律的固定正倍数。先固定右端，逐段使左端影响衰减，再反向处理右端，得到整个内窗对两端的一致失敏。固定 $`T`$ 和两端，势的差控制路径对数权的差。最后允许两端任意混合。依[真实邻域论证](../reveal/RARE.md)第 2 节，外窗两侧各多留一单位缓冲，自由桥对所需路径管赋正概率，有限磁权保留正性。这一步的概率可以依赖 $`L`$。

为检查观测与重抽，令 $`D^Y=\langle h_v,Z^Y\rangle/(4\sqrt{nH})`$。在同一条层路径上 $`Z^Y`$ 在 $`\mathcal H`$ 中一致接近冻结的 $`Z`$，$`|D^Y|\le1`$。给定路径时两种高斯记录律的总变差至多 $`\sqrt s\|Z^Y-Z\|/2`$，由高斯移位相对熵得到。因此
$`\inf_{|g|\le1}\mathbb E|D^Y-g(O_s)|^2`$ 一致接近冻结时的同一最小均方误差，因每一项风险都一致接近。该比较同时对 $`v,s`$ 成立。再将 $`e_0`$ 改为 $`\mathbb E|D^Y-M_v(S)|^2`$，其余重抽误差仍由同一个 $`2\tau/n`$ 控制。由此 (31)、(32) 允许任意小的加性误差。上界部分直接比较 $`\operatorname{Cov}_{\nu_Y} Z^Y`$，所有单位测试的二次矩都一致接近。固定格先选足够小的误差，再稍减下界常数、放宽上界，就得到 (28)。这里不需要逐记录控制后验密度的变化。

同一邻域还有一个关于 (21) 的限制。令 $`E=\{|M(W)|^2\ge1/12\}`$，这是无序对 $`R`$ 可测事件。冻结时 $`\mathbb E|M(W)|^2\gt 1/6`$，且 $`|M|\le1`$，故可在上述邻域内保持 $`\Pr(E\mid Y)\ge1/16`$。把四个实坐标 $`M_v`$ 分别代入 (22) 再相加，利用其动能之和至多 $`1/n`$，有

```math
\mathbb E[\mathbf1_E v_{s_*}\mid Y]
\le12\left[\frac{4\kappa\tau+2C_E}{n}+2\eta\right].
\tag{33}
```

所以在这个外部邻域和这部分无序对上，平均剩余符号方差至多 $`C/L`$。这排除了逐外部、逐无序对的一致正下界。式 (33) 没有控制 $`E^c`$，也没有给出该外部邻域在真空平均中的权重。

## 7. 真实真空下由规范对称性控制的方向

以下估计改用真实真空，同时平均 $`Y`$ 和观测。约定横向键从 $`i`$ 指向 $`i+\hat y`$ 或 $`i+\hat z`$，把这两键在全部时间上的四元数坐标归入 $`\mathcal H_i`$，所以 $`\mathcal H=\bigoplus_i\mathcal H_i`$。记相应投影为 $`\Pi_i`$。

### 7.1 固定子空间可按维数直接删去

给定物理单通量实信号 $`f`$，写 $`\beta_s(f)=\operatorname{Cov}_s(F,Z)`$。对全格作常时间顶点规范变换，$`Z_e`$ 的两个加数都按起点 $`i`$ 处法向链路的两端变换。这是因为 $`R_e X_j`$ 正是从法向链路两个端点出发、沿另三条边的平行输运。记这组正交变换为 $`g`$，对 $`O_s`$ 作同样的变换。真实联合律不变，$`f`$ 是规范标量，故 $`\beta_s(f)`$ 随之变为 $`g\beta_s(f)`$。不同 $`i`$ 对应的两端点不交，可以在各 $`\mathcal H_i`$ 上独立作共同的 $`SO(4)`$ 转动，尤其可以独立乘以符号。

令 $`f_z`$ 是 $`f`$ 的所有横向平移，$`z`$ 均匀取 $`n`$ 个值，独立于路径与观测。对任意给定层和任意预定秩 $`r`$ 投影 $`P_s`$，允许随 $`s`$ 确定性变化，有

```math
\boxed{\quad
\mathbb E_{Y,O,z}\|P_s\beta_s(f_z)\|^2
\le\frac r{4n}\mathbb E_{Y,O,z}\|\beta_s(f_z)\|^2 .
\quad}
\tag{34}
```

确实 $`\mathbb E[\beta_s(f_z)\otimes\beta_s(f_z)]`$ 的不同站块由独立符号消去。每个对角块的四元数指标与所有 $`SO(4)`$ 转动对易，因此该块为 $`I_4`$ 乘一个作用在时间和两条键指标上的正算符。平移平均使每块迹相同，等于总迹的 $`1/n`$，故每块范数至多总迹的 $`1/(4n)`$。对 $`P_s`$ 取迹即得。平移平均无需假定最低态的动量或非简并性。

在 $`s`$ 上积分，(1) 说明右边至多为 $`(r/(4n))\|f\|_{2,\mu}^2`$。若实际删去的方向按记录选择，但均落在同一个预定 $`r`$ 维空间中，上界仍成立。这里用的是物理信号对各站规范转动的不变性。第 6 节反例在给定外部后比较所有层函数，不能先固定那个外部再用 (34)。

### 7.2 允许按记录选取分散的方向

对固定的 $`Y,O`$，只在所选法向边的 $`n`$ 个起点独立施加常时间顶点中心变换。假定选取规则在这 $`2^n`$ 组输入上产生的投影 $`P_s`$，**在原坐标系中**至多有 $`N`$ 个不同值，每个秩至多 $`r`$，且

```math
\max_i\|\Pi_i P_s\|_{\rm op}^2\le\ell .
```

例如可以先用不随这些符号变换的数据建立 $`N`$ 个候选空间，再用全部数据选一个。$`\ell`$ 表示空间中任一单位向量在最重站点上的平方质量。此时无需平移平均，(34) 的系数可换为

```math
\rho=\min\{1,\;8\ell[1+\log(2N\,5^r)]\}.
\tag{35}
```

证明时固定未变换的 $`\beta=\beta_s(f)`$，再独立均匀选中心符号 $`\xi_i`$。每个候选空间的单位球面有至多 $`5^r`$ 点的 $`1/2`$ 网，由互不交的 $`1/4`$ 球体积比较得到。对任一网点 $`h`$，

```math
\mathbb E_\xi \exp(t\langle h,\xi\beta\rangle)
=\prod_i\cosh(t\langle\Pi_i h,\Pi_i\beta\rangle)
\le \exp(t^2\ell\|\beta\|^2/2).
```

任一候选投影后的范数至多为这些内积绝对值最大值的两倍。对平方尾界取并集，按概率上界 $`\min(1,2N5^r e^{-x/(2\ell\|\beta\|^2)})`$ 积分，再乘 4，得到 (35)。实际规则可以看见 $`\xi`$，因为取最大值已经覆盖它。最后用联合律的规范不变性撤去额外的 $`\xi`$ 平均。整个论证对每个 $`s`$ 成立。

若空间由 $`C_s`$ 的大于等于 $`a\gt 0`$ 的特征方向组成，则
$`\ell\le16H/a`$，由 $`aP_s\preceq C_s`$ 及 $`\|\Pi_i Z\|^2\le16H`$ 得到。这个事实只控制 $`\ell`$。若一个一维特征空间在全部 $`n`$ 个站点有非零分量并随输入符号协变，它就有 $`2^{n-1}`$ 个不同的符号像，因为只有所有符号相同才保持该直线。此时 (35) 通常给不出改进。若候选秩固定、$`N`$ 为 $`L`$ 的固定次幂、$`\ell=O(1/n)`$，则 (35) 给 $`\rho=O((\log L)/n)`$。

### 7.3 只看删去方向后的协方差

对任一适应投影规则定义

```math
a_s^\perp=\|(I-P_s)C_s(I-P_s)\|_{\rm op},\qquad
\mathcal B^\perp=\left\{\int_0^{s_*}a_s^\perp\,ds\ge B\right\}.
```

若可用 (34) 或 (35)，分别取 $`\rho=r/(4n)`$ 或 (35) 的值。令 $`B=\log L+b`$，$`b`$ 固定，$`B\gt 0`$，则

```math
\boxed{\quad
\rho+\eta\le e^{-B}/4,\quad \Pr(\mathcal B^\perp)\le e^{-B}/4
\quad\Longrightarrow\quad
\lambda\ge\min\{\delta/4,e^{-b}/(8 C_E)\}.
\quad}
\tag{36}
```

用 (12) 的截断 $`g`$ 和它的平移 $`g_z`$。因为
$`\|\beta_s(g_z)\|^2\le a_s^\perp V_s(g_z)+\|P_s\beta_s(g_z)\|^2`$，
可直接以 $`\exp(\int_0^s a_v^\perp\,dv)`$ 作乘子，在 $`B`$ 处停止。与 (10) 同样处理坏事件，最后平均层、平移与真空，得到

```math
(e^{-B}-\eta-\rho)\|g\|_{2,\mu}^2
\le C_E\lambda/L+\Pr(\mathcal B^\perp).
```

当 $`\lambda\le\delta/4`$ 时 $`\|g\|^2\ge1/2`$，即得 (36)。因此预定空间的维数可达 $`c L`$，其中 $`c`$ 取足够小的固定值。对于固定秩的分散方向，(35) 还容许从很多候选中事后选择。待检验的只有删去后压缩范数的积分尾部，以及选取规则确实满足所用的对称性条件。

### 7.4 直接控制真实平均的固定方向协方差

还能对一组单位候选向量 $`h_{j,s}\in\mathcal H`$，$`1\le j\le N`$，直接在 (2) 的协方差上给出不含窗长的尾界。允许固定的候选向量，也允许使用下述分解中不随顶点转动改变的数据。所用向量必须对 $`Y`$ 与已见记录可测。结论为

```math
\boxed{\quad
\Pr\left\{\int_0^{s_*}\max_{j\le N}
 \langle h_{j,s},C_s h_{j,s}\rangle\,ds\ge x\right\}
\le\sqrt2\,N e^{-3x/512}.
\quad}
\tag{37}
```

这里需要真实真空。先给出所用的路径分解。记 $`\mathcal D=\Omega^{-1}(G-E_0)\Omega`$，$`\partial_{ve,a}`$ 为顶点 $`v`$ 在入射边 $`e`$ 上的第 $`a`$ 个规范方向导数。取三球单位正交标架，出边左乘，入边右乘逆元。令
$`\mathcal A=-\tfrac14\sum_{v,a}(\sum_{e\ni v}\partial_{ve,a})^2`$。由真空规范不变，$`\mathcal A`$ 对 $`\mu`$ 对称。每顶点六条边，每边计两个端点，给出

```math
\left\langle f,\left(\mathcal D-\tfrac1{12}\mathcal A\right)f\right\rangle_\mu
=\frac18\sum_{v,a}\int
\left[\sum_{e\ni v}|\partial_{ve,a}f|^2
-\frac16\left|\sum_{e\ni v}\partial_{ve,a}f\right|^2\right]d\mu .
\tag{38}
```

右边逐项是六个导数减去其平均后的平方和，故对应紧流形上光滑向量场的平方与光滑漂移，给出保持 $`\mu`$ 的扩散。取这个扩散的平稳双向路径 $`\widetilde U`$，独立取各顶点的平稳三球 Brownian 路径 $`g_v(t)`$，生成元 $`\Delta/48`$。则

```math
U_e(t)=g_{\mathrm{tail}(e)}(t)\widetilde U_e(t)
                         g_{\mathrm{head}(e)}(t)^{-1}
\tag{39}
```

具有原真空路径律。确实剩余生成元 $`-(\mathcal D-\mathcal A/12)`$ 在常时间规范变换下等变。对提升函数 $`f(g\cdot\widetilde U)`$，独立顶点运动贡献 $`-\mathcal A/12`$，两个生成元相加恰为 $`-\mathcal D`$。初值为 $`\mu`$，而原扩散光滑椭圆，故路径律确定。这是把随机顶点运动的动能从原动能内分出。原路径律本身只用到常时间规范对称。

同样取独立的未旋转柱状噪声，沿 (39) 在 $`\mathcal H`$ 各键上施加法向边两端的逐时正交变换，得到观测噪声。给定 $`\widetilde U,g`$ 后噪声律固定，所以仍是正确的独立噪声。(37) 的候选条件精确定义如下。在这次构造中，给定 $`\widetilde U`$ 和未旋转噪声后，每个候选 $`h_{j,s}`$ 在固定坐标中已经确定，无需再看 $`g`$。例如可用外部闭环的逐时半迹选取固定坐标中的向量。允许在候选建立以后看完整记录选最大值。

固定未旋转数据与一个候选 $`h`$。$`Z_e(t)`$ 是未旋转向量 $`\widetilde Z_e(t)`$ 经由法向站点 $`i`$ 的两端 $`g_{i,-},g_{i,+}`$ 旋转而得。因 $`i`$ 不同则端点不交，$`\langle h,Z\rangle`$ 分成独立的 $`\int F_i(t,g_{i,-},g_{i,+})\,dt`$ 之和，其中

```math
F_i(t,l,r)=\sum_{e:\,\mathrm{tail}(e)=i}
\langle h_e(t),l\widetilde Z_e(t)r^{-1}\rangle,\qquad
k_i(t)=2\sum_{e:\,\mathrm{tail}(e)=i}|h_e(t)|.
```

这里 $`e`$ 为横向键，每站两条。$`F_i`$ 对两端各自为一次球谐，所以
$`-(\Delta_l+\Delta_r)F_i=6F_i`$，且 $`|\nabla F_i|\le\sqrt2\,k_i`$。对单位 $`L^2`$ 范数的实 $`u`$，按两球 Haar 积分分部，

```math
\begin{aligned}
t_0\int F_i u^2-\tfrac1{48}\int|\nabla u|^2
&\le \tfrac{\sqrt2}{3}|t_0|\,k_i\|\nabla u\|_2
      -\tfrac1{48}\|\nabla u\|_2^2\\ &\le \tfrac83 t_0^2 k_i^2 .
\end{aligned}
```

对相应时变 Feynman–Kac 演化求 $`L^2`$ 范数的对数导数，两端以常函数 1 配对，得到每一站的指数矩上界 $`\exp((8/3)t_0^2\int k_i^2)`$。可先作有界分段近似，因 $`k_i`$ 在有限窗内平方可积而延拓。由 $`\sum_i\int k_i^2\le8`$ 和独立性，

```math
\mathbb E e^{t_0\langle h,Z\rangle}\le e^{64t_0^2/3},\qquad
\mathbb E e^{(3/512)\langle h,Z\rangle^2}\le\sqrt2 .
\tag{40}
```

后一式用独立标准正态 $`N_0`$，在前式取 $`t_0=\sqrt{6/512}\,N_0`$ 再平均。现在用
$`\langle h,C_s h\rangle\le\mathbb E_s\langle h,Z\rangle^2`$，条件 Jensen 后对 $`N`$ 个候选求和，再在 $`[0,1]`$ 上用 Jensen，把 $`s\gt s_*`$ 的被积量置零，即得 (37)。

与 (27) 相比，(37) 去掉了固定方向上最坏外部的 $`\log L`$ 尺度。它的指数常数小，直接在 $`x=\log L`$ 使用得不到 (36) 需要的 $`O(1/L)`$ 失败率。(34)、(35) 借助物理信号的协变性，可以在相应适用域直接删去这些方向。两种论证都不允许把随规范转动任意跟转的特征向量当作预定向量。

### 7.5 跟随局部外场的候选空间

设 $`\mathcal G`$ 是由常时间顶点规范变换和横向平移构成的紧群或其闭子群。记 $`o=(Y,O_{\le s})`$，$`R_g`$ 为 $`g`$ 在 $`\mathcal H`$ 上的作用。给投影规则定义平均算符

```math
\mathcal T P_s(o)=\int_{\mathcal G} R_g^{-1}P_s(go)R_g\,dg
\tag{41}
```

其中 $`dg`$ 为归一化 Haar 测度。若 $`\mathcal T P_s\preceq\rho I`$，则 (36) 仍成立。确实，先作独立均匀的 $`g`$ 变换，对随之变换的 $`\beta_s`$ 计算投影损失，正好等于 $`\langle\beta_s,\mathcal T P_s\,\beta_s\rangle`$。含平移时对测试函数也均匀平移，利用平移指标的均匀性。这里只需平均二次型，无需辨认每个特征向量的符号。

只用顶点中心群就有一个局部推论。以所选层为 $`x=0`$ 到 $`x=1`$。对每个横向站点 $`i`$，取横向半径 $`R`$ 的正方形，取纵向区间 $`[-R,1+R]`$，$`2R+2\lt L`$。允许用这个盒中两端都在盒内的外部边 $`Y`$，以及横向起点在方形中的记录。要求每个局部输入对方形内的记录同时反号不变，例如只用 $`Y`$，或另用该记录的无序正负对。还允许加入对任意顶点中心变换不变的全局量。假定

* $`\|\Pi_iP_s\|^2\le\ell`$ 对所有 $`i`$ 成立。
* 当 $`i,j`$ 的横向周期最大坐标距离 $`d_\infty(i,j)\gt 2R`$ 时，块 $`\Pi_iP_s\Pi_j`$ 仅由上述两个局部输入和允许的全局量确定。

则可在 (36) 取

```math
\rho=\min\{1,(4R+1)^2\ell\}.
\tag{42}
```

事实上对相距超过 $`2R`$ 的两站，把第一个盒中 $`x\le0`$ 的顶点全部乘 $`-1`$。第一个盒内跨 $`0,1`$ 的边属于未给出的法向层，故可见的内部边不变，记录同时反号。第二个盒不受影响。两站间的投影块保持原值，而 (41) 中两侧的符号乘积反号，配对求和后该块为零。其余每块的范数至多 $`\ell`$，因为 $`\Pi_iP_s\Pi_j=(\Pi_iP_s)(P_s\Pi_j)`$。逐行逐列至多 $`(4R+1)^2`$ 块，得到 (42)。例如取单位向量，每站的分量为由该盒可见外部确定的单位局部向量乘 $`1/\sqrt n`$，其直线投影满足 $`\ell=1/n`$。对 $`R=o(\sqrt L)`$，这项损失为 $`o(1/L)`$。

### 7.6 反向比较表明规范平均的局限

(34)、(35)、(42) 都有一个共同限制。记 $`A_s=\|C_s\|_{\rm op}`$，$`\mathcal A_*=\int_0^{s_*}A_s\,ds`$，$`\mathcal A_\perp=\int_0^{s_*}a_s^\perp\,ds`$。若 (41) 一致满足 $`\mathcal T P_s\preceq\rho I`$，则对 $`x\gt B\gt 0`$ 有

```math
\boxed{\quad
\left(1-\frac{\rho x}{x-B}\right)_+
  \Pr\{\mathcal A_*\ge x\}
\le\Pr\{\mathcal A_\perp\ge B\}.
\quad}
\tag{43}
```

对给定输入取 $`C_s`$ 的一个单位最高特征向量 $`h`$，利用规范与平移协变性，
$`C_s(go)\succeq A_s(o) R_g h\otimes R_g h`$。压缩后

```math
a_s^\perp(go)\ge A_s(o)\left(1-\|P_s(go)R_g h\|^2\right).
```

所以对同一个 $`g`$ 作用于整段观测记录，再作群平均，
$`\int[\mathcal A_*(o)-\mathcal A_\perp(go)]\,dg\le\rho\mathcal A_*(o)`$。积分差非负。在 $`\mathcal A_*\ge x`$ 时，压到 $`B`$ 以下的群比例至多 $`\rho x/(x-B)`$，再用输入律不变即得 (43)。最高特征值重数不影响证明，若 $`A_s=0`$ 当点直接置零。

对 (34)，在 (41) 中同时取常时间规范转动与横向平移，平均任一定秩预定投影后，由相同的块迹比较得 $`\mathcal T P_s\preceq r I/(4n)`$。对 (35)，取法向边起点的中心子群，其证明逐输入对任意固定向量都成立，正是 (41) 的估计。对 (42) 则已直接计算 (41)。

因此若 $`\rho=O(1/L)`$，取 $`x=B+1`$、$`B=\log L+b`$，(43) 左侧的概率系数趋于一。靠这些对称性可以很便宜地排除许多候选方向，却几乎不能改变原来最大特征值的积分尾部。若 $`P_s`$ 恰是由 $`C_s`$ 的谱区间定义的投影，则对协变群 $`\mathcal T P_s=P_s`$，非零时范数为 1。这解释了为何需要第 2 节按实际信号的局部条件涨落结算，或第 4 节利用共同符号的取值限制。

### 7.7 指数矩和上尾平均的限制

(43) 前面的逐输入不等式也给 $`\int a_s^\perp(go)dg\ge(1-\rho)A_s(o)`$。对任意递增凸函数 $`\phi`$，Jensen 和联合律不变给

```math
 \mathbb E\phi(a_s^\perp)\ge\mathbb E\phi((1-\rho)A_s).
```

若改为对给定当前构型后的期望取本质上确界，结论不变。固定群元把条件构型 $`x`$ 送到 $`gx`$，按 Fubini 后再取上确界即可。对[全观测判据](ENDPOINT.md)取 $`\phi(z)=e^{qz}`$，得 $`M_s^\perp(q)\ge M_s((1-\rho)q)`$。若 $`\rho=O(1/L)`$、$`q\gt0`$ 固定，删方向后达到 $`B_q^\perp\le\log L+O(1)`$，则不删方向也有 $`B_{(1-\rho)q}\le\log L+O(1)`$，因为新旧积分权之比至多

```math
 (1-\rho)^{-1}\exp\!\left(\frac{\rho}{(1-\rho)q}\right)=1+O(\rho).
```

取 $`\phi(z)=(z-c)_+`$，加上 $`ct`$ 再对 $`c\ge0`$ 优化，同样得到上尾积分和条件版 $`Q_s^\perp(t)\ge(1-\rho)Q_s(t)`$。这里的 $`Q_s(t)`$ 沿用全观测页的条件上尾记号，和符号方差 $`Q_\tau(Y)`$ 不同。

## 8. 符号检验的短时间极限

对第 4 节的二元变量，还可以无条件排除一段辅助重抽时间。存在 $`C_0,C,c\gt 0`$，对任意连续外部 $`Y`$、$`H\ge1`$、两种允许的 $`s_*`$ 和充分大的 $`n=L^2`$ 都有

```math
\boxed{\quad
e^{-2\tau}\ge C_0\left(\frac{\log\log n}{\log n}\right)^3
\quad\Longrightarrow\quad Q_\tau(Y)\le C e^{-c\sqrt n}.
\quad}
\tag{44}
```

故每个固定 $`a\lt 3/2`$，若 $`0\le\tau\le a\log\log n`$，则 (21) 的加权迹积分一致趋于 1。式 (20) 也由熵比较一致趋于饱和。这一结论比 (33) 适用的外部更广，时间范围更短。其机制是每个没响过钟的站点精确保留 $`S_i`$。检测到足够多相邻两站都未重抽的吻合，就能从无序对中选回 $`W`$。观测者不知道哪些钟响过，以下判别只给它 $`Y,O_{s_*},[W]`$。

### 8.1 用已知转动构造每条键的有限维读数

沿 $`y`$ 方向取 $`m=L\lfloor L/2\rfloor\ge n/3`$ 条端点互异的键。取 $`0\lt \Delta\le1/2`$，对键 $`e=ij`$ 在 $`[0,\Delta]`$ 用内积 $`\Delta^{-1}\int f\cdot g`$。取映射

```math
T_e(x_i,x_j)(t)=x_i+R_e(t)x_j
```

的线性像空间，维数在 4 和 8 之间，两项各自是从 $`\mathbb R^4`$ 出发的等距映射。用可测正交基写坐标，例如按固定顺序正交化八个列向量并跳过零残差。记 $`T_e(S)`$ 为当前两站的像，$`z_e`$ 为 $`Z_e`$ 在该空间的正交投影。向每个基向量施加 $`O_{s_*}`$ 并除以 $`s_*\Delta`$，得到可读的

```math
y_e=z_e+\sigma_0 G_e,\qquad \sigma_0^2=1/(s_*\Delta),
\tag{45}
```

其中 $`G_e`$ 为各键独立的标准高斯向量，独立于层路径和重抽。这个读数保留了 $`R_e(t)`$ 的实际时变，毋须假设它在小窗内缓变。

有一致估计

```math
\|z_e\|,\ \|T_e(W)\|,\ \|T_e(S)\|\le 2,\qquad
\mathbb E\|z_e-T_e(S)\|\le C\sqrt\Delta .
\tag{46}
```

给定一个站点以外的路径和该站点在 $`0,1`$ 的端点，站点在 $`[0,1]`$ 的路径相对自由桥的密度至多 $`e^8`$，因为四项势各在 $`[-1,1]`$。前半段自由桥相对从初值出发的自由运动密度至多 $`\sup p_{1/2}/\inf p_1`$，这里 $`p_t`$ 为三球热核。自由运动有 $`\mathbb E_x|X(t)-x|^2=2(1-e^{-3t/4})`$。对两个端点各用此界，投影为收缩，即得 (46)。

### 8.2 错误符号出现小残差的概率

设 $`p=e^{-2\tau}`$。两端在 $`[0,\tau]`$ 都没响钟的概率为 $`p`$，对选出的各键独立。此时 $`T_e(S)-T_e(W)=0`$。相反，对每一条键都有

```math
\Pr\{\|T_e(S)+T_e(W)\|\le u\mid Y\}\le C K u^3,\qquad u\gt 0.
\tag{47}
```

固定与构型独立的钟表。若两端都未更新，和为 $`2T_e(S)`$，给定 $`S`$ 的其余站点后，一个站点对 Haar 的密度至多 $`K`$。若至少一端更新过，取这两个端点中最后一次响钟的站点。给定初态和此次更新之前的状态，另一端的最终值已确定，待抽站点对 Haar 的密度仍至多 $`K`$。其后其他站点的更新无须给定。两种情形中，随待抽变量变化的项均是等距嵌入或其两倍，平移后落入半径 $`u`$ 的球，只能来自三球上半径至多 $`2u`$ 的弦距球帽，其 Haar 质量至多 $`C u^3`$。在有更新的情形中不固定该站点后来的邻居值，这保证单站上界适用。

### 8.3 多项式判别和去噪成本

取整数 $`k\ge2`$，对 $`\|q\|\le4`$ 定义

```math
\cos\alpha=1-\|q\|^2/8,\qquad
\psi_k(q)=\left(\frac{\sin(k\alpha/2)}{k\sin(\alpha/2)}\right)^4,
\quad \psi_k(0)=1 .
```

这是次数至多 $`4(k-1)`$ 的实多项式，定义到球外时用多项式延拓。确实括号的平方等于
$`k^{-2}[k+2\sum_{j=1}^{k-1}(k-j)\cos(j\alpha)]`$，为系数和 1 的非负系数组合。$`\cos(j\alpha)`$ 是 $`\cos\alpha`$ 的 $`j`$ 次 Chebyshev 多项式，在 $`[-1,1]`$ 导数绝对值至多 $`j^2`$，由 $`|\sin(j\alpha)|\le j|\sin\alpha|`$ 得到。在球内有

```math
0\le\psi_k(q)\le\min\{1,(4/(k\|q\|))^4\},\qquad
\|\nabla\psi_k(q)\|\le2 k^2 .
```

以 $`1/k`$ 为起点作二倍壳分割，用 (47) 的三次幂乘上各壳的四次衰减，可得

```math
\mathbb E\psi_k(T_e(S)+T_e(W))\le C K/k^3.
\tag{48}
```

读数 (45) 含高斯噪声。用实坐标 Laplacian $`\Delta_q`$ 定义

```math
\Psi_k=\exp(-\sigma_0^2\Delta_q/2)\psi_k,\qquad
\mathbb E_G\Psi_k(q+\sigma_0G)=\psi_k(q).
\tag{49}
```

指数对多项式是有限和。高斯平移平均作用为 $`\exp(\sigma_0^2\Delta_q/2)`$，可由逐项 Taylor 展开和高斯矩直接验证。维数至多 8，对 $`\|q\|\le4`$ 有

```math
\mathbb E_G|\Psi_k(q+\sigma_0G)|^2\le
V_k=\exp\!\left(C_1 k\log(C_1 k/\Delta)\right).
\tag{50}
```

具体地，按单项式系数绝对值之和计范数，Chebyshev 三项递推与 $`\cos\alpha=1-\|q\|^2/8`$ 给 $`\psi_k`$ 的范数至多 $`C^k`$。一次 Laplacian 至多乘 $`8(4k)^2`$，共至多 $`2k`$ 次，故 (49) 的系数范数至多 $`C^k(1+C k^2/\Delta)^{2k}`$，常数允许依赖固定的 $`s_*`$ 下界。代入 $`q+\sigma_0 G`$ 后再乘 $`(1+4+\sigma_0\|G\|)^{4k}`$，用标准高斯 $`8k`$ 阶矩至多 $`(C k)^{4k}`$ 得 (50)。

### 8.4 从判错率得到 (44)

先选 $`\Delta=(\log n)^{-12}`$，$`k=\lfloor c_0\log n/\log\log n\rfloor`$，$`c_0\gt 0`$ 足够小使 (50) 至多 $`n^{1/8}`$。取 $`C_0`$ 足够大，使 (44) 的假设保证 $`p\ge C_2 k^{-3}`$，其中 $`C_2`$ 可按下文需要取为足够大的固定常数。对 $`A\gt 0`$ 记 $`[u]_A=\max(-A,\min(u,A))`$。在 $`[W]`$ 的两个候选 $`w`$ 中，选下式较大者，平局任意打破，

```math
\frac1m\sum_e[\Psi_k(y_e-T_e(w))]_A,\qquad A=64V_k/p .
```

先把 $`y_e`$ 换成 $`T_e(S)`$，把截断后的 $`\Psi_k`$ 换成 $`\psi_k`$，称此平均为理想得分。正确候选的理想得分至少为两端都未更新的键比例。该比例低于 $`p/2`$ 的概率至多 $`e^{-mp/8}`$，由独立钟的二项下尾得到。

对错误候选写 $`B_e=\psi_k(T_e(S)+T_e(W))`$。任取匹配中的键子集 $`J`$，有

```math
\mathbb E\prod_{e\in J}B_e\le(C K/k^3)^{|J|}.
\tag{51}
```

固定钟表，在 $`J`$ 中至少有一个端点更新过的键中，先取最后更新时刻最晚的一键。在该时刻抽样前，$`J`$ 中其余各键的 $`B_e`$ 均已确定，因为各键没有共同端点。按 (47)、(48) 的条件估计，积分掉这一键只付 $`C K/k^3`$。依次往前作完，再处理两端从未更新的键。对后一类，初态仍按 $`\pi`$ 平均，逐键给定所选一个端点以外的当前值，同样用 (47)、(48)。前面按更新时刻倒推时，每一步都只条件于当时的过去，未额外给定后来更新的邻居值。这就得到 (51)。

因 $`0\le B_e\le1`$，展开 $`\prod_e[1+(\exp(1)-1)B_e]`$，(51) 给
$`\mathbb E\exp(\sum_e B_e)\le\exp(C' K m/k^3)`$。取 $`C_2\ge16 C'K`$，于是错误理想得分超过 $`p/8`$ 的概率至多 $`e^{-mp/16}`$。

现在恢复真实物理路径。对匹配的每个端点 $`i`$ 记
$`D_i=(\Delta^{-1}\int_0^\Delta|X_i(t)-X_i(0)|^2dt)^{1/2}`$。它至多为 2，且 (46) 的证明给出条件于其余全部站点路径时 $`\mathbb E e^{D_i}\le1+C\sqrt\Delta`$。故逐站取条件期望得到 $`\mathbb E\exp(\sum_iD_i)\le\exp(C' m\sqrt\Delta)`$，求和限于这 $`2m`$ 个端点。由 $`\|z_e-T_e(S)\|\le D_i+D_j`$ 及梯度界，把 $`T_e(S)`$ 换成 $`z_e`$ 后，两种得分的误差均至多 $`2k^2\sum_iD_i/m`$。因 $`k^2\sqrt\Delta=o(k^{-3})`$，误差超过 $`p/16`$ 的概率至多 $`\exp(-cmp/k^2)`$。

最后给定层路径与重抽结果，恢复 (45) 的噪声并使用实际判别式。由 (49)、(50)，截断使每项均值改变至多 $`V_k/A=p/64`$。各键噪声独立，截断后读数在 $`[-A,A]`$ 中。由有界变量的指数尾界，两种得分中任一种偏离自身条件均值超过 $`p/32`$ 的概率至多
$`2\exp(-cmp^2/A^2)=2\exp(-c' m p^4/V_k^2)`$。该界直接由中心化区间变量的指数矩至多 $`\exp(t^2 A^2/2)`$ 再优化 $`t`$ 得到。

除去以上例外事件，两种实际得分与各自理想值相差至多 $`p/16+p/64+p/32\lt p/8`$，正确候选严格胜出。因为 $`p\ge C_2 k^{-3}`$，$`V_k\le n^{1/8}`$，$`m\ge n/3`$，三个指数尺度 $`mp`$、$`mp/k^2`$ 和 $`mp^4/V_k^2`$ 均至少为 $`c\sqrt n`$。判错率至多 $`C e^{-c\sqrt n}`$，没有把不同键的物理路径当成独立样本。

后验符号方差满足 $`4p_{s_*}(1-p_{s_*})\le4\min(p_{s_*},1-p_{s_*})`$，其均值至多为任意判别错误率的四倍，得到 (44)。即使在 (24) 中忽略 $`\eta`$ 和中性项，右侧也至多为 $`C L e^{-cL}`$。这个估计在 $`\tau`$ 成比例于 $`L`$ 时不再适用。

## 9. 消除未更新站点的完整重抽

式 (44) 的检验利用了局部原值精确保留的事件。可以直接选择没有这种事件的核，仍保持单层动能比较。固定 $`Y`$，预定有限次单站重抽的顺序 $`i_1,\ldots,i_M`$，顺序不看 $`S`$ 或观测。以下设每个站点至少出现一次，至多出现 $`b`$ 次。依序用 (13) 的 $`K_{i_j}`$，末态记 $`W^{\rm sw}`$。例如可以逐行扫遍全层，反复 $`b`$ 轮。每个 $`K_i`$ 保持 $`\pi`$，整体核也保持 $`\pi`$，且与整层反号对易。单站条件律对 Haar 绝对连续，按每站最后一次更新可知 $`W_i^{\rm sw}=S_i`$ 的概率为零。

### 9.1 顺序重抽的误差不随一轮站点数增长

对任意实 $`F`$ 有

```math
\boxed{\quad
\mathbb E|F(S)-F(W^{\rm sw})|^2
\le 4\sum_{j=1}^M\|(I-K_{i_j})F\|_{2,\pi}^2
\le4 b\kappa\mathcal E_A^\pi(F).
\quad}
\tag{52}
```

令 $`x_0=F`$，$`x_j=K_{i_j}x_{j-1}`$，$`e_j=x_{j-1}-x_j`$。由于 $`K_i`$ 为正交投影，
$`\sum_j\|e_j\|^2=\|F\|^2-\|x_M\|^2`$。同时 $`e_j`$ 正交于 $`K_{i_j}F`$。记 $`D=\langle F,F-x_M\rangle`$，则

```math
D^2=\left(\sum_j\langle(I-K_{i_j})F,e_j\rangle\right)^2
\le\sum_j\|(I-K_{i_j})F\|^2\,(\|F\|^2-\|x_M\|^2)
\le2D\sum_j\|(I-K_{i_j})F\|^2 .
```

最后一步由 $`\|F-x_M\|^2\ge0`$。作用在测试函数上的转移为 $`K_{i_1}\cdots K_{i_M}`$，$`x_M`$ 则用其伴随。两者与实 $`F`$ 的对角矩阵元相同，所以误差就是 $`2D`$。这证明 (52)，没有使用算符相互对易或整个顺序核可逆。对 (3) 也可直接取一个这样的核，$`B_{\rm loc}=4 b\kappa`$。

**只用条件期望的投影性质时，(52) 第一个系数 4 已经最优。** 取两个正负号的严格正概率律 $`\pi(x,y)=(1+cxy)/4`$，$`0\lt c\lt1`$，$`F=x+y`$。两种更新交替进行共 $`M`$ 次。因 $`\mathbb E[x\mid y]=cy`$，直接迭代得

```math
 \frac{\mathbb E|F(S)-F(W^{\rm sw})|^2}
 {\sum_{j=1}^M\|(I-K_{i_j})F\|_2^2}
 =\frac{2-(1+c)c^{M-1}}{M(1-c)/2}
 \ \longrightarrow\ 4-2/M\quad(c\uparrow1).
```

再让 $`M`$ 增大即可。[有限枚举](scan.py)逐步传播联合分布，也检验下式的逐站增量，见[精确输出](scan.txt)。这是一般投影估计的反例，未用它替代三球模型。

### 9.2 逐站的符号方差增量

第 4 节的符号推导仍适用，(15) 中密度的演化改用顺序核的伴随。更直接地，固定 $`Y,O_{s_*}`$，置 $`a_0=\ell_{s_*}`$、$`a_j=K_{i_j}a_{j-1}`$。按第 5 节定义 $`m_j,d_j,u_j`$。每一步有

```math
m_j=K_{i_j}m_{j-1},\qquad
u_j=\frac{K_{i_j}(m_{j-1}u_{j-1})}{K_{i_j}m_{j-1}} .
```

若 $`Q^{(j)}(Y)=1-\mathbb E_{O\mid Y}\int m_j u_j^2\,d\pi`$，则

```math
Q^{(j)}(Y)-Q^{(j-1)}(Y)
=\mathbb E_{O\mid Y}\int m_{j-1}(u_{j-1}-u_j)^2\,d\pi .
\tag{53}
```

因为 $`u_j`$ 是给定其余站点后、在 $`m_{j-1}d\pi`$ 下对 $`u_{j-1}`$ 的条件平均，而且 $`u_j`$ 不依赖刚更新的站点。故 $`\int m_j u_j^2=\int m_{j-1}u_j^2`$，按条件方差分解即得 (53)。

记 $`\bar Q^{(M)}`$ 为最终量的真空与层平均。由 (52) 替换 (22) 中的重抽误差，(24) 变成

```math
\boxed{\quad
\lambda\ge
\frac{(\bar Q^{(M)}-4\eta)_+}
{2(8 b\kappa+2C_E)/L+4/\delta}.
\quad}
\tag{54}
```

当 $`1\le b\le C L`$ 时，逐站非负增量 (53) 的真实平均总和若有一致正下界，就给出 $`\lambda\ge c\min(1,\delta)`$。分子中的初值 $`Q^{(0)}`$ 可以直接舍去。完整重抽消除了 (47) 所对照的原值精确吻合事件。更新后仍可能保留统计相关，式 (52) 本身不说明 (53) 的和足够大。

## 10. 留给原格的两个检验

第一项检验保留真实外部和观测下的特征方向。可将超过给定阈值的方向按 (6) 分给预定的局部条件核，或整体使用 (13)，检验剩余算符积分是否满足 (12)。式 (43) 说明，仅对固定坐标中的小秩空间求一个很强的平均界，不足以验证这一步。式 (28) 还说明，全层局部重抽到 $`\tau=L`$ 也不能对所有真实外部给出 $`o(\log L)`$ 的平均积分范数界。

第二项检验无需寻找任何异常特征向量。可以按第 9 节每轮覆盖所有站点，用 (53) 检验辨认率的损失。若用独立钟，宜取 $`\tau=L`$，用 (25) 检验正负两份重抽后验的平均重合，或在 $`[L,2L]`$ 上用 (26) 检验积分增量。这些量都只用真空路径、已知观测和单站条件核。若有一致正余量，(54) 或 (24) 给出 $`\lambda\ge c\min(1,\delta)`$。逐更新构型的更强条件见 (23)。式 (33) 表明，不能把平均检验擅自加强为每个外部、每个无序对上的要求。

上述两项真实平均检验目前都未证成。本文没有给出中性隙 $`\delta`$ 的一致正下界，也没有把条件层磁化当成原格物理态。
