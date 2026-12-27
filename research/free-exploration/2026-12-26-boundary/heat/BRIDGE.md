# 双层截面的时变热桥与单通量奇收缩

[热平均](README.md) · [进一步改进](SPEED.md) · [有理复核](bridge.txt)

沿用[双层截面](BASE.md)的连续虚时间模型，$`L\ge6`$，$`n=L^2`$，$`r=1`$，每条自由链路的生成元是单位三球上的 $`\Delta/4`$。

**时变热平均可以闭合。** 把给定两端正权的真实桥沿 $`A`$ 层做辅助热平均，在中点达到 Haar 平均，后半段翻转 $`A`$ 再恢复。速度平方中的交叉项可以由原桥流速在热平均时损失的部分支付。还可保留 Bochner 公式中 Hessian 的迹，直接控制这个交叉项。它使启动代价不依赖端权的大小或梯度。

记 $`Z(a,b)`$ 为初末分别乘非负权 $`a,b`$ 的 Feynman–Kac 积分，$`Z_A`$ 为整层取负。对任意给定的连续外部群值路径，下表中的 $`C`$ 都满足

```math
\left|\log\frac{Z(a,b)}{Z(a,b\circ Z_A)}\right|\le Cn .
\tag{1}
```

| 窗长 $`T`$ | 两端的权 | $`C`$ |
| ---: | --- | ---: |
| 15 | 各自在中间顶点为规范单态 | 3.02 |
| 24 | 各自在中间顶点为规范单态 | 2.57 |
| 24 | 任意两端非负权，可含顶点荷 | 2.82 |

两端权分别取值，均非零且可积。每一端内部允许任意相关。记 $`\rho(s,t)`$ 为给定外部双向历史以后，在两端分别取单时刻二次范数为一的 $`Z_A`$ 奇函数时，相关绝对值的上确界。对于真实双向条件律，这给出

```math
\rho(t,t+15)\le\tanh(1.51n),\qquad
\rho(t,t+24)\le\tanh(1.285n).
\tag{2}
```

前稿在同样长为 15 的窗口给出 $`\tanh(2.3n)`$。新的长时间奇收缩率下界是 $`e^{-2.57n}/12`$，仍然随面积指数减小，未达到 $`c/L`$。以下推导不要求时间平移对称或静态条件基态。

## 1. 真正参与热平均的桥

留下从平面 0 到 1 的法向边 $`A_i`$、从 1 到 2 的法向边 $`B_i`$ 以及中间平面的全部切向边 $`C_e`$。$`e=(i,j)`$ 是横向正向边。外侧两平面的切向边为给定的 $`D_e(t),E_e(t)`$。以 $`X\cdot Y=\tfrac12\operatorname{Tr}(XY^{-1})`$ 记单位四元数点积，全部磁势为

```math
\begin{aligned}
V(t)&=V_A(t)+V_R(t),\\ V_A(t)&=\sum_{e=(i,j)}(A_i C_e A_j^{-1})\cdot D_e(t),\\ V_R(t)&=\sum_{e=(i,j)}(B_i E_e(t) B_j^{-1})\cdot C_e
+\sum_{\square\subset 1}\tfrac12\operatorname{Tr}U_\square(C).
\end{aligned}
\tag{3}
```

记 $`R=(B,C)`$。下面的全空间积分均用乘积 Haar 概率。令 $`f_t,g_t`$ 是过去、未来传来的消息，

```math
\partial_t f_t=(\Delta/4+V(t))f_t,\quad f_0=a,\qquad
-\partial_t g_t=(\Delta/4+V(t))g_t,\quad g_T=b .
```

全体 $`4n`$ 条动态边都含在 $`\Delta`$ 中。$`Z(a,b)=\int f_t g_t`$ 与 $`t`$ 无关。先取光滑严格正权。真实桥的密度和流速为

```math
p_t=f_tg_t/Z(a,b),\qquad
v_t=\tfrac14\nabla\log(g_t/f_t),\qquad
\partial_t p_t=-\operatorname{div}(p_t v_t) .
\tag{4}
```

最后一式直接由两条消息方程相减得到。前向扩散漂移是 $`\nabla\log g_t/2`$，它与 $`v_t`$ 相差 $`\nabla\log p_t/4`$。

### 1.1 用标量测试表示连续性方程中的速度代价

对归一密度 $`q`$ 和它的时间导数 $`\dot q`$，记

```math
\begin{aligned}
\mathcal H(q)&=\int q\log q,\qquad
k_D(q)=\frac1{16}\int q|\nabla_D\log q|^2,\qquad k=k_A+k_R,\\ \mathcal B(q,\dot q)&=\sup_z\left(2\int z\dot q-\int q|\nabla z|^2\right),\\ \mathcal A_t(q,\dot q)&=\mathcal B(q,\dot q)+k(q)-\int q V(t).
\end{aligned}
\tag{5}
```

上确界取实光滑 $`z`$。若 $`\dot q=-\operatorname{div}(qv)`$，分部积分后配方给 $`\mathcal B\le\int q|v|^2`$。当 $`v`$ 是梯度时等号成立，特别是 (4) 的真实桥。下文直接估计对偶式，所以不需要为试探密度另解一个向量热方程。

对于从 $`q_0`$ 到 $`q_T`$ 的连续、分段光滑正密度曲线，有

```math
\log Z(a,b)\ge
\int q_0\log a+\int q_T\log b
-\frac{\mathcal H(q_0)+\mathcal H(q_T)}2
-\int_0^T\mathcal A_t(q_t,\dot q_t)\,dt .
\tag{6}
```

**验证。** 写 $`l=\log g_t`$，$`z=l/2-\log q_t/4`$。消息方程给 $`\partial_t l=-\Delta l/4-|\nabla l|^2/4-V(t)`$。因此

```math
\frac{d}{dt}\left(\int q_t l-\tfrac12\mathcal H(q_t)\right)
=2\int z\dot q_t-\int q_t|\nabla z|^2+k(q_t)-\int q_t V(t)
\le\mathcal A_t .
```

积分，再用 $`\log\int a g_0\ge\int q_0\log(a g_0/q_0)`$ 得 (6)。在 $`q_t=p_t`$ 上有 $`\nabla z=v_t`$ 且 $`p_0=a g_0/Z`$，故两步都取等。

### 1.2 在中点翻转

只对 $`A`$ 施加 $`H_s=\exp(s\Delta_A/4)`$。在 $`0\le t\lt T/2`$ 令 $`q_t=H_{s(t)}p_t`$，在 $`T/2\lt t\le T`$ 令 $`q_t=(H_{s(t)}p_t)\circ Z_A`$。$`s`$ 两端为零，在中点两侧趋于无穷，时间表关于中点对称。$`p_t`$ 始终取原桥在当前时刻的密度。中点两侧都趋于 $`\int p_{T/2}\,dA`$，两份密度可连续接合。

将这条曲线代入 $`Z(a,b\circ Z_A)`$ 的 (6)，减去原桥的等式。两端权及熵恰抵消，$`V`$ 逐时保持整层翻转。记 $`\widetilde q_t=H_{s(t)}p_t`$，得到

```math
\log\frac{Z(a,b)}{Z(a,b\circ Z_A)}
\le\int_0^T\left[\mathcal A_t(\widetilde q_t,\partial_t\widetilde q_t)
-\mathcal A_t(p_t,\partial_t p_t)\right]dt .
\tag{7}
```

可先在中点外分段使用微分式，再把中点空隙送零。式 (6) 的边界量由密度连续性相消，下文给出作用量的可积上界，且 $`\mathcal A_t\ge-5n`$。整个比较只翻转后半段，未把任意时变外场在时间上反射复制。

## 2. 热流与原桥流速的交叉项

本节固定物理时刻，略去 $`t`$，写 $`p=p_t`$，$`q=H_s p`$。设

```math
\eta=\begin{cases}
9/10,&a,b\text{ 均在中间顶点规范不变},\\ 1,&\text{一般端权}.
\end{cases}
```

中间规范作用为 $`(A_i,B_i,C_{ij})\mapsto(A_i h_i^{-1},h_i B_i,h_i C_{ij}h_j^{-1})`$。在第一种情形下，$`p,q,\dot q`$ 都是单态，(5) 的测试 $`z`$ 可先取规范平均，因为线性项不变，梯度平方的积分只会减小。

### 2.1 密度梯度与测试梯度的两种条件方差

记 $`Y_i^R,Y_i^A`$ 为中间顶点规范生成元在两组边上的分量。每个中间点有四条共享切向边和一条 $`B`$ 边，给共享边每端一半，用带权 Cauchy 有
$`\sum_i|Y_i^R z|^2\le9|\nabla_R z|^2`$。在单态上，$`\sum_i|Y_i^R z|^2=\sum_i|Y_i^A z|^2=|\nabla_A z|^2`$。

令 $`X\sim p`$，对 $`A`$ 走热时间 $`s`$ 得 $`X'\sim q`$，两者的 $`R`$ 相同。对密度和测试分别有

```math
\begin{aligned}
\nabla_R\log q(X')&=\mathbb E[\nabla_R\log p(X)\mid X'],\\ \nabla_R H_s z(X)&=\mathbb E[\nabla_R z(X')\mid X].
\end{aligned}
```

两个条件方向相反。因为 $`Y_i^R`$ 只用到 $`R`$，对相应导数也成立。对各行减去条件均值的向量应用上述系数 9 的不等式，再取全方差。在第一行得到密度梯度损失，在第二行得到测试梯度损失。具体写成

```math
\begin{aligned}
k(p)-k(q)&\ge\eta^{-1}[k_A(p)-k_A(q)],\\ \int q|\nabla z|^2-\int p|\nabla H_s z|^2
&\ge\eta^{-1}\left(\int q|\nabla_A z|^2-\int p|\nabla_A H_s z|^2\right).
\end{aligned}
\tag{8}
```

一般端权只用 $`R`$ 梯度损失非负，即 $`\eta=1`$。再用[前稿第 4.1 节](BASE.md)的球面 Fisher 不等式和 (3)，有

```math
k_A(q)\le e^{-3s/2} k_A(p),\qquad
H_s V_A=e^{-3s/2}V_A,\qquad H_s V_R=V_R .
\tag{9}
```

第一式在每个物理时刻对辅助热时间成立。其归一化来自
$`\partial_s k_A(H_s p)=-\int(H_s p)(|\nabla_A^2 w|^2+2|\nabla_A w|^2)/32`$，$`w=\log H_s p`$，并在每个球上用 $`\int e^w|\nabla^2 w|^2\ge\int e^w|\nabla w|^2`$。这里不要求 $`p`$ 是任何静态基态的平方。

### 2.2 用 Hessian 的迹控制速度

记

```math
D(r)=\int(H_r p)|\nabla_A H_{s-r} z|^2,\qquad
C_z=\int q\,\Delta_A z,\qquad 0\le r\le s.
```

球面 Ricci 张量为 $`2g`$。由 Bochner 公式，

```math
D'(r)=D(r)+\tfrac12\int(H_r p)|\nabla_A^2 H_{s-r}z|^2
\ \ge\ D(r)+\frac{C_z^2}{6n}.
```

最后一步先取 $`3n`$ 维 $`A`$ 方向的迹，再用 Jensen。关键是 $`\int(H_r p)\Delta_A H_{s-r}z=C_z`$ 不依赖 $`r`$。积分 $`e^{-r}D(r)`$ 的导数得到

```math
D(s)-D(0)\ge(1-e^{-s})\left(D(s)+\frac{C_z^2}{6n}\right).
\tag{10}
```

若丢掉最后一项，只剩沿热流的 $`e^{-s}`$ 梯度平方收缩。保留该项的好处在于，变动 $`s`$ 引入的恰好也是 $`C_z`$。事实上 $`\partial_t q=H_s\dot p+\dot s\Delta_A q/4`$，故

```math
\begin{aligned}
2\int z\,\partial_t q-\int q|\nabla z|^2
&=2\int(H_s z)\dot p-\int p|\nabla H_s z|^2
+\tfrac{\dot s}{2} C_z\\ &\quad-\left(\int q|\nabla z|^2-\int p|\nabla H_s z|^2\right)\\ &\le\mathcal B(p,\dot p)+\tfrac{\dot s}{2} C_z
-\frac{1-e^{-s}}{\eta}\left(D(s)+\frac{C_z^2}{6n}\right).
\end{aligned}
```

分部积分给 $`C_z^2\le16 k_A(q)D(s)`$。代入后对标量 $`C_z`$ 配方，再取 $`z`$ 的上确界，得到

```math
\boxed{\displaystyle
\mathcal B(q,\partial_t q)-\mathcal B(p,\dot p)
\le \frac{\eta\dot s^2}{1-e^{-s}}\,
 \frac{k_A(q)}{1+8k_A(q)/(3n)} .}
\tag{11}
```

$`k_A(q)=0`$ 时 $`C_z=0`$，结论直接成立。若 $`s`$ 在一段上恒为零，则该段直接保持原桥。式 (11) 通过对偶形式完成了向量热传播和剩余速度配方，不需要假定热平均后的实际流速等于原流速的逐分量平均。

## 3. 取热时间表并处理起步

置 $`\gamma=3/2`$，$`d=8/3`$，$`\xi=e^{-\gamma s}`$。记 $`x=k_A(p)/n`$，$`y=k_A(q)/n`$，$`\omega(t)=\int p_t V_A(t)/n`$。由 (8)、(9)、(11)，每单位面积的作用量增加 $`\Delta_t`$ 满足

```math
\Delta_t\le(1-\xi)\omega(t)
-\frac{x-y}{\eta}
+\frac{\eta\dot s^2}{1-e^{-s}}\frac{y}{1+dy},
\qquad y\le \xi x .
\tag{12}
```

### 3.1 主段速度

暂设 $`\omega\le W`$。令速度绝对值为

```math
|\dot s|=\eta^{-1}\sqrt{(1-e^{-s})(e^{\gamma s}-1)}\,g(s).
\tag{13}
```

对下面选的有界 $`g`$，右侧在小 $`s`$ 时正比于 $`s`$，从零直接按这条方程起步只会停在零。先从一个正的 $`\sigma`$ 积分。式 (12) 右侧随 $`y`$ 递增，代入 $`y=\xi x`$ 得

```math
\Delta_t\le(1-\xi)\left[W+\frac{x}{\eta}
\left(\frac{g^2}{1+d\xi x}-1\right)\right].
```

取 $`g=1`$ 时，$`x`$ 项非正。为了减少停留时间，可用 $`g\ge1`$ 时的精确最大值

```math
\sup_{x\ge0} x\left(\frac{g^2}{1+d\xi x}-1\right)=\frac{(g-1)^2}{d\xi}.
```

最大值在 $`1+d\xi x=g`$ 处取到。按 $`ds`$ 积分还要除以 $`g`$，故逐点极小化 $`(W+(g-1)^2/(\eta d\xi))/g`$，得

```math
g(s)=\sqrt{1+\eta d W \xi},\qquad
\frac{W+(g-1)^2/(\eta d\xi)}{g}=\frac{2W}{1+g}.
\tag{14}
```

两段主程合计的单位面积代价，延伸积分下限到零后至多

```math
\begin{aligned}
C_{\mathrm{main}}
&=2\eta W\int_0^\infty e^{-3s/4}
\sqrt{\frac{1-e^{-3s/2}}{1-e^{-s}}}
\frac{2\,ds}{1+\sqrt{1+D e^{-3s/2}}},\qquad D=\eta d W\\ &=\frac{8\eta W}{3}\int_0^1
\sqrt{1+\frac{z^{4/3}}{1+z^{2/3}}}\,
\frac{2\,dz}{1+\sqrt{1+D z^2}},
\qquad z=e^{-3s/4}.
\end{aligned}
\tag{15}
```

最后一个积分中前因子递增，后因子递减，故乘积的平均不超过两平均之积。前者用根号的凹性和 $`u=z^{1/3}`$，根号内的平均为
$`1+3\int_0^1 u^6/(1+u^2)\,du=18/5-3\pi/4`$。后者分部积分即可。因此

```math
C_{\mathrm{main}}\le
\frac{8\eta W}{3}\sqrt{18/5-3\pi/4}\,J(D),\qquad
J(D)=\frac{2\log(\sqrt D+\sqrt{1+D})}{\sqrt D}
-\frac{2}{1+\sqrt{1+D}} .
\tag{16}
```

### 3.2 两端各接一段二次起步

从两侧分别向中点走。允许先留一段 $`s=0`$ 的空白。在紧接着的长度 $`\tau`$ 上，取 $`s(u)=\sigma(u/\tau)^2`$，$`0\le u\le\tau`$，然后按 (13)、(14) 走到无穷。时间表可有斜率跳变。由 $`y/(1+dy)\le1/d`$，$`1-e^{-s}\ge se^{-\sigma}`$ 以及 $`x\ge y`$，(12) 给出两段起步代价之和

```math
C_{\mathrm{start}}\le
2\left(\frac{\gamma W\sigma\tau}3+\frac{4\eta\sigma e^\sigma}{d\tau}\right).
\tag{17}
```

这里用到 (10) 的迹项，故起步无需对端点的 Fisher 信息作任何假设。每侧主程时间满足

```math
\ell\le\frac{\eta}{\sqrt\gamma}
\int_\sigma^\infty\frac{ds}{2\sinh(s/2)}
=\frac{\eta}{\sqrt\gamma}\log\coth(\sigma/4),
\tag{18}
```

因为 $`g\ge1`$ 且 $`e^{\gamma s}-1\ge\gamma(e^s-1)`$。若 $`W`$ 只在离两端至少 $`b_0`$ 时成立，只需 $`\tau+\ell\le T/2-b_0`$。把余下的时间留在两端，$`s=0`$ 时没有代价。

## 4. 在真实时变桥上控制磁面

粗界 $`W=2`$ 已足以检验新速度的收益。下面证明对一般双端权，只要距两端至少 4，就可取 $`W=1.10`$。此处要对端权重新加权后的桥控制磁面，不能使用无端权真空下的磁矩。

### 4.1 将转角分给同一张面上的若干条动态边

先只让一张目标面上的 $`k`$ 条边动态，其余路径给定，端权任意。取当前时刻 $`t`$。把目标面的有序乘积写为 $`Q=X_1\cdots X_k`$。反向的边先取逆，其间常量吸收到某个 $`X_i`$ 的左右两侧。这里吸收的是时刻 $`t`$ 的值，时间变化的外场仍保留在势里。可把每个 $`X_i`$ 理解为全程以这组固定等距变换换过坐标的自由球面变量。

令 $`P_j=X_1\cdots X_j`$，$`P_0=1`$。沿虚单位 $`d_0`$ 将前缀在当前时刻送到

```math
P_j'=e^{j\theta d_0/k}P_j,\qquad
X_j'=e^{\theta\operatorname{Ad}_{P_{j-1}^{-1}}d_0/k}X_j .
\tag{19}
```

前缀坐标的 Haar 体积不变，$`Q'=e^{\theta d_0}Q`$。对固定当前点，右式就是每条边沿固定方向转角 $`\theta/k`$ 的乘积测地线。

记 $`p^{(k)}`$ 为当前这 $`k`$ 个变量的联合密度。对每个给定初值，在过去、未来两侧各取长度 $`b_1`$，将上述转角乘 $`h(u)`$，其中 $`h(0)=1,h(b_1)=0`$，两侧之外不动。轴向取自当前初值，在各侧传播时保持固定。底测度在给定当前点后是两个方向的独立自由运动。对角度的对数密度二阶导，自由项每侧为 $`-2\int h'^2/k`$。这可直接从右对数噪声方差率 $`1/2`$ 得到，左乘 $`e^{\theta h(u)c}`$ 时自由密度修正的对数为
$`-2\theta\int h' c\cdot dW-\theta^2|c|^2\int h'^2`$。
取对数期望时还有一项一阶导数的方差，非负。

目标面二阶导的绝对值至多 $`h^2`$，因为逐因子两次求导后系数之和是 $`(\sum_{j=1}^k 1/k)^2`$。其余每张相交面只含一条选中边，二阶导恰为 $`-h^2 W_p/k^2`$。每条边有三张这样的面，故可先用 $`B=1+3/k`$ 控制总二阶损失系数。更一般地，只要在两侧支撑上有

```math
1+\frac1{k^2}\sum_{p\ \text{邻面}}
\mathbb E[W_p(t\pm u)\mid X_1(t),\ldots,X_k(t)]\le B ,
```

同一估计就成立。此处 $`p^{(k)}`$ 和条件期望使用相同的路径律，其余路径也可以仍在积分中。对两侧合计，得到沿 (19) 的下界

```math
\left.\frac{d^2}{d\theta^2}\log p^{(k)}(X')\right|_0
\ge-2\int_0^{b_1}\left(\tfrac2k h'^2+B h^2\right)du
=-\kappa_k,\qquad
\kappa_k=2\sqrt{\frac{2B}{k}}\coth\!\left(b_1\sqrt{\frac{Bk}{2}}\right).
\tag{20}
```

等号取 $`h(u)=\sinh(\sqrt{Bk/2}(b_1-u))/\sinh(\sqrt{Bk/2}\,b_1)`$。此处只利用空间变量的光滑性，未对外场路径求时间导数。

(19) 同时平移各个前缀，在固定 $`Q`$ 的纤维上也是保 Haar 体积的双射。因此沿 $`Q`$ 的任意单位大圆，积分掉其余前缀之后的对数密度二阶导也至少 $`-\kappa_k`$，通过对数正混合的方差项即可看出。

### 4.2 从二阶导到半迹均值

写 $`Q=\cos\theta+d_0\sin\theta`$，$`0\le\theta\le\pi`$。令 $`m(\theta)`$ 为 $`Q`$ 的 Haar 密度对 $`d_0`$ 的均匀平均。则 $`(\log m)'(0)=0`$，$`(\log m)''\ge-\kappa`$，其中 $`\kappa`$ 可取 (20) 的任意上界。故 $`m(\theta)e^{\kappa\theta^2/2}`$ 递增。将其与递减的 $`\cos\theta`$ 作反向单调比较，得到

```math
\mathbb E W_{\rm target}
\le\frac{\int_0^\pi\cos\theta\,\sin^2\theta\,e^{-\kappa\theta^2/2}d\theta}
{\int_0^\pi\sin^2\theta\,e^{-\kappa\theta^2/2}d\theta}.
\tag{21}
```

把上限改为无穷，分母变为 $`D_0=\sqrt{\pi/(2\kappa)}(1-e^{-2/\kappa})/2`$，比值变为
$`R_0=(e^{-1/(2\kappa)}+e^{-5/(2\kappa)})/2`$。这是将 $`\sin^2\theta`$、$`\cos\theta\sin^2\theta`$ 展为余弦，再用高斯积分。被延长的两项尾巴绝对值都不超过 $`U=e^{-\kappa\pi^2/2}/(\kappa\pi)`$，所以 (21) 至多 $`R_0+2U/(D_0-U)`$。

### 4.3 先控制两边，再回到三边

取 $`b_1=2`$。若仅保留目标面的两条边且距端点至少 2，则 $`k=2`$，$`B=5/2`$，故 $`\kappa_2\lt 3.18`$。用 (21) 得

```math
\mathbb E W_{\rm target}\lt 0.66 .
\tag{22}
```

现在取一张 $`V_A`$ 面的三条动态边 $`A_i,C_e,A_j`$，距两端至少 4。只固定这三条边在当前时刻的值，对其余变量仍积分。在第 4.1 节的变换中，这三条边之外的路径均不动。九张邻面分别为六张邻接的 $`V_A`$ 面、一张另一侧的穿界面和两张 $`yz`$ 面，各自还有至少两条未固定的动态边。

为了估计 (20) 中的邻面项，先进一步给定目标三条边的**整条路径**。对每一张邻面，再给定除其两条可用动态边以外的全部路径。所剩两边仍是原区间上的带势自由运动，给定外部后端权仍分在首末两端。距当前时刻至多 2 的所有时刻都距原端点至少 2，故逐张用 (22)，再逐层取回条件平均。这样邻面项合计最多 $`9\cdot0.66/9=0.66`$。这里没有同时固定邻面在当前时刻的群元。若先固定了整个当前构型，这一步就会丢失所需的两边积分。

因此对三边边缘密度可用 $`B=1.66`$，得 $`\kappa_3\lt 2.12`$。式 (21) 于是给 $`\mathbb E W_{\rm target}\lt 0.55`$。对 $`2n`$ 张面相加，

```math
\boxed{\ \omega(t)\le1.10,\quad 4\le t\le T-4.\ }
\tag{23}
```

两次比较所用的小数可手算核对。对 $`\kappa=3.18,2.12`$ 都有 $`D_0\gt 0.16`$，$`U\lt 1/120000`$，尾修正小于 $`0.0002`$。两项指数在 $`3.18`$ 时分别小于 $`0.855,0.456`$，在 $`2.12`$ 时分别小于 $`0.791,0.308`$。将正指数用零至八次 Taylor 和下界即可核对。两处 $`\coth`$ 的自变量都大于 $`3.15`$，用 $`\coth(3.15)\lt 1.004`$ 即够。

## 5. 端权比、时间奇通道和适用边界

### 5.1 代入时间表

由 (16)，$`\frac83\sqrt{18/5-3\pi/4}\lt 2.975`$。取 $`W=1.10`$，

```math
J(66/25)\lt 0.87\quad(\eta=9/10),\qquad
J(44/15)\lt 0.86\quad(\eta=1).
```

例如第一项的两个根号 $`\sqrt D,\sqrt{1+D}`$ 分别落在 $`(1.624,1.625)`$ 和 $`(1.907,1.908)`$，对数小于 $`1.263`$。第二项的两个根号分别落在 $`(1.712,1.713)`$ 和 $`(1.983,1.984)`$，对数小于 $`1.309`$。这些单向界代入 (16) 即够，对数上界可用指数的前十项检验。

| $`T`$ | $`\eta`$ | $`\sigma`$ | $`\tau`$ | $`\ell`$ 上界 | $`C_{\rm start}`$ 上界 | $`C_{\rm main}`$ 上界 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | $`9/10`$ | $`7/100`$ | $`1/2`$ | $`2.99`$ | $`0.445`$ | $`2.563`$ |
| 24 | $`9/10`$ | $`1/1000`$ | $`1`$ | $`6.80`$ | $`0.0042`$ | $`2.563`$ |
| 24 | $`1`$ | $`1/1000`$ | $`1`$ | $`6.80`$ | $`0.0042`$ | $`2.815`$ |

第一行用 $`\log\coth(0.0175)\lt 4.05`$，后两行用 $`\log\coth(0.00025)\lt 8.30`$。故每侧先留至少 4 的空白，再走完整条时间表。第一行 $`C_{\rm start}`$ 用 $`e^{0.07}\lt 1.073`$，后两行用 $`e^{0.001}\lt 1.002`$。主段上界分别来自 $`2.975\cdot0.99\cdot0.87`$ 与 $`2.975\cdot1.10\cdot0.86`$。把两段费用相加、在 (7) 再对换 $`b`$ 和 $`b\circ Z_A`$，即得 (1)。初末端的一般非负权由正光滑逼近得到，因为固定有限格、正时间的带势核有界且连续。需保持单态时取规范平均再逼近，亦可直接用双不变热核。

**单独检查热平均的收益。** 若完全不用第 4 节，只用 $`W=2`$，则在 $`\eta=9/10`$ 取 $`\sigma=1/1000,\tau=1`$，主段 $`\ell\lt 6.12`$。无需给端点留白，仍可在 $`T=15`$ 内完成。此时 $`D=4.8`$，由 (16) 得 $`J(4.8)\lt 0.82`$，故 $`C_{\rm main}+C_{\rm start}\lt 2.975\cdot1.8\cdot0.82+0.0051\lt 4.40`$。仅此已将原先 (1) 形式的系数 $`4.6`$ 降低。若在 (10) 丢掉迹项并令 $`g=1`$，以 $`W=1.10`$ 计算的主段预算则为 $`2.975\cdot0.99`$，还需另外控制起步的 $`k_A(p_t)`$。

### 5.2 转入真实双向条件概率

在外部整条历史给定的条件下，夹层任一有限窗的初末消息 $`a_0,b_0`$ 分别来自过去和未来，保持中间规范群和整层翻转。对任意确定的连续外场，可用两端自由的长区间取极限。固定体积单位时间的自由热核有正下界，势有界，因而正核归一化后的任意两行有一致共同部分，远端影响逐步消失。这也给出真实真空外部历史下几乎处处的条件律版本。

取实的中间单态奇函数 $`F,G`$，分别位于窗口两端。令 $`a=a_0 F_+`$，$`b=b_0 G_+`$，其中正部记为下标 $`+`$。整层翻转对称性给出

```math
\frac{|\mathbb E[FG\mid Y]|}{\mathbb E[|F||G|\mid Y]}
=\frac{|Z(a,b)-Z(a,b\circ Z_A)|}{Z(a,b)+Z(a,b\circ Z_A)}
\le \tanh(Cn/2).
\tag{24}
```

这里 $`Y`$ 只给外部历史。用 Cauchy 控制分母即得 (2) 的单态版本。对任意双端正权，(1) 本身仍成立，但若两权已破坏翻转对称性，(24) 的第一个等式不再自动成立。

若奇空间还包含中间非单态，条件传播保持各顶点自旋。对一个带荷顶点，在条件密度下用六条腿的梯度和比较规范 Casimir，得动能形式至少为 $`(3/4)/6=1/8`$ 倍二次范数平方。把末端函数向前条件化为 $`F_s`$，由扩散乘积法则

```math
\partial_s\int |F_s|^2 p_s=\tfrac12\int|\nabla F_s|^2p_s .
```

故非单态的范数收缩至多 $`e^{-T/8}`$，对这里的窗口严于 (2)。各空间正交，取较大者即可。

按 Markov 性串接 $`24`$ 的窗口，余段只用范数收缩，得到

```math
\rho(t,t+S)\le
\tanh(1.285 n)^{\lfloor S/24\rfloor},\qquad
-\frac1{24}\log\tanh(1.285 n)\ge\frac1{12}e^{-2.57n}.
\tag{25}
```

若沿原格法向同时选取 $`\lfloor L/2\rfloor`$ 个不交双层块，给定块外历史后它们独立，物理单通量函数在每块都奇。条件算子范数相乘，再对两端条件二次范数用 Cauchy，直接给出 $`m_{100,L}\ge\lfloor L/2\rfloor e^{-2.57 L^2}/12`$。这只说明时变条件界如何接回原格，前稿直接作用于原格静态奇态的下界更强。

### 5.3 瞬时界还差什么

本证明比较的是两套初末权的整个桥。要以任意短的 $`T`$ 拟合相同热平均，(17) 的 $`\sigma/\tau`$ 与 (18) 允许的主段时长会互相制约。也可以从变分式本身看出问题。令 $`y(t)`$ 表示所选热时间表下的 $`k_A(q_t)/n`$，若直接对 (11) 中的 $`y/(1+dy)`$ 取统一上界 $`1/d`$，则相应速度预算含有 $`\int\dot s^2/(1-e^{-s})dt`$。只从零走到 $`s=1`$，这个积分就至少为 $`(\int_0^1(1-e^{-u})^{-1/2}du)^2/T`$。主段必须保留 (12) 的耗散抵扣，不能把固定窗的增益除以任意小的时间就解释成瞬时 Poincaré 界。这里的新结论是 (1)、(2)、(25)。面积损失仍来自热平均使每一张 $`V_A`$ 面同时按 $`e^{-3s/2}`$ 衰减。
