# 均匀一的双层截面与单通量能量下界

[本轮下界](README.md) · [进一步的耗散](DISSIPATION.md) · [指数优化](ACTION.md) · [先前的端点翻转](../membrane/README.md)

空间为三维周期立方格，$`L\ge6`$，记 $`n=L^2`$。取单位三球、Haar 概率、连续虚时间和完整表示，

```math
G=-\frac14\sum_e\Delta_e-\sum_p W_p,\qquad
W_p=\frac12\operatorname{Tr}U_p,\qquad K=G-E_0 .
```

**主要进展是把奇态正负两部分的平方密度做热平均。** 只在一层法向边上平均，最终两份密度相同。沿途电能下降，正好能支付把两份密度送到同一点的部分代价。中间层 Gauss 约束还迫使其他边的电能一起下降。

- 对任意给定的真实群值连续外部路径，双层截面的奇通道有 $`\rho(t,t+15)\le\tanh(2.3n)`$。另有直接的单时刻条件 Poincaré 界，见第 3 节。
- 对时间无关的任意外场，双层截面物理奇隙 $`\alpha`$ 满足 $`T_b\alpha e^{2T_b\alpha}\ge e^{-1.62T_b n}`$，其中 $`T_b=3\pi/5`$。这里的物理条件是中间顶点满足 Gauss 约束。
- 对原均匀格，记 $`\lambda=m_{100,L}`$，$`T_*=6\pi/11`$。第 6 节独立推出 $`\lambda\ge (1-o(1))L\,e^{-(48\pi/55)n}/T_*`$。若采用项目已有的定向六边星有理证书，指数系数进一步变成
$`\frac{6\pi}{11}\,0.92362936 \lt  1.583 .`$
  第 6 节也给出有限 $`L`$ 公式。这个改进直接估计原格的物理奇态，未把给定外场的静态结论套到时变条件律上。

这些下界仍有面积指数损失。尚未证明 $`c/L`$，也没有找到双层的最坏外场反例。

## 1. 哪些变量还在运动

横向顶点记为 $`i\in(\mathbb Z/L)^2`$。在三个相邻平面 $`0,1,2`$ 间，留下 $`A_i:0\to1`$、$`B_i:1\to2`$ 和平面 1 上的正向切向边 $`C_e`$。平面 0、2 上相应的外部切向路径分别为 $`D_e(t),E_e(t)`$，$`e=(i,j)`$。以下 $`X\cdot Y=\operatorname{Re}(XY^{-1})`$ 用单位四元数记。全部与夹层有关的磁权是 $`\exp\int V(t)\,dt`$，其中

```math
V=V_A+V_B+V_C,\qquad
V_A=\sum_e (A_i C_e A_j^{-1})\cdot D_e,\qquad
V_B=\sum_e (B_i E_e B_j^{-1})\cdot C_e,\qquad
V_C=\sum_{\square\subset 1}W_\square(C).
\tag{1}
```

底测度是 $`4n`$ 条独立的平稳球面 Brownian 运动，生成元各为 $`\Delta/4`$。记 $`Z_A`$ 为整个 $`A`$ 层取负，$`Z_B`$ 类似。常时间的中间规范作用为

```math
(A_i,B_i,C_e)\mapsto(A_i g_i^{-1},g_i B_i,g_i C_e g_j^{-1}).
```

取所有 $`g_i=-1`$ 就是 $`Z_A Z_B`$。因此中间单态上的 $`Z_A`$ 奇函数在 $`Z_B`$ 下也奇。下文把单时刻条件密度记作 $`q_t`$，$`\rho(s,t)`$ 是两时刻分别取单位二次范数的 $`Z_A`$ 奇函数时相关绝对值的上确界。函数可依赖给定的外部历史，不同时知道两端。

在双向时间轴上先用两端自由的长区间定义条件律。固定 $`L`$，任意单位时间核都在两个严格正常数之间，自由热核在紧空间上有正下界，而 $`|V|\le5n`$。给未来乘任意非负消息再行归一后，各行都支配同一个概率测度乘上下界之比。逐步收缩、反向再做一次，给出两端无关的局部极限。因此 $`q_t`$ 是过去、未来两个正消息的乘积再归一，保留上述静态群作用。真实真空下再给定外部历史，先额外固定远端的内部构型，真空变换的端因子在桥中消去。两端送远后得到同一个版本，几乎处处成立。任意连续外场的估计都在这个版本上陈述。

### 规范约化留下的奇变量

令 $`P_i=A_i B_i`$，$`Q_e=A_i C_e A_j^{-1}`$。在单时刻，Haar 换元把 $`A`$ 分出，中间单态只看 $`(P,Q)`$。此时

```math
V=\sum_e [Q_e\cdot D_e+Q_e\cdot(P_i E_e P_j^{-1})]
+\sum_\square W_\square(Q).
```

记 $`L_X^a,R_X^a`$ 为沿单位虚四元数 $`e_a`$ 左乘、右乘的实导数。单态上的动能恰为

```math
-\frac14\left(\sum_i\Delta_{P_i}+\sum_e\Delta_{Q_e}+
\sum_{i,a}\left[L_{P_i}^a+\sum_{e:i\to j}L_{Q_e}^a
-\sum_{e:j\to i}R_{Q_e}^a\right]^2\right).
\tag{2}
```

前两项分别来自 $`B,C`$，最后一项来自左乘 $`A_i`$。这也是不能把 $`Q_e`$ 当作独立私边积分的原因。各 $`A_i`$ 的单时刻边缘是独立 Haar，$`P_i`$ 却仍可承载奇信号。两侧外场都取单位元时，单层转子的磁化证明没有直接给出 $`P_i`$ 的有序下界。

有一个可手查的特例。若左外场存在与时间无关的单位虚四元数 $`d_i`$，满足 $`d_i D_e(t)=D_e(t)d_j`$，则同时左乘 $`A_i\mapsto e^{\theta d_i}A_i`$ 保持整个条件律。角度 $`\pi`$ 就是 $`Z_A`$。沿这条圆轨道，奇函数只有奇 Fourier 模，故 $`\int |f|^2q_t\le n\int|\nabla_A f|^2q_t`$，即 $`\alpha(t)\ge1/(4n)`$。左外场恒等时可用完整的共同 $`SU(2)`$，三个方向相加给 $`3/(4n)`$。若右外场也恒等，中间单态又在 $`Z_B`$ 下奇，右乘所有 $`B_i`$ 再独立给 $`3/(4n)`$，合计 $`3/(2n)`$。一般外场的闭路平行移动可没有公共不动轴。

再用自由点核对 (2) 的归一化。去掉磁势后，中间单态若在两层都奇，每层至少一条边带半整数自旋，故最低动能至少 $`3/2`$。一个 $`P_i`$ 的实分量恰好取到，(2) 中的 $`\Delta_{P_i}`$ 和最后的平方和分别贡献 $`3/4`$。下文恢复 $`r=1`$。

## 2. 任意时变外场下的双层奇收缩

固定时长 $`T`$，从任意内部起点出发，末端乘非负的中间单态 $`b`$。记 $`Z(b)`$ 为带磁权的期望，$`\nu_b`$ 为归一律。先取有界、在正 Haar 测度集上非零的 $`b`$。以下比较 $`Z(b)`$ 与 $`Z(b\circ Z_A)`$。

### 2.1 让中间顶点随法向边转动

每点独立取等概率 $`\epsilon_i=\pm1`$，固定单位虚四元数 $`d`$，置 $`a_i=\epsilon_i d`$，$`R_i=\exp(\theta a_i)`$。取 $`\theta(0)=0,\theta(T)=\pi`$。作适应变换

```math
A'_i=R_i A_i g_i^{-1},\qquad B'_i=g_i B_i,\qquad
C'_e=g_i C_e g_j^{-1},\qquad
\dot g_i=g_i\dot\theta\, b_i,\quad g_i(0)=1 .
\tag{3}
```

此处 $`b_i`$ 是角速度系数，与端权 $`b`$ 分开。令 $`\chi_i=\operatorname{Ad}_{A_i^{-1}}a_i`$，在中间平面定义自伴矩阵
$`(M z)_i=\sum_{j\sim i}\operatorname{Ad}_{C_{ij}}z_j`$，反向边取逆。所有量都在原路径的当前时刻求值。取

```math
\mathbf b=(b_i)_i=(I/6+M/36)\chi .
```

把右对数增量 $`(\circ dX)X^{-1}`$ 按 Stratonovich 理解，剥掉外层正交转动后，额外漂移是 $`\dot\theta\,\beta`$，分量为

```math
\beta_{A_i}=a_i-\operatorname{Ad}_{A_i} b_i,\qquad
\beta_{B_i}=b_i,\qquad
\beta_{C_e}=b_i-\operatorname{Ad}_{C_e} b_j .
```

例如 $`A'_i`$ 的外层转动是 $`\operatorname{Ad}_{R_i}`$，它固定 $`a_i`$。于是

```math
\begin{aligned}
\|\beta\|^2
&=\|\chi\|^2-2\langle\chi,\mathbf b\rangle+
\langle \mathbf b,(6I-M)\mathbf b\rangle\\ &=\|\chi\|^2-\frac16\left\langle\chi,
\left[I+M/6+(M/6)^2+(M/6)^3\right]\chi\right\rangle .
\end{aligned}
```

$`M`$ 的范数至多 4，方括号半正定。$`M,M^3`$ 的对角块为零，$`M^2`$ 的对角块为 $`4I_3`$，因为横向图无三角形，每个点有四条两步原路返回。因此逐条原路径都有

```math
\mathbb E_\epsilon\|\beta\|^2=\eta_0 n,\qquad
\eta_0=1-\frac16-\frac4{216}=\frac{22}{27}.
\tag{4}
```

若只让各顶点回应本点的法向边，取 $`\mathbf b=\chi/6`$ 得 $`5/6`$。式 (3) 的规范部分逐张保持磁面，独立符号平均只令 $`V_A`$ 乘 $`\cos^2\theta`$。

自由运动的右对数噪声 $`dW`$ 每分量方差率为 $`1/2`$。按乘积法则，外层正交转动有界变差。用密度
$`\mathcal D=\exp[-2\int\dot\theta\,\beta\cdot dW-\int\dot\theta^2\|\beta\|^2dt]`$
改变底测度，变换后的路径就是同初值的自由运动。随机积分按 Itô 理解，漂移平方积分有确定上界。末端只差规范作用及 $`Z_A`$，故

```math
\frac{Z(b\circ Z_A)}{Z(b)}
=\mathbb E_{\nu_b}\left[\mathcal D\,
\exp\int(V(X')-V(X))dt\right].
```

先在原路径上平均辅助符号，线性随机积分相消。这里没有令加权桥的噪声均值为零。对数 Jensen 给出

```math
\log\frac{Z(b)}{Z(b\circ Z_A)}
\le\int_0^T\left(\eta_0 n\dot\theta^2+
\sin^2\theta\,\mathbb E_{\nu_b} V_A(t)\right)dt .
\tag{5}
```

### 2.2 离开端点后的单边平均

再固定除一条 $`A_i`$ 外的全部路径。该边的势为 $`a(t)\cdot X`$，$`|a|\le4`$。对从当前群元出发、时长 $`s`$ 的任意正末端消息 $`m`$，在单位方向有

```math
\partial^2\log m\ge-2\sqrt2\coth(\sqrt2\,s).
\tag{6}
```

确实，从转过微角 $`u`$ 的初值出发，把路径左乘 $`\exp(u h(r)d)`$，其中 $`h(0)=1,h(s)=0`$。作与 (3) 相同的单边自由密度变换。对数期望二阶导由非负的分数方差及对数权二阶导的平均组成，后者至少为 $`-\int_0^s(2h'^2+4h^2)dr`$。取 $`h(r)=\sinh(\sqrt2(s-r))/\sinh(\sqrt2 s)`$ 即得 (6)。固定端点由正热核近似。末端自由时可直接取 $`h=e^{-\sqrt2 r}`$，得到 $`-2\sqrt2`$，不依赖时长。

当 $`2\le t\le T-2`$，过去和未来两侧相加，单边密度 $`p`$ 满足 $`-\nabla^2\log p\le\kappa I`$，$`\kappa=4\sqrt2\coth(2\sqrt2)\lt 5.71`$。分部积分得 $`\int p|\nabla\log p|^2\le3\kappa`$。对任一涉及该边的半迹 $`W`$，有 $`\Delta W=-3W`$，$`|\nabla W|^2=1-W^2`$。记 $`w=\int Wp`$，则

```math
9 w^2=\left(\int p\,\nabla W\cdot\nabla\log p\right)^2
\le 3\kappa(1-w^2),\qquad |w|\lt 0.81 .
```

去掉额外条件后 $`\mathbb E_{\nu_b}V_A(t)\le1.62n`$。端权可耦合所有内部边，这个步骤仍成立。

### 2.3 传播常数

在 $`T=15`$ 的中间取一段让 $`\dot\theta=v(\sin\theta+\varepsilon)`$，
$`v=\sqrt{1.62/\eta_0}`$，$`\varepsilon=1/100`$。段长 $`\ell\le\pi\log(101)/v\lt 11`$，用 $`\sin\theta\ge 2\theta/\pi`$ 在前半段积分即可。两端取常角。式 (5) 的右侧除以 $`n`$ 至多

```math
4\sqrt{1.62\,\eta_0}+1.62\,\varepsilon^2\ell
=4\sqrt{1.32}+1.62\,\varepsilon^2\ell\lt 4.6 .
```

把端权换成 $`b\circ Z_A`$ 得反向比。若 $`f`$ 是实奇单态，取 $`b`$ 为 $`f_+`$ 乘未来消息，$`b\circ Z_A`$ 就是 $`f_-`$ 乘同一消息。两正数之差除以和的绝对值至多 $`\tanh(2.3n)`$。因此逐初值有

```math
|\mathbb E[f(X_{t+15})\mid X_t]|
\le\tanh(2.3n)\,\mathbb E[|f(X_{t+15})|\mid X_t].
```

取二次范数，再作截断逼近，得到

```math
\rho(t,t+15)\le\tanh(2.3n).
\tag{7}
```

各窗可以按 Markov 性相乘。长时间收缩率至少为 $`-\log(\tanh(2.3n))/15\ge(2/15)e^{-4.6n}`$。

即使定义 $`\rho`$ 时保留非单态，(7) 仍成立。条件消息对中间群不变，传播保持各顶点自旋。若某顶点带荷，用该点六条腿的 Cauchy 不等式，在 $`q_t`$ 下动能形式至少为其规范 Casimir 的 $`1/6`$，即至少 $`1/8`$ 倍平方范数。对从末端向前条件化的函数 $`f_s`$，有
$`\partial_s\int |f_s|^2q_s=\frac12\int|\nabla f_s|^2 q_s`$，由扩散的乘积法则得到。因此该分量的范数收缩至多 $`e^{-15/8}`$。不同分量正交。

## 3. 不用时间端点的单时刻界

以下直接估计
$`\alpha(t)=\inf_{Z_A f=-f}\int|\nabla f|^2 q_t/(4\int |f|^2 q_t)`$。单个有限时间窗的收缩不能直接给出这个瞬时下界。结果为

```math
\alpha(t)\ge
\frac{3}{\pi^2(1+\sqrt n)}
\exp\!\left[-4\sqrt{2\eta_0}\,n-45(\sqrt n+1)\right].
\tag{8}
```

这里的主要损失来自要求对每一个初值都能找到一批翻转方向。先在任意两端自由的有限区间内证明，记当前密度为 $`q`$。对任一初值 $`x`$、任一固定虚单位 $`d`$，写 $`R_{\epsilon,\alpha}x`$ 为只把 $`A_i`$ 左乘 $`\exp(\alpha\epsilon_i d)`$。

### 3.1 在整条半圆上选择同一批符号

向过去、未来各从 $`x`$ 出发，在 (3) 里改取 $`\theta(u)=\alpha h(u)`$，$`u`$ 是距当前时刻的时间，

```math
v_0=\sqrt{2/\eta_0},\qquad r(u)=2\arctan e^{-v_0u},\qquad h=2r/\pi .
```

这次初值变为 $`R_{\epsilon,\alpha}x`$，远端自由。对每个固定符号列作对数 Jensen，暂不平均符号。以 $`\mathbb E_x^\pm`$ 表示两侧各自从 $`x`$ 出发的磁倾斜期望。单侧的磁差逐路径为

```math
-\sin^2\theta\,V_A+
\sin\theta\cos\theta\,\sum_i\epsilon_i l_i+
\sin^2\theta\,\sum_{e=(i,j)}\epsilon_i\epsilon_j k_e .
```

由 (1) 对各条法向边分别线性，$`|l_i|\le4, |k_e|\le1`$。漂移项的 $`\beta`$ 不依赖 $`\alpha`$。故两侧 Jensen 下界中随机积分对 $`\alpha`$ 线性。把它和磁差的一次项合并，恰为 $`\alpha\sum_i\epsilon_i\partial_{i,d}\log q(x)`$，其中 $`\partial_{i,d}`$ 是 $`A_i`$ 上的左乘导数。理由是实际对数比与可微下界在零点相等，两边微角都可取，导数必相同。

对 $`|\alpha|\le\pi/2`$ 有 $`|\theta|\le r`$。把动能项先按 $`\eta_0 n`$ 计，磁损失先按 $`2n\sin^2r`$ 计。两侧合计至多
$`2n(\eta_0 v_0+2/v_0)=4\sqrt{2\eta_0}\,n`$，因为 $`r'=-v_0\sin r`$。下面取各剩余项在整段角度上的绝对上界之和 $`B_\epsilon(x)`$。估计给出

```math
\log\frac{q(R_{\epsilon,\alpha}x)}{q(x)}
\ge -4\sqrt{2\eta_0}\,n-B_\epsilon(x),\qquad
\mathbb E_\epsilon B_\epsilon(x)\le45\sqrt n .
\tag{9}
```

具体地，各项的上界及其符号平均如下。

1. 一次项取 $`(\pi/2)|\sum_i\epsilon_i\partial_{i,d}\log q(x)|`$。由 (6) 的自由端版本，每侧消息沿任一单边大圆的对数二阶导至少 $`-2\sqrt2`$。沿两个方向各积分一整圈，得一阶导模至多 $`2\pi\sqrt2`$。即使不固定其他边也成立，因为正混合的对数二阶导额外增加一个方差。两侧合计后，上界的符号平均至多 $`2\pi^2\sqrt{2n}`$。
2. 动能波动取两侧各自对 $`r'^2\,|\|\beta\|^2-\eta_0 n|`$ 的时间积分及 $`\mathbb E_x^\pm`$。逐原路径，$`\|\beta\|^2=\epsilon^\top S\epsilon`$，由 (4) 前的二次型有 $`0\le S\le I`$，$`\operatorname{Tr}S=\eta_0n`$。符号方差 $`4\sum_{i\lt j} S_{ij}^2\le 2n`$，故这部分的平均至多 $`2v_0\sqrt{2n}`$。
3. 磁差剩余取两侧对 $`r|\sum_i\epsilon_i l_i|+\sin^2r|\sum_e\epsilon_i\epsilon_j k_e|`$ 的时间积分及 $`\mathbb E_x^\pm`$。这里 $`|\sin\theta\cos\theta-\theta|\le r`$。两种符号和分别有二次范数上界 $`4\sqrt n,\sqrt{2n}`$，因横向图是简单图。用 $`\int_0^\infty r\,du\le2/v_0`$，这部分的平均至多 $`(16+2\sqrt2)\sqrt n/v_0`$。

三项系数之和小于 45。$`B_\epsilon`$ 在所有符号同时取负时不变，且 $`q(Z_A x)=q(x)`$。于是 (9) 延伸到 $`0\le\alpha\le\pi`$，后半段用角度 $`\alpha-\pi`$。

### 3.2 从密度比较到梯度

逐 $`x`$ 用 Markov 不等式，至少 $`1/(1+\sqrt n)`$ 的符号列满足 $`B_\epsilon\le45(\sqrt n+1)`$。记 (8) 中负指数的绝对值为 $`C_n`$。沿每条好半圆，用 $`f(Z_A x)=-f(x)`$ 得

```math
4|f(x)|^2 q(x)
\le\pi e^{C_n}\int_0^\pi q(R_{\epsilon,\alpha}x)
\left|\sum_i\epsilon_i\partial_{i,d} f(R_{\epsilon,\alpha}x)\right|^2d\alpha .
```

左侧只计好符号，右侧放宽到全部符号。对 $`x`$ 作 Haar 积分，逐符号逐角度换元后，右侧平均只余 $`\pi^2 e^{C_n}\int q\sum_i|\partial_{i,d} f|^2`$。对三个正交的 $`d`$ 求和，得到 (8)。证法甚至只用到 $`A`$ 层梯度。先对光滑奇函数送远两端，再用固定体积正密度下的形式逼近即可。

## 4. 静态夹层和原格共用的热平均

下面改用时间无关的真实 Hamiltonian。对静态外场的双层夹层，$`K`$ 取 (1) 所定义的条件 Hamiltonian 减去自身基态能量。对原格，$`K`$ 仍为全格相对 Hamiltonian。两者都选定一个法向层 $`A`$，其余动态边记成 $`R`$。记 $`m`$ 为 $`A`$ 每条边上保有完整规范自由度的端点数，夹层 $`m=1`$，原格 $`m=2`$。置

```math
\eta=(1+m/9)^{-1},\qquad a=3/2,\qquad T_m=\pi\eta/a .
```

取实归一本征态 $`\psi`$，满足 $`K\psi=\lambda\psi`$，在 $`Z_A`$ 下奇，在所用顶点上是规范单态。设
$`u_\pm=\sqrt2\max(\pm\psi,0)`$，两者都归一且动能期望与 $`\psi`$ 相同。用 $`H_s=\exp(s\sum_{i\in A}\Delta_i/4)`$ 作用在**密度**上，

```math
p_s^\pm=H_s u_\pm^2,\qquad
p_\infty^+=p_\infty^-=\int\psi^2\,dA .
\tag{10}
```

最后一个等式逐 $`R`$ 成立，来自整层翻转。$`s`$ 是辅助热时间。物理传播始终用 $`K`$，并没有真的关掉 $`V_A`$。

### 4.1 球面热流的 Fisher 信息

对正密度 $`p`$ 写
$`k_D(p)=\frac1{16}\int p|\nabla_D\log p|^2=\frac14\int|\nabla_D\sqrt p|^2`$。
需要的常数是

```math
k_A(H_s p)\le e^{-3s/2} k_A(p).
\tag{11}
```

为核对指数，令 $`w=\log H_s p`$。热方程及分部积分给

```math
\frac{d}{ds} k_A(H_s p)
=-\frac1{32}\int H_s p\left(|\nabla_A^2 w|^2+2|\nabla_A w|^2\right).
```

这里使用单位三球的 Ricci 张量 $`2g`$。只保留 Ricci 项会得到较慢的 $`e^{-s}`$。在一个球上固定其他变量，以下括号表示以 $`e^w`$ 为权积分。记 $`z=\nabla w,\ F=|z|^2,\ H=\nabla^2w,\ S=H-g\Delta w/3`$。积分 Bochner 公式及 $`\operatorname{div}(e^w Fz)`$ 得

```math
\begin{aligned}
\langle(\Delta w)^2\rangle
&=\langle |H|^2+2F+3H(z,z)+F^2\rangle,\\ \langle H(z,z)\rangle
&=\tfrac35\langle S(z,z)\rangle-\tfrac15\langle F^2\rangle .
\end{aligned}
```

代回 $`|S|^2=|H|^2-(\Delta w)^2/3`$，得到

```math
\langle |H|^2-F\rangle
=\left\langle\tfrac32|S|^2+\tfrac9{10}S(z,z)+\tfrac15 F^2\right\rangle
\ge \tfrac{11}{100}\langle F^2\rangle .
```

最后用 $`|z\otimes z-gF/3|^2=2F^2/3`$ 配方。逐球相加，跨球的 Hessian 平方非负，故导数至多 $`-3k_A/2`$。这证明了 (11)。

### 4.2 中间层强制的额外耗散

对每个保留的端点 $`v`$，写 $`Y_v^A,Y_v^R`$ 为规范生成元在两组边上的三分量部分，沿单位虚四元数求导。$`Y^R`$ 在该点用到五条边，其中四条切向边可能同时在另一端用到。给共享边每端一半，给余下的法向边全权，带权 Cauchy 的分母是 $`4\cdot2+1=9`$。因此对任意导数向量都有

```math
\sum_v|Y_v^R F|^2\le9|\nabla_R F|^2.
\tag{12}
```

若 $`F`$ 是单态，左侧等于 $`\sum_v|Y_v^A F|^2=m|\nabla_A F|^2`$。于是
$`|\nabla_A F|^2\le\eta|\nabla F|^2`$。

还需要 (12) 的**差值版本**。令 $`p_s=H_s p`$，其中 $`p`$ 是规范不变的正密度。以 $`p`$ 抽样 $`(A,R)`$，仅将 $`A`$ 作热传播得到 $`(A',R)`$。因 $`H_s`$ 与 $`R`$ 导数对易，

```math
\nabla_R\log p_s(A',R)
=\mathbb E[\nabla_R\log p(A,R)\mid A',R].
```

$`Y_v^R`$ 的系数也只看 $`R`$，所以同一关系对它成立。对 $`\nabla_R\log p`$ 减去上述条件均值后用 (12)，再取平均。$`p,p_s`$ 都是单态，因为双不变热核与规范群对易。于是

```math
\begin{aligned}
144[k_R(p)-k_R(p_s)]
&\ge \sum_v\mathbb E\big|Y_v^R\log p(A,R)-Y_v^R\log p_s(A',R)\big|^2\\ &=\sum_v\left(\mathbb E|Y_v^R\log p(A,R)|^2-
\mathbb E|Y_v^R\log p_s(A',R)|^2\right)\\ &=16m[k_A(p)-k_A(p_s)] .
\end{aligned}
```

中间一步是同一条件下的全方差公式，最后一步分别在两份密度上用 Gauss 约束。即

```math
k_R(p)-k_R(p_s)
\ \ge\ \frac m9\, [k_A(p)-k_A(p_s)] .
\tag{13}
```

分别在两个时刻使用非差值的不等式再相减，不能推出 (13)。这里的条件方差同时处理了所有共用的切向边。

每张含 $`A`$ 的面有两条不同的 $`A`$ 边，所以 $`H_s V_A=e^{-as}V_A`$，其余面保持原样。由 (13) 得

```math
\langle\sqrt{p_s},K\sqrt{p_s}\rangle
\le \langle\sqrt p,K\sqrt p\rangle+
(1-e^{-as})\int p V_A
-\eta^{-1}[k_A(p)-k_A(p_s)] .
\tag{14}
```

### 4.3 用真实传播比较两份密度

先取光滑严格正的归一单态 $`u`$，令 $`p=u^2`$，$`g_t=e^{-tK}u`$，$`\rho_t=H_{s(t)}p`$，$`s(0)=0`$。定义

```math
F(t)=\int\rho_t\log\frac{g_t}{\sqrt{\rho_t}},\qquad
z_t=\log\frac{g_t}{\sqrt{\rho_t}} .
```

$`F(0)=0`$。用 $`\partial_t\rho_t=\dot s\Delta_A\rho_t/4`$ 和 $`\partial_t g_t=-K g_t`$ 分部积分，得到

```math
F'(t)=-\langle\sqrt{\rho_t},K\sqrt{\rho_t}\rangle+
\frac14\int\rho_t|\nabla z_t|^2
-\frac{\dot s}{4}\int\rho_t\nabla_A\log\rho_t\cdot\nabla_A z_t .
\tag{15}
```

例如写 $`g_t=\sqrt{\rho_t}e^{z_t}`$，$`\Delta z_t`$ 与 $`\nabla\log\rho_t\cdot\nabla z_t`$ 的积分恰抵消。由于 $`z_t`$ 是单态，(12) 给 $`|\nabla z_t|^2\ge\eta^{-1}|\nabla_A z_t|^2`$。末两项配方至少为 $`-\eta\dot s^2 k_A(\rho_t)`$。用 (11)、(14)，得到

```math
\begin{aligned}
F'(t)\ge{}&
-\langle u,Ku\rangle-(1-e^{-as})\int pV_A\\ &+\eta^{-1}\left[1-(1+\eta^2\dot s^2)e^{-as}\right]k_A(p).
\end{aligned}
```

取 $`e^{-as(t)/2}=\cos(at/(2\eta))`$，$`0\le t\lt T_m`$。方括号恰为零，$`s(t)\to\infty`$，同时 $`\int_0^{T_m}(1-e^{-as(t)})dt=T_m/2`$。固定光滑正初值时，密度在终点趋于严格正的 $`A`$ 平均，故

```math
\int p_\infty\log\frac{e^{-T_m K}u}{\sqrt{p_\infty}}
\ge -T_m\langle u,Ku\rangle-\frac{T_m}{2}\int u^2 V_A .
\tag{16}
```

对 (10) 的两个初值，先用归一化的
$`(\sqrt{\psi^2+\delta^2}\pm\psi)/\sqrt2`$，$`\delta\gt 0`$。两初值由翻转关联，终端密度仍相同。令 $`\delta\downarrow0`$，初值在一阶 Sobolev 范数收敛，因实函数正负部分满足链式法则且零水平集上弱梯度几乎处处为零。正时间传播在固定紧空间上把初值送到严格正函数，极限两函数的最小值都为正。密度一致收敛，$`x\log x`$ 在零处连续延拓，故 (16) 可取极限。

记 $`G_+=(e^{-T_m K}u_+)`$，$`G_-=(e^{-T_m K}u_-)`$，$`p_A=\int\psi^2 dA`$。对两支相加，$`\int u_\pm^2 V_A=\langle\psi,V_A\psi\rangle=:w_A`$，得到

```math
\int p_A\log\frac{G_+ G_-}{p_A}\ge -2T_m\lambda-T_m w_A.
\tag{17}
```

而两支传播后的重叠为

```math
\int G_+G_-=
\frac{\langle|\psi|,e^{-2T_mK}|\psi|\rangle-e^{-2T_m\lambda}}2
\le T_m\lambda .
\tag{18}
```

这里用 $`K\ge0`$，没有假定 $`|\psi|`$ 是本征函数。对 (17) 用 Jensen，得

```math
T_m\lambda e^{2T_m\lambda}\ge e^{-T_m w_A}.
\tag{19}
```

## 5. 静态双层和时变外场的分界

静态夹层正基态唯一且为中间单态，平方给出条件密度。基态变换把单态奇隙等同于该密度下单态的奇 Poincaré 常数。取 $`m=1`$，$`T_b=T_1=3\pi/5`$，$`\lambda=\alpha`$。由 (19) 和 $`w_A\le2n`$ 已有一条下界。用第 2 节还能减小面积系数。

取时长 4、两端乘 $`|\psi|`$ 的路径律 $`\nu`$，用 $`K`$ 做能量平移，归一化前总质量为 $`B\le1`$。令 $`\sigma`$ 是两端 $`\psi`$ 的符号乘积。由本征方程及正核，

```math
d=\mathbb E_\nu\sigma=e^{-4\alpha}/B\in[e^{-4\alpha},1],
\qquad \mathbb E_\nu[\sigma V_A(2)]=d\,w_A.
```

固定初值后用第 2.2 节，再平均初值，得到 $`\mathbb E_\nu V_A(2)\le 2n\sqrt{5.71/8.71}`$。因此

```math
\frac{w_A}{2n}\le
\frac{\sqrt{5.71/8.71}+1-d}{d}.
```

若 $`\alpha\le10^{-5}`$，右端小于 $`0.81`$，代入 (19) 即得 $`T_b\alpha e^{2T_b\alpha}\ge e^{-1.62T_b n}`$。若 $`\alpha\gt 10^{-5}`$，由 $`n\ge36`$ 同一式自动成立。放开中间单态限制，非单态另有 $`1/8`$ 下界。两者合并可取 $`\alpha\ge e^{-1.62T_b n}/(3T_b)`$，因为 $`x e^{2x}\ge y`$ 且 $`0\lt y\le1`$ 时 $`x\ge y/3`$。

对时变外场，(15) 若保留真实时间传播，其势能项变为 $`K(t)`$，而 $`\langle u,K(t)u\rangle`$ 通常不等于同一低能量。更直接地，令 $`\alpha(t)`$ 是瞬时条件常数，$`q_t`$ 是前后消息的乘积。基态变换回去的零能算子是

```math
K[q_t]=-\tfrac14\Delta+\frac{\Delta\sqrt{q_t}}{4\sqrt{q_t}} .
```

其乘法项没有已知的 (14) 中两条 $`A`$ 边的本征关系。即使把外场冻结在当前值，得到的基态平方也未必等于 $`q_t`$。因此此处对一般历史保留 (7)、(8)。

## 6. 直接回到原均匀格，同时用全部截面

设 $`\psi`$ 是原格归一实物理单通量最低态。两个不同截面翻转之积是中间所有顶点的中心规范变换，故 $`\psi`$ 对每个 $`A_j`$ 都奇。用 $`V_j=V_{A_j}`$，$`\bar w=L^{-1}\sum_j\langle\psi,V_j\psi\rangle`$。现在 $`m=2`$，$`T_*=T_2=6\pi/11`$。式 (17) 的 $`G_+,G_-`$ 对各 $`j`$ 完全相同，只有终端密度 $`p_j=\int\psi^2 dA_j`$ 不同。

### 6.1 平均密度带来的额外因子

令 $`J`$ 在 $`L`$ 个截面上均匀，给定 $`J=j`$ 后按 $`p_j`$ 抽取全构型 $`X`$，包括把 $`A_j`$ 重新抽成独立 Haar。令 $`\bar p=L^{-1}\sum_j p_j`$。平均 (17)，用

```math
I(J;X)=\frac1L\sum_j\int p_j \log\frac{p_j}{\bar p}
```

把对数分为 $`\log(G_+G_-/\bar p)-\log(p_j/\bar p)`$ 后，(17) 的左侧平均恰为

```math
\int\bar p\log\frac{G_+G_-}{\bar p}-I(J;X)
\ \le\ \log\int G_+G_--I(J;X).
```

右边用的是 Jensen。结合 (18) 得

```math
\boxed{\quad
\log(T_*\lambda)\ge -2T_*\lambda-T_*\bar w+I(J;X).
\quad}
\tag{20}
```

因此不同截面的收益取决于从 $`X`$ 能多准确地认出 $`J`$。此处不要求各层在原真空中独立。只保留 $`I\ge0`$ 也已经给出单截面版本。

### 6.2 不用星矩阵辨认截面

先证 $`K+V_j\ge c n`$，可取 $`c=1/30`$。删去碰 $`A_j`$ 的面后，$`A_j`$ 完全自由，正基态为其余边的函数 $`\varphi(R)`$。在横向图沿一个方向取不交匹配，每行 $`\lfloor L/2\rfloor`$ 对，总数 $`N\ge3n/7`$。用

```math
\varphi(R)\prod_{e\ \text{匹配}}\frac{1+W_e/3}{\sqrt{1+1/36}}
```

试探恢复全部面的 Hamiltonian，$`W_e`$ 是该横向边对应的一张 $`V_j`$ 面。给定 $`R`$，每对使用两条独立的 $`A`$ 边，$`W_e`$ 的一、三次矩为零，二次矩 $`1/4`$。这些因子逐对平方归一，每对的任一条 $`A`$ 边仍边缘 Haar。因此其他未匹配面期望为零，因其两条 $`A`$ 边分属不同对或有未配的边。对 $`R`$ 求导的交叉项由逐对归一相消。每个因子四条边的梯度平方和为归一化前的 $`4(1-W_e^2)/9`$，故每对新增能量为

```math
\frac{(3/4)(1/9)-(1/2)(1/3)}{1+1/36}=-\frac3{37}.
```

于是删面代价至少 $`3N/37\ge 9n/259\gt cn`$。只在这个变分比较中删面。

在 $`\psi^2`$ 下面，取 $`F=(cn-\lambda-V_j)_+`$。用本征方程对 $`F^2\psi`$ 测试，得到

```math
\int F^3\psi^2
\le\langle F\psi,(K-\lambda)F\psi\rangle
=\frac14\int|\nabla F|^2\psi^2\le 5n .
```

末步 $`n`$ 条法向边各至多碰四面，$`4n`$ 条切向边各碰一面，故 $`(16n+4n)/4=5n`$。若 $`\lambda\le cn/4`$，则

```math
\mathbb P_{\psi^2}(V_j\le cn/2)\le \frac{320}{c^3 n^2}.
\tag{21}
```

另一方面，在 $`p_j`$ 下，即使给定 $`R`$，$`V_j`$ 均值为零、方差为 $`n/2`$。两张不同面的乘积至少有一条只出现一次的 Haar 边。所有 $`V_k`$，$`k\ne j`$，在 $`p_j`$ 下保持 $`\psi^2`$ 的边缘律，因为它们都不碰 $`A_j`$。据此用最小 $`V_k`$ 的位置估计 $`J`$，错误率至多

```math
\epsilon_L=\min\left(1,\ \frac{2}{c^2 n}+\frac{320(L-1)}{c^3 n^2}\right).
```

若 $`\lambda\le1`$ 且 $`cn/4\lt 1`$，右端已经等于一。故此估计对 $`\lambda\le1`$ 均可用。给定 $`X`$ 后先告知猜测是否错误，再在错误时告知剩下的至多 $`L-1`$ 个位置之一。由条件熵链式法则，

```math
I(J;X)\ge I_L,\qquad
I_L=
\begin{cases}
\log L-h_2(\epsilon_L)-\epsilon_L\log(L-1),&\epsilon_L\le1/2,\\ 0,&\epsilon_L\gt 1/2,
\end{cases}
\tag{22}
```

其中 $`h_2(x)=-x\log x-(1-x)\log(1-x)`$，全篇使用自然对数。$`\epsilon_L=O(L^{-2})`$，所以 $`I_L=\log L-o(1)`$。

### 6.3 两种可分开采用的磁能输入

**只用本页手算。** 设 $`V_x=\sum_j V_j`$，$`w=\langle V_x\rangle_\psi/(2L^3)`$，于是 $`\bar w=2nw`$。$`\Delta V_x=-12V_x`$。每条法向边在 $`V_x`$ 中出现四次，每条切向边两次，对每条边的梯度和用 Cauchy，则

```math
\langle|\nabla V_x|^2\rangle_\psi\le12\sum_{p\parallel xy,xz}\langle 1-W_p^2\rangle_\psi
\le24L^3(1-w^2).
```

第一项的求和只取含法向的 $`2L^3`$ 张面，系数 $`12=4+4+2+2`$。常数试探态给 $`E_0\le0`$，所以 $`\langle h\rangle_\psi\le(2w+1)L^3+\lambda`$，其中 $`h=-\Delta/4`$。用 $`12\langle V_x\rangle_\psi=2\int\psi\,\nabla\psi\cdot\nabla V_x`$，得

```math
\tfrac32 w^2\le(2w+1+\lambda/L^3)(1-w^2).
```

在 $`\lambda\le1`$ 时 $`w\ge4/5`$ 不可能，因右侧从 $`4/5`$ 起递减且已严格小于左侧。于是 (20) 给出

```math
T_*\lambda e^{2T_*\lambda}
\ \ge\ \exp\left(I_L-\frac{48\pi}{55}n\right).
\tag{23}
```

**采用已有定向星证书。** 项目 [membrane/STAR.md](../membrane/STAR.md) 给出把含法向面的系数提到 $`7/4`$ 后的能量下界 $`-3L^3(0.31276)`$，原模型压力下界 $`-E_0/(3L^3)\ge0.08185266`$。有理矩阵的单独复算见[星证书](../membrane/STAR.md)。将 $`\psi`$ 代入增耦合算子，得

```math
\tfrac32 L^3 w\le3L^3(0.31276-0.08185266)+\lambda .
```

所以 $`\bar w\le0.92362936 n+4\lambda/(3L)`$。代入 (20) 得

```math
\boxed{\quad
T_*\lambda\,
\exp\!\left[T_*\left(2+\frac4{3L}\right)\lambda\right]
\ge \exp\!\left(I_L-0.92362936\,T_* n\right).
\quad}
\tag{24}
```

(23)、(24) 在 $`\lambda\gt 1`$ 时也自动成立，因为 $`I_L\le\log L`$，右侧均小于一。有限体积可直接取左侧单调函数的反函数。具体地，若右侧为 $`y`$，左侧为 $`T_*\lambda e^{dT_*\lambda}`$，则还可取完全显式的 $`\lambda\ge y e^{-dy}/T_*`$，按 $`T_*\lambda\ge y`$ 与否分开即知。两式的 $`y`$ 都趋零，因而有开头的渐近式。采用同一定向星输入时，先前 [membrane/FRAME.md](../membrane/FRAME.md) 的面积系数为 $`3.17145`$。

## 7. 真实条件律仍需控制什么

沿 $`x`$ 取 $`M=\lfloor L/2\rfloor`$ 个不交双层块，例如分别从 $`0,2,\dots,2M-2`$ 开始。相邻块可共用一个已固定的外部切向平面，没有一张面同时碰到两块的动态边。若 $`L`$ 为奇数，余下单独的一层也归外部。给定块外全部路径 $`Y`$，由 (1) 和第 1 节的端点消去，块间条件独立。物理单通量观测对每块都奇。于是对任意两个单时刻物理单通量符号函数，

```math
\left|\mathbb E_\Omega[s_0(U(0))s_T(U(T))]\right|
\le\mathbb E_\Omega\prod_{j=1}^M\rho_j(Y;0,T)
\le\mathbb E_\Omega\rho_1(Y;0,T)^M .
\tag{25}
```

第一步在每个给定 $`Y`$ 上取奇空间张量积的算子范数，第二步用 Hölder 与平移，块的条件核只依赖它两侧的外部切向路径。对一般归一函数，第一步还要乘两端条件二次范数，符号函数的这两项恰等于一。若使用对 $`Y`$ 一致的 (7)，则一般归一函数也可在最后对这两个范数用 Cauchy。取两端观测都为单通量最低态除以正真空，立即得到

```math
e^{-15\lambda}\le\tanh(2.3n)^M,\qquad
\lambda\ge \frac{2M}{15}e^{-4.6n}.
```

这是从时变双层直接拼出的界，弱于第 6 节。

因此固定 $`T`$ 下，若真实外场中有一致正概率使 $`\rho_1\le1-b/L`$，仍能让 (25) 与一保持固定间距。式 (7)、(8) 都未达到该尺度。静态热平均给出更好的原格下界，原因是 (13) 收回了部分电能，(20) 又利用了截面标签。但是在 (14) 中，热平均独立抹去每张含 $`A`$ 的面的期望，代价仍按面积相加。仅从中间规范自由和该热平均，尚未排除 $`P_i`$ 的集体奇慢模。中性去真空谱底在这里仍待控制。
