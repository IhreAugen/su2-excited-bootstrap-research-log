# 中性低谱对大块近中心磁面的回避

[索引](README.md) · [角度与计数常数](screen.py) · [独立枚举](entropy.py)

本文在原均匀三维周期格上证明一条长时间估计，并把它用于中性扇区的有限读数检验。

[揭示法的反例](../reveal/RARE.md)用到两侧切向链路接近恒等的方形区域。一个大格上有很多机会出现这样的局部环境，取所有分量里最强的预测力会受它支配。[截断方法](../reveal/TAIL.md)允许处理有界信号，但对中性低能态，事先没有体积一致的振幅控制。

**在对数时间窗内，即使允许端点信号任意集中，出现面积至少为 $`A\log L`$ 的近中心磁面区域的历史，对传递算子的贡献也能压到 $`L`$ 的任意指定负幂。** 这里 $`A`$ 随所需幂次选择。区域的位置、取向、平面内形状和出现时刻都可以依路径选择。所用的两个具体阈值见第 1 节。证明先控制携带信号平方权重的构型分布，再证明支撑在异常构型上的函数有高动能，最后比较整段路径上的传递。第 4 节给出中性谱底的变分比较，第 6 节给出仅含中性信息的检验。剩余路径上的集体相关仍待控制。

## 1. 原模型和要筛掉的历史

取 $`L\ge6`$，空间为三维周期立方格，$`r=1`$，每条链路为单位三球上的四元数。记

```math
G=-\tfrac14\sum_e\Delta_e-\sum_p W_p,\qquad
W_p=\tfrac12\operatorname{Tr}U_p,\qquad
D=\Omega^{-1}(G-E_0)\Omega.
```

$`\Omega\gt 0`$ 为归一化真空，$`\mu=\Omega^2dU`$，$`P_t=e^{-tD}`$，$`\mathbb P`$ 为对应的平稳双边虚时间律。以下内积和范数用 $`\mu`$。记

```math
\mathcal E(f)=\langle f,Df\rangle
=\tfrac14\int\sum_e|\nabla_e f|^2d\mu .
```

中性空间取无外荷且在三个中心截面翻转下都不变的函数。去掉常数后 $`D`$ 在此空间的谱底记为 $`\delta_L`$。全文保留连续时间和全部表示，变分与相关检验可取实函数。

一张基本面到最近中心元的球面距离是 $`d_p=\arccos|W_p|`$。取

```math
\phi(d)=\min(1,(2-10d)_+).
```

给定整数 $`1\le m\le L^2`$，在三个取向、全部坐标平面上取下列两种面集。每个集合自身都在一张平面内。

* $`R`$ 是至少 $`m`$ 张面的矩形，允许周期绕回、整行、整列或整个平面。
* $`C`$ 是至少 $`m`$ 张面组成的连通集，以共边为邻，允许有洞。

定义单时刻函数

```math
F_m=\max\left\{
\max_R\left(\frac1{|R|}\sum_{p\in R}|W_p|-\frac{81}{100}\right),
\ \max_C\left(\frac1{|C|}\sum_{p\in C}\phi(d_p)-\frac{63}{64}\right)
\right\}.
\tag{1}
```

它在每个顶点的规范转动及中心翻转下不变。令 $`b=1/128`$，保留事件为

```math
\mathcal G_{m,t}=\{ F_m(U(s))\le b\ \text{对每个 }0\le s\le t\}.
```

例如，某一时刻有矩形的 $`|W|`$ 平均至少为 $`0.82`$，或存在连通集上每张面都满足 $`d_p\le1/10`$，均被排除。允许正负中心混杂。

**定理。** 存在与体积无关的常数 $`A_0,a,c,C_0\gt 0`$。若 $`A_0\log L\le m\le L^2`$，则对任意 $`t\gt 0`$ 和任意两端 $`L^2(\mu)`$ 信号，

```math
\mathbb E\left[|f(U(0))g(U(t))|\,
             \mathbf1_{\mathcal G_{m,t}^{\,c}}\right]
\le \left[C_0(1+t)e^{-cm}+2e^{-a m t}\right]\|f\|_2\|g\|_2 .
\tag{2}
```

相应的低谱估计为

```math
\big\|\mathbf1_{\{F_m\ge b/2\}}\,\mathbf1_{[0,a m]}(D)\big\|_{2\to2}
\le C_0e^{-cm}.
\tag{3}
```

这两式在整个 $`L^2(\mu)`$ 上成立。特别地，(3) 对低谱子空间的任意线性组合一致，不需要把能级数乘到右端。以下常数可逐行放宽，$`\log`$ 均为自然对数。

## 2. 单边条件律给出的两个概率界

固定一条边 $`e`$ 以外的全部当前构型，$`q(x)`$ 为 $`x=U_e(0)`$ 对概率 Haar 的条件密度。先证

```math
\nabla^2\log q\ \ge -6\,g_{S^3}.
\tag{4}
```

取单位虚四元数 $`u`$，只在这条边作路径换元 $`x(s)\mapsto\exp(\pm z h(s)u)x(s)`$，其中 $`h`$ 紧支撑、$`h(0)=1`$。沿用[路径分部积分的换元](../neutral/SCORE.md)，在支撑外取有限时间端点，两端真空因子保持不动。自由运动右对数微分每个分量的二次变差为 $`ds/2`$。转动使噪声正交变换再平移 $`\pm z h' u\,ds`$，两个推前密度的对数各有一项 $`\pm2z\int h'u\cdot dB`$ 和一项 $`-z^2\int(h')^2`$。

磁权在推前密度中按逆变换取值。含 $`e`$ 的四张面各是该四元数的单位线性函数，正负转角对应的半和为 $`\cos(zh)W_p`$。由 $`1-\cos(zh)\le z^2 h^2/2`$，若 $`R_\pm`$ 是相对原路径律的两个推前密度，则逐路径有

```math
\sqrt{R_+R_-}\ \ge
\exp\!\left[-\frac{z^2}{2}
  \left(2\int(h')^2+4\int h^2\right)\right].
```

给定整个当前行后用 Cauchy–Schwarz。两个推前密度的条件均值分别等于 $`q(\exp(\mp zu)x)/q(x)`$，因为别的边没有移动且左乘保 Haar。用紧支撑函数在 $`H^1(\mathbb R)`$ 中逼近 $`h(s)=e^{-|s|}`$，两个积分都趋于 1。故

```math
\sqrt{q(\exp(zu)x)\,q(\exp(-zu)x)}\ge q(x)e^{-3z^2}.
```

有限格真空光滑严格正。沿大圆取二阶差商即得 (4)。从最大点沿最短测地线积分还给出 $`\max q/\min q\le K=e^{3\pi^2}`$。将 Haar 方差与梯度各比较一次，用单位三球 $`-\Delta`$ 的第一正特征值 3，得到

```math
\int\operatorname{Var}(f\mid U_{\ne e})\,d\mu
\le \frac K3\int|\nabla_e f|^2d\mu .
\tag{5}
```

仅凭 $`K`$ 会得到很小的球帽尺度。为保留有用的阈值，固定含 $`e`$ 的面 $`p`$，给定其余链路后 $`W_p=x\cdot v`$，$`|v|=1`$。以 $`v,-v`$ 为极点，令 $`w(r)`$ 为两个方向半径 $`r`$ 处 $`q`$ 的角平均之和，$`0\le r\le\pi/2`$。沿每条射线 $`\log q+3r^2`$ 凸，故 $`w(r)e^{3r^2}`$ 对数凸。这里对正函数求平均保对数凸性可直接用 Hölder。角平均在零点的一阶导数为零，所以 $`w(r)e^{3r^2}`$ 非减。

$`d_p`$ 的条件密度正比于 $`\sin^2 r\,w(r)`$。与密度正比于 $`\sin^2 r\,e^{-3r^2}`$ 的参考分布相比，两密度之比非减。对任意递减函数，真条件期望至多为参考期望，这也可将递增与递减函数的协方差写成两份独立取值之差的乘积来验证。于是

```math
\boxed{\quad
\mathbb E(|W_p|\mid U_{\ne e})\le\frac45,\qquad
\mathbb P(d_p\le1/5\mid U_{\ne e})\le\frac1{24}.\quad}
\tag{6}
```

为核对常数，写 $`J,M`$ 为在 $`[0,\pi/2]`$ 上积分 $`\sin^2 r\,e^{-3r^2}`$ 及再乘以 $`\cos r`$ 的结果。延至 $`[0,\infty)`$ 后由高斯余弦积分得

```math
J_\infty=\frac{\sqrt\pi}{4\sqrt3}(1-e^{-1/3}),\qquad
M_\infty=\frac{\sqrt\pi}{8\sqrt3}(e^{-1/12}-e^{-3/4}).
```

两项截尾误差都不超过 $`e^{-3\pi^2/4}/(3\pi)\lt 1/6000`$。交错级数给 $`1-e^{-1/3}\gt 0.283`$、$`e^{-1/12}\lt 0.9202`$、$`e^{-3/4}\gt 0.472`$，因此 $`J_\infty\gt 0.07`$ 且 $`M_\infty/J_\infty\lt 0.792`$。代入得 $`M/J\lt 4/5`$，而球帽概率至多 $`(1/5)^3/(3J)\lt 1/24`$。

## 3. 如何给稀有事件加上任意信号的平方权重

### 3.1 顺序检测的熵估计

在一个基准概率律 $`\mathbb Q`$ 下依次读 $`N`$ 个二元量 $`B_i`$。每一步有信息 $`\mathcal F_i`$，包含此前全部读数，满足 $`\mathbb Q(B_i=1\mid\mathcal F_i)\le p`$，其中 $`0\lt p\lt 1`$。$`\mathcal F_i`$ 之间不必嵌套。允许另外加入独立的辅助随机数。

取实信号 $`f`$，$`r_f=\mathbb E_{\mathbb Q} f^2\gt 0`$，令 $`d\nu=f^2d\mathbb Q/r_f`$。对于任意按坐标递增的事件 $`A`$，设独立 Bernoulli$`(p)`$ 乘积律 $`\pi_p`$ 给出 $`\pi_p(A)\le e^{-s}`$，$`s\gt 0`$。则

```math
\mathbb E_{\mathbb Q}[f^2\mathbf1_A]
\le\frac{2}{s}\left(
\frac{\sum_i\mathbb E_{\mathbb Q}\operatorname{Var}_{\mathbb Q}(f\mid\mathcal F_i)}
     {p(1-p)}
+e^{-s/2}r_f\right).
\tag{7}
```

**证明。** 写 $`\mathrm{kl}(x,p)`$ 为 Bernoulli$`(x)`$ 对 Bernoulli$`(p)`$ 的相对熵，$`\psi_p(x)=\mathrm{kl}(\max(x,p),p)`$ 为凸函数。记

```math
a_i=\nu(B_i=1\mid B_1,\ldots,B_{i-1}),\qquad
b_i=\nu(B_i=1\mid\mathcal F_i).
```

在 $`\nu`$ 下顺次生成 $`B_i`$，若 $`a_i\lt p`$ 且 $`B_i=0`$，用新随机数以概率 $`(p-a_i)/(1-a_i)`$ 把输出改成 1，其余保持。记输出为 $`Z_i`$。给定原有过去读数和过去额外随机数，$`Z_i`$ 的成功率是 $`\max(p,a_i)`$。故 $`Z\ge B`$，相对熵链式法则和两次条件 Jensen 给

```math
\mathrm{KL}(\mathcal L_\nu(Z)\Vert\pi_p)
\le\sum_i\mathbb E_\nu\psi_p(a_i)
\le\sum_i\mathbb E_\nu\psi_p(b_i).
```

固定 $`\mathcal F_i`$，写 $`r_i=\mathbb E_{\mathbb Q}[f^2\mid\mathcal F_i]`$。条件律倾斜前后的总变差平方，由对 $`|f|-\sqrt{r_i}`$ 和 $`|f|+\sqrt{r_i}`$ 用 Cauchy–Schwarz，至多为

```math
1-\frac{\mathbb E_{\mathbb Q}[|f|\mid\mathcal F_i]^2}{r_i}
\le\frac{\operatorname{Var}_{\mathbb Q}(f\mid\mathcal F_i)}{r_i}.
```

$`r_i=0`$ 的部分在 $`\nu`$ 下为零。由基准条件概率至多 $`p`$，$`(b_i-p)_+`$ 不超过该总变差。再用 $`\log u\le u-1`$ 得 $`\psi_p(b_i)\le(b_i-p)_+^2/[p(1-p)]`$。对 $`\nu`$ 积分恰好消去 $`r_i`$。最后用 $`A`$ 递增和相对熵变分式，

```math
\tfrac s2\nu(B\in A)
\le\tfrac s2\nu(Z\in A)
\le\mathrm{KL}(\mathcal L_\nu(Z)\Vert\pi_p)
+\log(1+(e^{s/2}-1)\pi_p(A)).
```

末项至多 $`e^{-s/2}`$。乘以 $`2r_f/s`$ 即证 (7)。

这个步骤允许在独立律下对所有位置和形状求并。方差项按读数计费，同一面出现在许多候选区域中也只须读一次。

### 3.2 立方格的读面顺序

每次只看一个取向的所有平面。每个二维周期面格留一张根面，选一棵以它为根的共边邻接生成树。按先子后父的顺序读其余面。面 $`p_i`$ 的检测边 $`e_i`$ 取它与父面的公共边。该边在同一取向只属于这两张面，父面还没有读，所以固定 $`e_i`$ 以外全部当前链路不会漏掉过去读数。不同面使用的检测边互异。

对矩形取 $`B_i=\mathbf1_{\{\xi_i\le |W_{p_i}|\}}`$，$`\xi_i`$ 为独立均匀数。$`\mathcal F_i`$ 固定 $`e_i`$ 以外所有链路和 $`\xi_i`$ 以外所有随机数。对连通集取 $`B_i=\mathbf1_{\{d_{p_i}\le1/5\}}`$，不需要辅助数。由 (6) 可分别用 $`p=4/5,1/24`$。取 $`\mathbb Q`$ 为 $`\mu`$ 加上所需随机数，$`f`$ 只看当前构型。由 (5)，

```math
\sum_i\mathbb E_{\mathbb Q}\operatorname{Var}_{\mathbb Q}(f\mid\mathcal F_i)
\le \tfrac{4K}{3}\mathcal E(f).
\tag{8}
```

### 3.3 从面积尾界到局部动能下界

**矩形。** 设一个 $`k`$ 面矩形的 $`|W|`$ 平均至少 $`81/100`$。漏去至多一张根面，其成功数除以 $`k`$ 的条件期望仍至少 $`0.81-1/k`$。若 $`k\ge400`$，该比值至少为 $`u=161/200`$ 的条件概率不小于 $`1/400`$，只需用比值至多为 1。若有多个合格矩形，先按构型选第一个，再生成辅助数。于是原事件的 $`f^2`$ 加权质量至多为相应成功数并事件的 400 倍。

在独立律下，每个取向有至多 $`L^5`$ 个矩形。即使将漏掉的根面也补成独立检测，指数 Markov 不等式给并事件概率至多 $`L^5e^{-m\,\mathrm{kl}(u,4/5)}`$，其中 $`\mathrm{kl}(u,4/5)\gt 0`$。

**连通集。** 若大小为 $`k`$ 的连通集的 $`\phi`$ 平均至少 $`v=63/64`$，已读取的成功数至少 $`vk-1`$。独立律下对每个集合用 $`\lambda=\log[v(1-p)/(p(1-v))]`$ 作指数 Markov 估计，概率至多 $`e^\lambda e^{-k\,\mathrm{kl}(v,p)}`$。以某张面为起点，按一棵确定的生成树作深度优先往返，$`2(k-1)`$ 步各有四个方向，所以每个取向至多有 $`L^3 16^{k-1}`$ 个集合。此处用 $`p=1/24`$，并且

```math
\mathrm{kl}(v,p)-\log16
=\log(3/2)-H(1/64)-\tfrac1{64}\log23
\gt  \tfrac18 ,
```

其中二元熵 $`H(x)\le x(1+\log(1/x))`$。因此可对 $`k\ge m`$ 求和。

选择足够大的固定 $`A_0`$，使 $`m\ge A_0\log L`$ 蕴含 $`m\ge400`$ 且上述两种独立律尾界均至多 $`e^{-c_1m}`$。对各取向各用两次 (7)，结合 (8) 得到

```math
\boxed{\qquad
\int_{\{F_m\ge0\}} f^2d\mu
\le C_1 e^{-c_2m}\|f\|_2^2+\frac{C_1}{m}\mathcal E(f).
\qquad}
\tag{9}
```

先对光滑实函数证明，按实虚部分和形式域稠密性延拓。增大 $`A_0`$ 后第一项的系数至多 $`1/2`$。因而对任何只支撑在 $`\{F_m\ge0\}`$ 上的形式域函数 $`h`$ 都有

```math
\mathcal E(h)\ge \kappa m\|h\|_2^2,\qquad \kappa=(2C_1)^{-1}.
\tag{10}
```

(9) 区分了两种损失。异常区域本身的概率指数小，但任意函数都可能放大它。只有承担这次放大所需的动能后，才能把一般信号代入。下一步利用 (10) 把低谱上的第二项也压成指数小量。

## 4. 整个低谱子空间的指数压低

对一张面的任一边，$`|W_p|`$ 和 $`d_p`$ 都是 1-Lipschitz。后一条由到两极点的距离取最小值得到。每个取向内一条边至多被两张面使用。对 $`k`$ 面平均，按边用 Cauchy–Schwarz，梯度平方至多 $`2\cdot4\cdot10^2/k`$。有限个函数取最大仍保 Lipschitz 常数，故

```math
|\nabla F_m|\le B/\sqrt m\quad\text{几乎处处},\qquad B=\sqrt{800}.
\tag{11}
```

取 $`a=\kappa/4`$，$`\Pi=\mathbf1_{[0,a m]}(D)`$，并定义

```math
H(u)=\sup_{f\in\operatorname{Ran}\Pi,\ \|f\|_2=1}
\int_{\{F_m\ge u\}} |f|^2 d\mu .
```

对 $`u\ge0`$ 和 $`\ell\gt 0`$，用 $`\eta=\min(1,(F_m-u)_+/\ell)`$。由形式的乘积法则，

```math
\mathcal E(\eta f)=\operatorname{Re}\langle D f,\eta^2 f\rangle
+\tfrac14\int |\nabla\eta|^2 |f|^2 d\mu .
\tag{12}
```

第一项绝对值至多 $`a m H(u)`$，因为 $`Df`$ 也在同一个谱子空间内且 $`\|Df\|_2\le a m`$，两个因子都可限制到 $`\{F_m\ge u\}`$。将 (10) 用于 $`\eta f`$，再用 (11)，对 $`f`$ 取上确界得

```math
H(u+\ell)\le
\left(\frac a\kappa+\frac{B^2}{4\kappa m^2\ell^2}\right)H(u).
```

固定 $`d\ge B/\sqrt\kappa`$，取 $`\ell=d/m`$。每一步系数至多 $`1/2`$。由 $`H(0)\le1`$ 迭代可知对任一固定 $`u\gt 0`$，

```math
H(u)\le 2^{-\lfloor um/d\rfloor}.
\tag{13}
```

取 $`u=b/2`$ 即证 (3)。还需要梯度的相同局部结论。在 (12) 取 $`u=\ell=b/4`$，则在 $`\{F_m\ge b/2\}`$ 上 $`\eta=1`$，结合 (13) 得

```math
\|\mathbf1_{\{F_m\ge b/2\}}\nabla f\|_2
\le C\sqrt m\,e^{-c m}\|f\|_2
\quad (f\in\operatorname{Ran}\Pi).
\tag{14}
```

这里的 $`c`$ 可比 (13) 小。这个论证只用到了异常构型上的局部动能下界，低谱投影的截止值随 $`m`$ 上升，无需假定中性隙。

### 4.1 直接限制中性变分空间

记 $`\delta_L^{\rm keep}(m)`$ 为原 $`D`$ 的 Rayleigh 商在以下函数上的下确界。函数在中性形式域中、非零、满足 $`\int f\,d\mu=0`$，并且在 $`\{F_m\gt b\}`$ 上几乎处处为零。对充分大的 $`m\ge A_0\log L`$，

```math
0\le\delta_L^{\rm keep}(m)-\delta_L\le Ce^{-cm}.
\tag{14a}
```

先用中心化的 $`W_p`$ 作试探。它的动能为 $`1-\mathbb E W_p^2\le1`$。仅由 $`q\ge1/K`$ 和 Haar 下单个四元数分量的方差 $`1/4`$ 即有 $`\delta_L\le4K`$。还可直接用[单面剩余方差](../neutral/README.md)式 (1) 和全方差公式，得 $`\delta_L\le 1/0.11086518\lt9.021`$。两种证法都给出充分大 $`m`$ 时 $`\delta_L\le am`$。

取 $`\chi`$ 在 $`F_m\le b/2`$ 时为 1，在 $`F_m\ge b`$ 时为 0，中间线性。在常数与任一中性第一激发的真空比值张成的二维空间中，选单位向量 $`w`$ 使 $`\int\chi w\,d\mu=0`$。这是一个线性条件。由 (3)，$`\|\chi w\|_2^2\ge1-Ce^{-cm}`$，且 $`\chi w`$ 保持中性。用 (12) 和 $`\|Dw\|_2\le\delta_L`$ 得

```math
\mathcal E(\chi w)\le\delta_L+\frac C m e^{-cm}.
```

除以范数平方并用 $`\delta_L\le9.021`$ 得上界，下界由变分空间包含关系给出。直接在截断后减常数会在删去的区域重新产生支撑，上述二维选取保留了零边界条件。

## 5. 整段历史里曾经出现异常区域的贡献

用有限的 $`N\gt 0`$ 引入路径权重

```math
K_t^{(N)}=\exp[-t(D+N\mathbf1_{\{F_m\gt b\}})] .
```

Feynman–Kac 公式把它写成原过程上乘以 $`\exp[-N\int_0^t\mathbf1_{\{F_m(U(s))\gt b\}}\,ds]`$ 的传递。以下估计对 $`N`$ 一致。由于路径及 $`F_m`$ 连续，一旦严格超过 $`b`$，在 $`[0,t]`$ 中就会占有正时间。因此令 $`N\to\infty`$ 恰好留下 $`\mathcal G_{m,t}`$。这个辅助参数只用来取出原律中的事件。

### 5.1 低谱输入

简写 $`K_t=K_t^{(N)}`$，沿用第 4.1 节的 $`\chi`$。对 $`\|f\|_2,\|g\|_2\le1`$，固定 $`t\gt 0`$，令

```math
v_s=K_{t-s}g,\qquad w_s=P_s\Pi f .
```

对 $`0\lt s\lt t`$ 求导。由于 $`\chi`$ 使附加势项为零，用闭形式的乘积法则得到，以下为实函数写法，

```math
\begin{aligned}
\frac{d}{ds}\langle v_s,\chi w_s\rangle
&=\mathcal E(v_s,\chi w_s)-\mathcal E(\chi v_s,w_s)\\ &=\tfrac14\int\nabla\chi\cdot
       (w_s\nabla v_s-v_s\nabla w_s)\,d\mu .
\end{aligned}
\tag{15}
```

$`w_s`$ 始终在低谱子空间内，故在 $`\nabla\chi`$ 的支撑上可以用 (3)、(14)。由 (11) 有 $`\|\nabla\chi\|_\infty\le 2B/(b\sqrt m)`$。另一方面 $`\|v_s\|_2\le1`$，且附加势非负，谱定理给出

```math
\|\nabla v_s\|_2^2
\le4\sup_{x\ge0}x e^{-2(t-s)x}
\le\frac{2}{t-s}.
```

(15) 的绝对值至多 $`Ce^{-cm}(1+[m(t-s)]^{-1/2})`$。端点可积，积分后用 (3) 去掉两端乘在低谱信号上的 $`\chi`$，得

```math
\|(K_t-P_t)\Pi\|_{2\to2}
\le C(1+t)e^{-cm}.
\tag{16}
```

### 5.2 任意高能输入

令 $`Q=1-\Pi`$，$`y_s=K_s Qf`$，$`\|f\|_2\le1`$。由自伴性和 (16)，

```math
\|\Pi y_s\|_2\le\|Q(K_s-P_s)\Pi\|
\le C(1+s)e^{-cm}.
```

注意 $`K_s`$ 本身可以把高谱信号送入低谱。保留这项后，有

```math
\frac{d}{ds}\|y_s\|_2^2
\le -2\mathcal E(y_s)
\le -2am\left(\|y_s\|_2^2-C^2(1+s)^2e^{-2cm}\right).
```

乘以 $`e^{2ams}`$ 积分，取平方根得 $`\|K_tQ\|\le e^{-amt}+C(1+t)e^{-cm}`$。再用 $`\|P_tQ\|\le e^{-amt}`$ 和 (16)，得到

```math
\|P_t-K_t\|_{2\to2}\le C_0(1+t)e^{-cm}+2e^{-amt}.
\tag{17}
```

对非负端点 $`|f|,|g|`$ 应用 (17) 并令 $`N\to\infty`$，由单调收敛得到 (2)。证明同时覆盖无界的平方可积端点，也没有在虚时间上抽样。短时间 $`t\downarrow0`$ 时第二项保留下来是必要的，端点可以直接选在异常区域内。

## 6. 只检验平凡中心字符的有限读数

先看完整单时刻端点。对中性、中心化、单位范数的 $`f`$ 取

```math
\rho^0_{m,t}=\sup_f
\mathbb E[f(U(0)) f(U(t))\mathbf1_{\mathcal G_{m,t}}],\qquad
\varepsilon_{m,t}=C_0(1+t)e^{-cm}+2e^{-amt}.
```

由 (2) 和谱定理，$`|\rho^0_{m,t}-e^{-t\delta_L}|\le\varepsilon_{m,t}`$。这里没有对保留事件重新归一化。

### 6.1 两个观测窗和中间区间

现在取[有限读数判据](../reveal/WINDOW.md)第 1 至 4 节的任一合格网格和读数。具体地，可见边的补集在共面图上的每个分量至多含固定数目 $`b_0`$ 的边。在 $`[0,R]`$ 和 $`[3R,4R]`$ 两窗中以该文式 (3) 的时间步、窗长和有限分格记录，第二窗反序。本文只用两条已证性质，$`R/\log L`$ 趋于正常数，以及给定第一窗任意正概率记录 $`Y`$ 后，窗的两个完整端点最大相关至多 $`\gamma=1/(100L)`$。后一条见[记录条件下的桥](../reveal/BRIDGE.md)。

令 $`\mathcal A`$ 为把一整个窗上的函数按所有顶点的恒定规范转动和三个中心翻转作群平均。每个窗内同一群元用于全部时刻，两窗分别平均。对分格读数，先转动群路径再按原规则重新读数。这样得到单个路径窗上的中性函数，即使分格本身不保持规范群也可用。设 $`a_i=\Pr(Y=i)\gt 0`$，$`v_i=\sqrt{a_i}`$，定义

```math
B_i=\mathcal A(\mathbf1_{\{Y=i\}}/\sqrt{a_i}),\qquad
B_i'=\text{第二窗对应的反序函数},\qquad H=I-vv^{\mathsf T}.
```

只在中间区间 $`[R,3R]`$ 上施加保留事件，记为 $`\mathcal G^{\rm mid}`$。令

```math
M^{\rm keep}_{ij}=\mathbb E[B_i B_j'\mathbf1_{\mathcal G^{\rm mid}}],
\qquad
r_L^{\rm keep}=\|H M^{\rm keep}H\| .
\tag{18}
```

$`H`$ 用原真空词频作中心化。插入事件以后，常数向量未必仍是矩阵的本征向量，故用双侧投影。矩阵的指标有限，元素还含中间整段连续历史的事件。

**中性判据。** 记 $`z=e^{-R\delta_L}`$，则

```math
z^2(z-\gamma)_+^2-\varepsilon_{m,2R}
\le r_L^{\rm keep}
\le z^2+\varepsilon_{m,2R}.
\tag{19}
```

取 $`m=\lceil A\log L\rceil`$，常数 $`A`$ 足够大时，误差可小于任意预先指定的 $`L^{-s}`$，$`s\gt 0`$，对充分大体积成立。于是

```math
\inf_{L\ge6}\delta_L\gt 0
\quad\Longleftrightarrow\quad
\text{存在 }\alpha\gt 0\text{，使充分大 }L\text{ 有 }r_L^{\rm keep}\le L^{-\alpha}.
\tag{20}
```

**证明。** 先不插入事件，记对应范数为 $`r_L`$。对任一 $`v^\perp`$ 中的单位系数向量，词函数在群平均前中心化且单位范数。群平均以及再向靠中间的端点投影都是收缩，投影结果为中心化中性函数。由 Markov 性和反射，$`r_L\le z^2`$。对插入事件的差矩阵，两个端点投影保持相同，用 (2) 得 $`|r_L^{\rm keep}-r_L|\le\varepsilon_{m,2R}`$。

取归一中性第一激发的真空比值 $`f`$。记 $`F(Y)=\mathbb E[f(U(0))\mid Y]`$。这给出 $`v^\perp`$ 中范数不超过 1 的系数。用条件桥最大相关再对条件方差作 Cauchy–Schwarz 得

```math
\mathbb E[F f(U(R))]
=z-\mathbb E\operatorname{Cov}(f(U(0)),f(U(R))\mid Y)
\ge z-\gamma .
```

$`f`$ 在群作用下不变，因此 $`F`$ 换成 $`\mathcal A F`$ 后左侧相同。令 $`g(U(R))=\mathbb E[\mathcal A F\mid U(R)]`$，则 $`r_L\ge\langle g,P_{2R}g\rangle\ge z^2(z-\gamma)_+^2`$。这证 (19)。反向读出隙时取 $`z\le\gamma+(r_L^{\rm keep}+\varepsilon_{m,2R})^{1/4}`$，利用 $`R=O(\log L)`$，有限个小格以有限体积正隙补齐。由此得到 (20)。群平均在此使上界也只涉及中性谱。

## 7. 与冻结外场和逐盒揭示的关系

[冻结方形](../reveal/RARE.md)的一个 $`k\times k`$ 横向方块，若一侧切向链路在某时刻都离恒等元至多 $`1/40`$，则同侧至少 $`(k-1)^2`$ 张切向面满足 $`d_p\le1/10`$。这是乘积距离的三角不等式，在规范转动和中心符号改变下仍成立。因此当 $`(k-1)^2\ge m`$ 时，(2) 直接覆盖由这种环境支撑的长时间传递。该推论也允许路径在区间中仅有一瞬满足条件。

固定大小的方块在足够大的体积中会出现很多次。(2) 的全格计数从对数面积开始，不能据此给最大分量预测力一个体积一致的上界。下面给出另一种局部使用方式，把所需面积从 $`A\log L`$ 改为盒子自身的 $`A\log n`$。这一节只用第 2、3 节的局部论证，可独立于第 4 至 6 节阅读。

### 7.1 两份条件历史下的角度界

固定任意隐藏边集 $`I`$，给定其余边的双向历史 $`Y`$，独立抽两份隐藏历史 $`X,X'`$。记联合律为

```math
\widehat{\mathbb P}(dY,dX,dX')
=\mathbb P(dY)\mathbb P_Y(dX)\mathbb P_Y(dX'),\qquad
\Delta f=\frac{f(X(0),Y(0))-f(X'(0),Y(0))}{\sqrt2}.
```

这里 $`\mathbb P_Y`$ 为真实条件律。$`\widehat{\mathbb E}|\Delta f|^2=R_I(f)=\mathbb E\operatorname{Var}(f(U(0))\mid Y)`$。以下确定的读数边 $`e`$ 取自第一份完整构型 $`(X,Y)`$。固定除该链路 $`(-1,1)`$ 段外所有数据，记此信息为 $`\mathcal F_e`$。若 $`e`$ 在 $`Y`$ 中，改变的是两份共用的同一条路径。

若 $`e\in I`$，给定这些数据后第一份的单边律仍是四张面倾斜的自由桥。若 $`e\notin I`$，由联合律分解，先取第一份在固定其余数据后的单边桥，再乘以观测到第二份 $`X'`$ 的条件似然并归一化。该似然本身也含一个依赖 $`e`$ 的分母。具体地，对只在这段上改变了 $`e`$ 的 $`Y,\widetilde Y`$，

```math
\frac{d\mathbb P_{\widetilde Y}}{d\mathbb P_Y}(X')
=
\frac{\exp(\Delta V(X'))}
     {\mathbb E_{\mathbb P_Y}\exp(\Delta V)},\quad
\Delta V(Z)=\sum_{\substack{p\ni e\\p\cap I\ne\varnothing}}
\int_{-1}^{1}\big[W_p(Z,\widetilde Y)-W_p(Z,Y)\big]\,ds .
\tag{21}
```

固定有限时间端点直接相除即得。对无限历史，可先以有界因子倾斜 $`\mathbb P_Y`$，得到新外部下的局部条件桥。整个条件律的唯一性由[给定外部后的正核比较](../erase/README.md)第 2 节保证。因而 (21) 没有随盒子增长的端点误差。

重做第 2 节的正负转动，取 $`h(s)=(1-2|s|)_+`$，支撑在固定桥的内部。令 $`j`$ 是 (21) 所含面数，隐藏边取 $`j=0`$。原四张面以外，分子对数对转角的二阶导绝对值至多 $`j\int h^2`$。分母对数的二阶导是同一二阶导的倾斜均值加一阶导的倾斜方差，故上界为 $`j\int h^2+j^2(\int |h|)^2`$。于是 (4) 的常数可换成

```math
2\int(h')^2+(4+2j)\int h^2+j^2\left(\int |h|\right)^2
=8+\frac{4+2j}{3}+\frac{j^2}{4}\le16 .
\tag{22}
```

条件中点密度相对 Haar 存在，由自由桥和有界倾斜直接得到。若只取可测版本，先对中点密度作右卷积光滑化。左乘正负转动与右乘交换，几何平均不等式由 Cauchy–Schwarz 保留，故可先对光滑密度证明以下概率和密度比界，再取近似恒等极限。

把第 2 节的参考密度改成 $`\sin^2 r\,e^{-8r^2}`$。其在 $`[0,\pi/2]`$ 的积分至少为

```math
\frac{\sqrt\pi}{4\sqrt8}(1-e^{-1/8})-\frac{e^{-2\pi^2}}{8\pi}\gt \frac1{64}.
```

故条件角度小于等于 $`1/8`$ 的概率至多 $`64(1/8)^3/3=1/24`$。条件密度最大最小比至多 $`e^{8\pi^2}`$。用 (5) 的证明，注意共享边上两个梯度都要保留，两份边缘律相同，得到

```math
\widehat{\mathbb P}(d_p\le1/8\mid\mathcal F_e)\le1/24,\qquad
\widehat{\mathbb E}\operatorname{Var}(\Delta f\mid\mathcal F_e)
\le \tfrac83e^{8\pi^2}\mathcal E_e(f),
\quad
\mathcal E_e(f)=\tfrac14\mathbb E_\mu|\nabla_e f|^2.
\tag{23}
```

第一式对第一份构型里任一含 $`e`$ 的面成立。若分子保留第二份磁面而漏掉 (21) 的分母，(22) 中会少掉方差项。

### 7.2 随盒子大小变化的异常面积

取[三维分盒](../reveal/PLANES.md)的几何。根盒是全格顶点，长边为 $`n`$ 的盒 $`Q`$ 拥有至少一个端点在其中的边集 $`I_Q`$。只在 $`n\ge M\ge12`$ 时沿最长轴切开。完整周期删去两层 $`j,j+\lfloor n/2\rfloor`$，$`0\le j\lt \lfloor n/2\rfloor`$。开轴删去一层 $`\lceil n/3\rceil\le j\le n-1-\lceil n/3\rceil`$。候选数 $`k_Q\ge n/6`$，平局按固定次序。记被删顶点为 $`S_{Q,j}`$，子盒为 $`Q_j^\pm`$，揭示的全部路径为边集

```math
J_j=I_Q\setminus(I_{Q_j^-}\cup I_{Q_j^+})
```

上的路径。两子盒各保留通向删层的法向边，没有磁面同时碰到两子盒所拥有的边。给定原外部 $`Y`$ 及 $`J_j`$ 历史后，子盒的条件路径律因而是乘积，依据与 (21) 相同。

取固定整数宽度 $`w\ge2`$。把候选切口上的切向面及盒子各开边界相邻一层的切向面作为检测区域，切向坐标只在盒子的投影范围内选取。用到的面数为 $`O_w(n^2)`$。也允许任何满足以下条件的确定检测区域。面数为 $`O_w(n^2)`$，每条使用的边 $`e`$ 都有一个 $`v\in Q`$ 满足

```math
\operatorname{dist}(e,v)\le w,\qquad
\operatorname{dist}(v,S_{Q,j})\le w
\quad\text{或}\quad
\operatorname{dist}(v,Q^c)\le w .
\tag{24}
```

距离在原周期格上取图距离，边到点取较近端点。记符合第一项且符合后两项之一的边集为 $`\Gamma_{Q,j}`$。

令 $`m_n=\lceil A_1\log n\rceil`$。在第一份构型的零时刻，若检测区域含有某一平面内大小至少 $`m_n`$ 的连通集，其中至少 $`63/64`$ 的面有 $`d_p\le1/8`$，记事件为 $`\mathcal B_{Q,j}`$。对第二份做同样检测，二者的并记为 $`\mathcal B_{Q,j}^*`$。任一规定的冻结历史事件只要蕴含这个零时刻条件也可一并丢弃。

重做第 3 节的连通集计数，只读在检测区域内的面，保留各自平面原来的读序。任一连通集缺至多一张根面，起点数从 $`L^3`$ 变成 $`O_w(n^2)`$。用 (23) 和 (7) 并交换两份副本，取足够大固定的 $`A_1`$ 得

```math
\widehat{\mathbb E}
 \left[\mathbf1_{\mathcal B_{Q,j}^*}|\Delta f|^2\right]
\le C e^{-c m_n} R_{I_Q}(f)
   +\frac C{m_n}\sum_{e\in\Gamma_{Q,j}}\mathcal E_e(f).
\tag{25}
```

归一化是该盒的条件方差。如果用全格 $`\|f\|_2^2`$ 代替第一项的 $`R_{I_Q}(f)`$，递推时就会额外乘以盒子数。

### 7.3 可逐盒核验的充分条件

简写 $`R_Q=R_{I_Q}`$。令 $`g_j`$ 为依赖 $`Y`$ 与 $`J_j`$ 完整路径的任意实平方可积读出，$`\Delta g_j`$ 为两份读出的差除以 $`\sqrt2`$，两份使用同一读出规则。以 $`\langle\!\langle\cdot\rangle\!\rangle_Q`$ 表示先对该盒副本律积分，再对候选 $`j`$ 均匀平均。写 $`A_j=\mathbf1_{(\mathcal B_{Q,j}^*)^c}`$。定义

```math
t_Q=\sup_{f,\{g_j\}}
\frac{\big|\langle\!\langle A_j\,\Delta f\,\Delta g_j
                       \rangle\!\rangle_Q\big|^2}
     {R_Q(f)\,\langle\!\langle A_j|\Delta g_j|^2
                       \rangle\!\rangle_Q}.
\tag{26}
```

$`f`$ 跑遍单时刻中性函数，所有候选共享同一个 $`f`$，外部信息只经 $`U(0)`$ 进入 $`f`$。分母为零的项省略，空集取零。由 Cauchy–Schwarz，$`0\le t_Q\le1`$。这是对实际条件律先积分的量。若需缩小读出空间，可对保持外部不动的恒定规范变换及支撑在 $`I_Q`$ 的平坦中心变换作平均。它们在两份内部路径上同步作用，保持条件律、$`A_j`$ 和 $`\Delta f`$，分子不变，分母不增。

对每个给定 $`j`$，在给定 $`Y`$ 后两份路径独立。故最小化两份差的平方误差等于单份的条件方差残差。进一步固定两子盒之一的全部历史，对另一盒的方差用乘积方差不等式求和，得到

```math
\begin{aligned}
\frac1{k_Q}\sum_j(R_{Q_j^-}(f)+R_{Q_j^+}(f))
&\ge\frac1{k_Q}\sum_j
  \mathbb E\operatorname{Var}(f\mid Y,O_{J_j})\\ &=\inf_{\{g_j\}}\langle\!\langle|\Delta f-\Delta g_j|^2
                                      \rangle\!\rangle_Q\\ &\ge \langle\!\langle A_j|\Delta f|^2\rangle\!\rangle_Q-t_Q R_Q(f).
\end{aligned}
```

这里 $`O_{J_j}`$ 为揭示历史。等号可由 $`g_j=\mathbb E[f\mid Y,O_{J_j}]`$ 达到，最后一步先删去异常部分，再用 (26) 配平方。由 (25) 推出

```math
(1-t_Q-Ce^{-cm_n})R_Q(f)
\le \frac1{k_Q}\sum_j
\left(R_{Q_j^-}(f)+R_{Q_j^+}(f)
+\frac C{m_n}\sum_{e\in\Gamma_{Q,j}}\mathcal E_e(f)\right).
\tag{27}
```

同一个原始 $`f`$ 可以沿分割树一直使用，中间无需为某个外部历史重新选择最坏信号。

### 7.4 为什么局部动能项可求和

令 $`N_l=2^l M`$，$`t_l`$ 为所有体积、全部可能确定盒中 $`N_l\le n\lt 2N_l`$ 的 $`t_Q`$ 上确界。

**充分条件。** 若 $`\sum_{l\ge0}t_l\lt \infty`$，则 $`\inf_L\delta_L\gt 0`$。这个条件尚未证明。

事实上，选足够大的 $`l_0`$，在 $`n\lt N_{l_0}`$ 时停止。令 $`s_l=t_l+C e^{-c m_{N_l}}`$，对 $`l\ge l_0`$ 有 $`s_l\lt 1`$ 且和有限。沿任一分割路径每档至多切六次，因为每个轴切两次后已缩至原长的至多 $`4/9`$。故递推 (27) 的全部放大系数乘积至多

```math
P_*=\prod_{l\ge l_0}(1-s_l)^{-6}\lt \infty .
```

在各节点独立均匀选切口，选择与物理路径无关。固定边 $`e`$ 和距其至多 $`w`$ 的点 $`v`$，沿含 $`v`$ 的唯一分支走到 $`v`$ 被删或分支停止。给定既往切口，下一次删层距 $`v`$ 至多 $`w`$ 的概率不超过 $`12(2w+1)/n`$，由候选数下界直接计数。若 $`v`$ 在某个盒子里且距其补集至多 $`w`$，从 $`v`$ 沿最短路径出盒时遇到的第一个外点必由某次祖先切口删掉，因为不同子盒没有相邻点。因此在第 $`l`$ 档出现 (24)，必有某个长度至少 $`N_l`$ 的当前或先前切口距相应 $`v`$ 至多 $`w`$。

沿该分支对第 $`l`$ 档及以上的条件概率求和，得到 $`C_w/N_l`$。每档同一 $`v`$ 最多重复六次，$`e`$ 附近点数只依赖 $`w`$，所以

```math
\mathbb E_{\rm tree}\!
\sum_{Q:\,N_l\le n(Q)\lt 2N_l}
\mathbf1_{\{e\in\Gamma_{Q,j(Q)}\}}\le C_w/N_l .
\tag{28}
```

叶盒至多有 $`b_*=3N_{l_0}(N_{l_0}-1)^2`$ 条拥有边。由[叶盒条件动能比较](../erase/README.md)第 2 节，其 $`R_Q`$ 至多为 $`C_*=\tfrac43 e^{64 b_*/3}`$ 乘以盒内总动能。任意一次分割的叶盒拥有边互不相交。根盒 $`R_Q(f)=\operatorname{Var}_\mu f`$，对 (27) 逐层代入并用 (28) 得

```math
\operatorname{Var}_\mu f
\le P_*\left(C_*+C C_w\sum_{l\ge l_0}
\frac{1}{m_{N_l} N_l}\right)\mathcal E(f).
\tag{29}
```

右侧括号与体积无关。这一步解释了为何允许阈值只按 $`\log n`$ 选取。若忽略切口位置的均匀平均，单独求和 $`1/m_{N_l}`$ 会发散。

## 8. 留下的中性问题

(2) 排除了通过大面积近中心磁面区域在两个远端之间传递显著信号的机制。它不排斥有限面积异常，也没有证明高预测力一定伴随近中心磁面。原反例针对最大分量和冻结层的磁化，其磁化测试本身没有给出三维中性慢模。

还有两项可分别检验的目标。其一是 (18) 中性矩阵的幂衰减，所需尺度和两侧关系由 (19) 固定。其二是 (26) 的逐盒预测系数可求和，(25) 与 (28) 已处理异常外场的方差权重和重复动能。两项都允许在真实路径上保留其余磁能，任一项成立即可给出中性一致正隙。目前还缺少控制一般非线性中性信号在剩余历史上相关性的估计。
