# 固定一次转动，控制其后所有转动

[定理](README.md) · [坐标及角动量](COORDINATES.md) · [局部范数](EXPONENTIAL.md) · [转回全格](TRANSFER.md)

记 $`Z_\lambda`$ 为给定所有角速度的条件配分函数。取一处单元 $`i`$，在时间 $`s`$ 施加单位角脉冲 $`K_i`$。在其后每个时间 $`t\gt s`$，每个单元 $`j`$ 再选一个方向 $`\xi_j(t)`$，左、右速度的模之和至多 $`e^{\tau(t-s)}`$，可逐时逐单元选符号。以下界对所有这样的分段连续方向同时成立。

```math
\left|D_{\xi}D_{i,s}\big(\log Z_\lambda-\log Z_0\big)\right|
\le H .
\tag{1}
```

这里 $`D_{i,s}`$ 是在切口插入 $`\exp(\epsilon K_i)`$ 对 $`\epsilon`$ 取一次导数。角速度为实，固定未变分的轨迹来定义[单元坐标](COORDINATES.md)。两次变分都作为**该固定坐标中的额外算符**来处理。特别地，不对坐标系和原有的归一化因子再微分。

## 1. 角速度作为额外源

沿用[对数方程](EXPONENTIAL.md)中的 $`a,\theta`$。角算符只作用一处，故可把不含该单元的乘法算符从两个指数中相消。写 $`a^{(j)}`$ 为支撑含 $`j`$ 的所有项。它的平方为零。单个角速度的额外右端为

```math
P_j(a)= k_{00}+ k_{10}
  +k_{01}a^{(j)}+(k_{11}-k_{00}I)a^{(j)}
  - a^{(j)} (k_{01} a^{(j)}) .
\tag{2}
```

这是 $`(1-\widehat a^{(j)})k(1+\widehat a^{(j)})\mathbf1`$ 的展开。真空到激发的块放在 $`j`$，收缩块 $`k_{01}`$ 去掉该腿，只作用于偶激发。标量分量恰为 $`k_{00}+k_{01}a_j`$，其中 $`a_j`$ 是仅含一个偶激发的系数。

以下 $`c=9/25,\ g=6/5`$，常数 $`A,M,M',M_1,C,C_1,b`$ 取[局部范数页](EXPONENTIAL.md)的定义，要求该页 (5) 及

```math
0\le\tau\lt c-\lambda C .
```

设第一次脉冲引起的非标量对数变化为 $`u(t)`$，初值为 (2) 的非标量部分。于是

```math
\sum_{\sigma\ne\varnothing}|u_\sigma(s+)|\le
 J=0.35+A+0.4A^2+15\lambda M .
\tag{3}
```

事实上，去掉原角动量 $`K_i a_\sigma`$ 后，用[角块界](COORDINATES.md) (3) 和半径 $`A`$ 得前三项。对无界的原角动量，用对数方程的积分式及[角导数核](COORDINATES.md) (5) 得
$`\sum_{\sigma:\,i\in S_\sigma}\sup_s|K_i a_\sigma(s)|\le15\lambda M`$。
若只看初值的单个偶激发，并减去 $`\lambda=0`$ 时的 $`k_{10}`$，还有更小的界

```math
\sum_x |u_x(s+)-u_x^0(s+)|
\le J_1=A/5+
 \left(15+\frac{1+0.4A}{g}\right)\lambda M_1 .
\tag{4}
```

收缩到另一个单位置时，输入必须恰含两个激发，总代价至多 $`0.4A/2`$。在脉冲所在位置，$`|a_i|\le\lambda M_1/g`$，无界项可用 $`15\lambda M_1`$。二次项若只剩一个位置，左侧系数本身必须是该单位置。

## 2. 第一次响应的加权总量

对某个模式 $`\sigma`$，记 $`n=n_\sigma`$。若沿单元乘积传播有额外右端 $`B_\sigma(t)`$，范数 $`r=|v_\sigma|`$ 满足

```math
\dot r\le-\mathcal D_{S_\sigma}(v_\sigma)/r+|B_\sigma|
\le-cn r+|B_\sigma| .
\tag{5}
```

这里 $`\mathcal D`$ 为[单元耗散](COORDINATES.md)，已经计入度量的时间变化。在 $`r=0`$ 处耗散商取零，不等式几乎处处成立。

脉冲后 $`u`$ 的右端为 $`\lambda F'(a)u`$ 的非标量部分。以 $`N(u)=\sum_\sigma n_\sigma|u_\sigma|`$ 记总量。由[一阶导数](EXPONENTIAL.md) (6) 及 (5)，

```math
\begin{aligned}
\int_s^T e^{\tau(t-s)}N(u(t))\,dt
&\le U=\frac{J}{c-\tau-\lambda C},\\ \int_s^T e^{\tau(t-s)}\sum_\sigma
 \frac{\mathcal D_{S_\sigma}(u_\sigma)}{|u_\sigma|}\,dt
&\le J+(\tau+\lambda C)U .
\end{aligned}
\tag{6}
```

对单偶激发的响应差，传播只需同一无弱势偶传播及源 $`\lambda(F'u)_x`$，故

```math
\int_s^T e^{\tau(t-s)}\sum_x|u_x(t)-u_x^0(t)|\,dt
\le\frac{J_1+\lambda C_1 U}{g-\tau}.
\tag{7}
```

## 3. 任意未来场的响应

令 $`w(t)`$ 单独表示未来场 $`\xi`$ 导致的非标量一阶响应，$`w(s)=0`$。将 $`w`$ 除以 $`e^{\tau(t-s)}`$ 后有额外的非负衰减，且未来场的每个单元模至多一。证明

```math
\|e^{-\tau(t-s)} w(t)\|_{\rm loc}\le W=
\frac{0.35+(1+0.8 A)A+(40/3)\lambda M}
 {c-\lambda M'} .
\tag{8}
```

左侧指先乘时间权、再逐模式取上确界。线性化的弱势项在此范数下至多付 $`\lambda M'/c`$ 倍。对 (2) 中除原角动量外的部分，固定输出中的一个单元 $`x`$。常数产生的激发只有 $`j=x`$，费用 $`0.35`$。一次项的输入含 $`x`$，可选的 $`j`$ 至多为输入支撑大小，所以费用不超过 $`A`$。二次项选出含 $`x`$ 的那一侧，另侧在 $`j`$ 上再付 $`A`$，总计至多 $`0.8A^2`$。这些项用传播积分后都除以 $`c`$。

原角动量项不能把每个 $`j`$ 的最坏时刻分别加起来。对固定模式，给 (5) 取 $`v=a`$、$`B=\lambda F(a)`$，记 $`B_*=\sup_t |B_\sigma(t)|`$。有 $`\sup r\le B_* /(cn)`$。对 $`-\dot r`$ 分部积分，得到

```math
\int_s^t e^{-cn(t-v)}\frac{\mathcal D_{S_\sigma}(a_\sigma(v))}
 {|a_\sigma(v)|}\,dv\le\frac{2B_*}{cn}.
```

其中端点项与积分项合计使用 $`\sup r`$ 一次。再用[角动量与耗散](COORDINATES.md) (4) 的 $`20/3`$，乘局部范数的 $`n`$ 后对含 $`x`$ 的模式求和，得到 $`(40/3)\lambda M/c`$。这证明 (8)。

## 4. 两次变分与标量

对数的非标量混合响应记为 $`v`$。未来速度从 $`s`$ 以后才加入，故 $`v(s+)=0`$。其右端为下式的非标量部分

```math
\lambda F'v + \lambda F''[u,w] + P_\xi'(a)u .
```

对第二项使用[二阶估计](EXPONENTIAL.md) (6)，时间权互相消去。第三项中有界块求和花 $`(1+0.8A)U`$，理由与 (8) 的计数相同，这次对所有输出求和，选出含 $`j`$ 的 $`u`$ 即可。原角动量块用 (6) 第二行。由此

```math
\int_s^T N(v(t))\,dt\le X=
\frac{8\lambda C U W+(1+0.8A)U+
 (20/3)\left[J+(\tau+\lambda C)U\right]}{c-\lambda C}.
\tag{9}
```

最后取标量。第一次脉冲的即时标量与未来场无关。其后 $`P_\xi' u`$ 的标量只有 $`k_{01}u_j`$，减去零弱势值后可用 (7)。[标量式](EXPONENTIAL.md) (7) 对满足奇支撑约束的系数是线性的，故没有 $`F_\varnothing''`$ 项。其余项花 $`\lambda b X/2`$。所以 (1) 可取

```math
\boxed{H=0.4\,\frac{J_1+\lambda C_1 U}{g-\tau}
                +\frac{\lambda b}{2}X .}
\tag{10}
```

以上导数可先在固定有限图、有限时间及分段光滑方向上取。消去实旋转后，坐标变化只是有限个紧群平移，时变势及其角导数有界。光滑初态的传播和前两阶参数导数可由热传播积分方程逐次求得，脉冲处直接对平移求导。标量不为零保证取对数及上述变分合法。有限时间内的混合导数是按两个时刻排序的插入积分，重合时间为零测集；分步恒速场的生成元对速度线性，无额外的对角接触项。反转传播并将角速度取负，得到同一估计对过去的版本。
