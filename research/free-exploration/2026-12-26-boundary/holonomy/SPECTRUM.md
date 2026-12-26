# 长圈产生的态有多少低能谱权

[定理](README.md) · [短时间桥估计](BRIDGE.md) · [单边输入](LOCAL.md) · [带通量最低能量的另一种问题](../flux/README.md)

取原均匀周期模型 $`r=1`$，$`K=G-E_0`$，$`\Omega`$ 为归一真空。取任意 $`m`$ 条不重复的链路，任意朝向和次序，令 $`W=\operatorname{Re}Q`$ 为乘积半迹。令 $`g`$ 为其余边单时刻的任意函数，满足 $`\|g\Omega\|_2\lt\infty`$。则

```math
\boxed{\displaystyle
\|\mathbf1_{[0,(3/4-\epsilon)m]}(K)\,Wg\Omega\|_2^2
\le \exp\left[-m\epsilon(\epsilon/12)^{5/2}\right]\|g\Omega\|_2^2,
\qquad 0\lt\epsilon\le3/4.}
\tag{1}
```

对闭合圈、规范不变的 $`g`$，这是无外荷物理谱估计。上界按 $`\|g\Omega\|^2`$ 归一，谱投影包含真空。对于长直绕行圈和大矩形圈，定理覆盖全体低能态的**谱权之和**，不需要输入能带数或相应扇区的最低能量。

## 1. 从条件界到谱投影

由[短时间桥式 (2)](BRIDGE.md)，在有限开时间中，对任意初时刻测试 $`f`$ 都有

```math
|\mathbb E[\overline{f(U_0)}\,W(U_t) g(U_t)]|
\le e^{-m\zeta(t,S)}\|f(U_0)\|_2\|g(U_t)\|_2 .
```

因为 $`g(U_t)`$ 在所给外部信息中可见。先对有界连续函数送远两端时间边界，得定常真空，再在单时刻平方可积空间中延拓。取对 $`f`$ 的上确界即得

```math
\|e^{-tK}Wg\Omega\|_2\le e^{-m\zeta(t,S)}\|g\Omega\|_2.
```

正谱表示给出对任意 $`\lambda\ge0`$ 的界

```math
\|\mathbf1_{[0,\lambda m]}(K)Wg\Omega\|_2^2
\le e^{-2m(\zeta(t,S)-t\lambda)}\|g\Omega\|_2^2 .
\tag{2}
```

此处可自行选择 $`t,S`$ 优化。时间窗只用于控制这一个态上的谱投影。

## 2. 一个对所有偏差有效的参数选择

令 $`x=\sqrt{\epsilon/12}\le1/4`$，$`t=x^5,\ S=x^3/4`$。沿用[桥常数](BRIDGE.md)，于是

```math
b^{-1}\le1.001,\quad e^{(8+B^2)S}\le9/8,\quad
a\le(8/5)x^4\le1/160 .
```

指数上界可用 $`e^y\le1/(1-y)`$。由 $`\log(1+u)\ge u-u^2/2`$，

```math
\frac{\zeta(t,S)}t
\ge\frac34-3x^2-\frac9{16}x^5-\frac85(1+1/160)^3x^2
\ge \frac34-5x^2 .
```

因 $`2(\epsilon-5x^2)\ge\epsilon`$，把 $`\lambda=3/4-\epsilon`$ 代入 (2) 即得 (1)。

## 3. 以圈长归一后的谱集中

对 $`g=1`$，令 $`z=\|W\Omega\|^2`$。因 $`4W^2=1+\chi_1(Q)`$，取[单时刻估计](LOCAL.md)中的自旋一，在任意大小为 $`k`$ 的独立边集上条件化，有

```math
|4z-1|\le3(2/3)^k,\qquad k\ge\lceil m/13\rceil
\quad\text{可取}.
```

因此 $`m\to\infty`$ 时 $`z\to1/4`$。球面微分还给出

```math
\langle W\Omega,KW\Omega\rangle=\frac m4(1-z),\qquad
\left\|\left(K-\frac{3m}4\right)W\Omega\right\|^2
\le 7c B^2 m .
\tag{3}
```

第一式来自真空共轭后的 Dirichlet 型，每一条边的半迹梯度平方为 $`1-W^2`$。第二式中电 Casimir 在每条边取 $`3/4`$。剩余项为漂移 $`\nabla\log\Omega/2`$ 对 $`W`$ 的方向导数乘真空，其绝对值由[前缀加权漂移](ENTROPY.md)的模控制。若还未给定其他链路的历史，真实漂移就是这些给定外部漂移在完整当前构型下的条件期望，见该页 (2) 同一求导。故该页 (4) 经 Jensen 仍可用。送远时间端点时，固定格上未来消息经常数归一后连同一阶导数收敛到真空，来自最后一段正时间热传播的光滑核与简单基态投影。因此 (3) 成立。$`c\le13`$ 是共面图的着色数。

归一态 $`W\Omega/\sqrt z`$ 上，$`K/m`$ 的谱测度弱收敛到 $`3/4`$ 处的单位质量。对任一固定下偏差，(1) 还给出指数小的低侧尾。这里允许体积和圈形随 $`m`$ 一起变。

## 4. 这与谱底的距离

以绕行一次的直线为例，态带非零中心通量。(1) 允许存在能量远低于 $`3m/4`$、但与这条直线重叠极小的本征态。将投影权重上界当成谱底下界会误判。即使允许任意外部 $`g`$，不等式的右端仍按 $`g\Omega`$ 的范数收费，尚无覆盖任意低能态的反向不等式。
