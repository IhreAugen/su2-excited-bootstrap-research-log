# 在真实外部下平均，允许少量预测力很强的环境

[揭示恒等式](RANDOM.md) · [真空符号](../membrane/SIGN.md) · [分割版本](PLANES.md)

本页仅对单通量 $`100`$。令 $`\lambda=m_{100,L}`$，$`\delta=m_{0,L}`$，二者均为相对真空的能量。仍可在同一个目标耦合点取值。取归一最低实物理函数 $`f`$，用真空平方作测度。设 $`g=\max(-1,\min(f,1))`$。截断保留通量，在每条边上 $`\mathcal E_i(g)\le\mathcal E_i(f)`$。

## 1. 真实信号可以取为有界

由 $`|f|`$ 中性，若 $`\lambda\le\delta`$，则 $`(\mathbb E|f|)^2\ge1-\lambda/\delta`$。因此

```math
\begin{aligned}
1-\mathbb Eg^2&=\mathbb E(1-f^2)_+
 =\tfrac12\mathbb E\big|1-f^2\big|\\  &\le\tfrac12\sqrt{\mathbb E(1-|f|)^2\,\mathbb E(1+|f|)^2}
 \le\sqrt{\lambda/\delta}.
\end{aligned}
```

以下只需考虑 $`\lambda\le\delta/4`$，于是 $`R(1,g)\ge1/2`$，任意给定外部的条件方差 $`Z`$ 都在 $`[0,1]`$ 内。若 $`\lambda\gt\delta/4`$ 已有另一分支的下界。

## 2. 一个可以直接积分的充分条件

令 $`t=-\log p,\ T=-\log p_0`$，$`u(t)=R(e^{-t},g)`$。对每道缝 $`I`$ 取独立隐藏掩码，$`\eta_t`$ 是[单边历史投影](RANDOM.md)式 (2) 在该掩码和该真空历史下的值。记

```math
M(t)=\mathbb E_{H,U}\exp(s\eta_t),\qquad s\gt0 .
```

允许 $`M(t)`$ 随 $`L`$ 变化。用 $`Z/u`$ 作概率密度，它的相对熵至多 $`-\log u`$。由 Jensen，

```math
\frac{-u'(t)}{u(t)}\le\frac{\mathbb E\eta_t Z}{u(t)}
\le\frac{\log M(t)-\log u(t)}s .
```

确实在新概率下对 $`\exp(s\eta_t)/(Z/u)`$ 的对数取平均，再把对数移到外面即可。这一步保留了信号与难环境之间的相关性。写 $`v=-\log u`$，乘 $`e^{-t/s}`$ 积分，得到 $`v(T)\le A_L`$，其中

```math
A_L=e^{T/s}\log 2+
  \frac1s\int_0^T e^{(T-t)/s}\log M(t)\,dt .
```

各缝同分布，因而无须对 $`L`$ 道缝独立性作任何假定。用小掩码动能界并沿缝求和，得到

```math
\boxed{\displaystyle
\lambda\ge\min\left(\delta/4,\ L e^{-A_L}/C_4\right).}
\tag{1}
```

只要 $`A_L\le\log L+C`$，加上中性隙一致为正就足够。例如若 $`M(t)\le K L^\beta`$，则只需 $`\beta(e^{T/s}-1)\le1`$。若 $`M`$ 在时间平均下有界，任一固定 $`s\gt0`$ 均可。原因是 $`\log`$ 为凹且 $`[0,T]`$ 固定。式 (1) 中最差环境上的 $`\eta_t`$ 可以远大于 $`\log L`$。

## 3. 不要求指数矩的版本

对任意可积的非负确定函数 $`a(t)`$，记 $`B(t)=\int_0^t a(w)\,dw`$。由 $`Z\le1`$ 得

```math
u(T)\ge e^{-B(T)}
\left[\tfrac12-\int_0^T e^{B(t)}
                \mathbb E(\eta_t-a(t))_+\,dt\right].
\tag{2}
```

因此若 $`B(T)\le\log L+C`$ 且括号有一致正下界，同样可以推出 (1) 类型的结论。在可能有极少数大分量时，可以直接估计 (2) 的超额均值，不必控制其指数矩。仅有 $`\mathbb E\eta_t\le a(t)`$ 并不能推出 $`-u'\le a(t)u`$。

更一般地，设 $`\eta_t^*(z)`$ 是在实际掩码与可见环境下从大到小的分位函数。对每个 $`t`$，

```math
-u'(t)\le\int_0^{u(t)}\eta_t^*(z)\,dz .
\tag{3}
```

可由层积分证明，因为 $`\mathbb E[Z\mathbf1_{\eta_t\gt y}]\le\min(u,\Pr(\eta_t\gt y))`$。若右端可统一上界为 $`a(t)\Phi(u(t))`$，其中 $`\int_0^T a`$ 一致有界，$`\Phi\gt0`$ 连续且 $`\int_{0+}du/\Phi(u)=\infty`$，那么 $`\int_{u(T)}^{1/2}du/\Phi(u)`$ 也一致有界，所以 $`u(T)`$ 有一致正下界。例如小 $`z`$ 处允许分位数按 $`\log(e/z)\log\log(e^e/z)`$ 增长，只需常数在时间上可积。相应积分上界是常数倍的 $`u\log(e/u)\log\log(e^e/u)`$，用 $`z=u e^{-x}`$ 代换即见。该条件容许部分没有正指数矩的分布。

## 4. 为什么不能只看均值

一个概率例子就能看出困难。令 $`Z`$ 是概率为 $`a`$ 的事件的指示函数，$`\eta=Z/a`$。虽然 $`\mathbb E\eta=1`$，仍有 $`\mathbb E\eta Z=1`$ 和 $`\mathbb E Z=a`$。特别地，在极少发生的样本上，剩余的方差可能恰好最大。这不是本模型的反例，作用是排除直接把 [RANDOM.md 式 (3)](RANDOM.md) 的乘积平均拆开的推理。

[真实坏块](RARE.md)已经排除指数矩时间平均一致有界和体积无关的分位控制。允许随体积增长的 (1)、(2) 仍待检验。对中性扇区任意近零函数，还不能由中性谱隙使它的绝对值接近常数，因此本页的截断不能用来证明中性谱隙本身。
