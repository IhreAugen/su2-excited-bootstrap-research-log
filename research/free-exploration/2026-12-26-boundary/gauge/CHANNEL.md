# 在一个顶点的跨组面上加入观察噪声

[定理](README.md) · [共同转动与时间核](ROTATION.md) · [后窗投影](WINDOWS.md) · [早先单点分摊的反例](../stars/GAUSSIAN.md)

固定 $`v`$ 和全部非入射链路，记后者的历史为 $`D`$。将 $`d`$ 条入射腿分组。只在含两个不同组的面上加辅助变量，跨组面数为 $`m`$。一张这样的面在给定 $`D`$ 后的半迹写成

```math
W_p(t)=(U_i(t) B_p(t))\cdot U_j(t).
```

两条腿都定向朝外，$`B_p`$ 由另两条边给出。四元数点积为 $`x\cdot y=\operatorname{Re}(x y^{-1})`$。角速度、时间核和面权重均沿用原模型。

## 1. 条件独立与另一个采样次序

在自由 Haar 两端的有限时间上，暂将磁势积分作等距正求积，步长 $`\delta`$。可用子区间内耦合的平均乘以节点的半迹，故有界可测时间耦合也成立。把每个跨组面在每个节点的权重写成

```math
e^{\delta r_p W_p}
=e^{-\delta |r_p|}
 \int \exp\!\left(z\cdot\sqrt{\delta |r_p|}
       \left(U_i B_p+\operatorname{sgn}(r_p)U_j\right)\right)d\gamma_4(z).
\tag{1}
```

这里 $`\gamma_4`$ 是标准四维 Gaussian，零耦合时直接取零信号。记全部辅助变量为 $`Z`$。给定 $`D,Z`$，各组的**完整路径**相互独立，因为指数已按组拆开，未跨组的磁势各自留在组内。给定真实的全部物理路径时则有

```math
Z=M+\xi,\qquad
M_{pk}=\sqrt{\delta |r_{pk}|}
       (U_i B_p+\operatorname{sgn}(r_{pk})U_j)(t_k),
```

各维噪声 $`\xi`$ 独立标准 Gaussian，与物理路径独立。这两个采样次序都由 (1) 配方得到。

## 2. 一个与时长和位置数无关的估计

给定 $`\mathcal R_v`$，即给定 $`D`$ 及全部相对路径。由[共同转动](ROTATION.md)，在此条件下

```math
M_{pk}=H(t_k) M^0_{pk},\qquad
\sum_p |M^0_{pk}|^2\le4mR\delta ,
```

其中 $`R=\sup_{p,t}|r_p(t)|`$，$`M^0`$ 已经确定。对任意有界实函数 $`g(Z)`$，令 $`f(H)=\mathbb E_\xi g(M+\xi)`$。在给定 $`H`$ 时，对位置参数 $`M`$ 求导得向量

```math
v=\mathbb E_\xi[\xi\,g(M+\xi)],\qquad
\sum_{p,k}|v_{pk}|^2\le\operatorname{Var}_\xi g(M+\xi).
```

后一式是 Gaussian 一阶坐标的 Bessel 不等式。第 $`k`$ 个球面点到该时刻信号的微分，算子范数至多 $`\sqrt{4mR\delta}`$，因为单位切向量右乘 $`M^0_{pk}`$ 的模恰为 $`|M^0_{pk}|`$。所以[多时刻方差界](ROTATION.md) (5) 给出

```math
\operatorname{Var}_H f
\le K_\delta\,\mathbb E_H\operatorname{Var}_\xi g(M+\xi),
\qquad
K_\delta=2mR\delta\coth(\delta/(4d)).
\tag{2}
```

至此仍在给定 $`\mathcal R_v`$ 的概率空间内。右侧方差是固定 $`H`$ 后的噪声方差。用全方差公式，得 $`\operatorname{Var}_H f\le K_\delta\operatorname{Var}(g)/(1+K_\delta)`$。截断延伸到平方可积函数。条件期望从 $`Z`$ 到 $`H`$ 与从 $`H`$ 到 $`Z`$ 在去均值空间互为伴随。因此对任意物理路径函数 $`F`$，

```math
\mathbb E\operatorname{Var}(F\mid D,Z)
\ \ge\ \mathbb E\operatorname{Var}(F\mid\mathcal R_v,Z)
\ \ge\ \frac1{1+K_\delta}\,
          \mathbb E\operatorname{Var}(F\mid\mathcal R_v).
\tag{3}
```

首个不等式使用 $`D\subset\mathcal R_v`$ 的信息包含关系。这里只对各固定相对路径下的 Brownian 运动用了方差比较，未要求给定 $`Z`$ 后的物理单点协方差有逐点上界。

## 3. 跨界角估计

取两组，$`F,G`$ 分别只看各自组内的路径和允许各自观察的非入射链路。条件独立给出

```math
\operatorname{Cov}(F,G)
=\operatorname{Cov}\left(\mathbb E(F\mid D,Z),\mathbb E(G\mid D,Z)\right).
\tag{4}
```

若 $`P_v F=0`$，(1) 所用的物理权重及相对路径均在常时间规范作用下不变，故 $`\mathbb E[F\mid\mathcal R_v]=0`$。于是 (3) 右侧成为 $`\|F\|_2^2/(1+K_\delta)`$。若对 $`G`$ 未作任何假设，可先去掉 $`P_vG`$，因为这一项与 $`F`$ 正交，且去掉后不增大方差。将 (3) 分别用于两侧再对 (4) 使用 Cauchy，相关系数模至多 $`K_\delta/(1+K_\delta)`$。

对归一化方差具有 $`\mathbb E\operatorname{Var}(F\mid\mathcal R_v)\ge\eta_F\operatorname{Var}(F)`$ 的函数，同样得到两侧各自的投影因子 $`\sqrt{1-\eta_F/(1+K_\delta)}`$ 和 $`\sqrt{1-\eta_G/(1+K_\delta)}`$。一般情形不再先去掉 $`P_v G`$。这一步用于[整体中性函数](WINDOWS.md)。

## 4. 单边重抽

改取每条腿单独一组，共 $`m=12`$ 张跨组面，$`d=6`$。给定 $`D,Z`$，单边路径相互独立，乘积测度下对各腿的条件方差之和至少为总方差。可将函数按各腿的去常数投影作正交分解，每个非空标记至少计一次。先加条件再用 (3) 得

```math
\begin{aligned}
\sum_{e\ni v}\mathbb E\operatorname{Var}(F\mid U_{\ne e})
&\ge\sum_{e\ni v}\mathbb E\operatorname{Var}(F\mid U_{\ne e},Z)\\ &\ge\mathbb E\operatorname{Var}(F\mid D,Z)\\ &\ge(1+K_\delta)^{-1}\mathbb E\operatorname{Var}(F\mid\mathcal R_v) .
\end{aligned}
```

若各腿放在不交的更大空间块中，先按每块接触到的腿分组，左侧换成整块重抽只会增大相应方差。对有非平凡顶点荷的分量，总重抽隙至少 $`1/577`$，按[定理页](README.md)末尾的正交投影分解即可覆盖全部非单态。这里的隙指辅助条件重抽算符。

## 5. 极限

固定体积和有限时间。磁势求积在连续路径上收敛，权重与倒数有统一上界。故有界测试的矩收敛。对固定子代数的条件方差，先用参考测度取权重及带测试权重的条件期望，两者均在 $`L^1`$ 收敛，且分母有正下界；因此条件方差的均值也收敛。此法无需在细化过程中比较不同维的 $`Z`$。于是 $`K_\delta\to8dmR`$，证明[定理页](README.md) (1) 至 (3)。

对定常真空的跨组估计，先取只用有限时间内轨迹的有界观测，在更长的开时间两端各加留白并令其趋于无穷。有限格 Hamiltonian 有唯一严格正真空且与常数重叠非零，故由两端传播的谱展开得到定常矩。此后用越来越长有限时间内的条件平均逼近任意平方可积历史函数，带荷情形的逼近与 $`P_v`$ 对易。这里没有将定常真空本身的两端波函数拆成各组的乘积。
