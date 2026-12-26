# 对存在低能平移本征态的假设给出单边概率上界

[动量定理](README.md) · [局部消去](CANCEL.md) · [局域谱流](../flux/LOCAL.md)

用[动量定理](README.md)的记号。只要求不变隙沿途和在目标有统一正下界，暂不要求平移子群有多大。令 $`f\Omega`$ 是目标点归一物理本征态，能量 $`\lambda\le a\lt\delta_L/4`$，属于一个通量和一个平移特征。这里 $`a`$ 固定且有限。单边概率是

```math
p=\max_e\langle U^*f\Omega,Q_e U^*f\Omega\rangle .
```

将证明 $`p\le C\sqrt{\lambda/M}`$，其中 $`M=L^3`$。常数可依赖假设的不变隙、$`a`$ 和谱流滤波函数。没有用到完整谱隙。

## 1. 严格有限支撑

对支撑在固定边集 $`Y`$ 的自伴收缩 $`A`$，首先有

```math
|\langle A\rangle_{f\Omega}-\langle A\rangle_\Omega|
\le C_Y\sqrt{\lambda/M}.
\tag{1}
```

常数只依赖支撑大小和上述固定参数。写 $`\rho=|f|^2`$，条件在 $`Y`$ 外的单时刻变量上，记 $`q=\mathbb E_\mu[f\mid Y^c],\ t=\mathbb E_\mu[\rho\mid Y^c]`$。由[单边对数振幅](../compression/README.md)与 Haar 乘积隙，条件 Poincaré 常数可取 $`c_Y=(4/3)\exp(64|Y|/3)`$，对应 $`|\nabla|^2/4`$。由平移和[第四矩估计](README.md)，

```math
\begin{aligned}
\xi^2=\|f-q\|_{2,\mu}^2&\le c_Y |Y|\lambda/M,\\ \|\rho-t\|_{2,\mu}^2&\le 2c_Y |Y|\lambda/M,\qquad
\|\rho-1\|_{2,\mu}^2\le2\lambda/\delta_L .
\end{aligned}
```

将两侧 $`f`$ 换成 $`q`$ 的期望误差至多 $`2\xi`$。因 $`q`$ 在支撑外，

```math
\langle q\Omega,A q\Omega\rangle
=\langle |q|^2\Omega,A\Omega\rangle .
```

右侧将 $`|q|^2`$ 换成 $`t`$ 的误差至多 $`\xi^2`$。事实上 $`t-|q|^2\ge0`$ 只用外部变量，平方根可以移到两侧，平方范数为 $`\xi^2`$。再把 $`t`$ 换成 $`\rho`$ 的误差至多 $`\|\rho-t\|_{2,\mu}`$。这一处理无需知道高于四阶的矩。

余下 $`\langle(\rho-1)\Omega,A\Omega\rangle`$ 中，$`A`$ 可换成所有平移的平均 $`\bar A`$。因为 $`\Omega=U\mathbf0`$，共轭回去的算符可用任意负幂局域逼近，乘积态在不相交支撑上严格因子化。对相距 $`l`$ 的支撑各截断到 $`l/3`$，得任意负幂的协方差上界。对每条边求和，壳大小至多二次增长，所以

```math
\|(\bar A-\langle A\rangle_\Omega)\Omega\|\le C_Y/\sqrt M .
```

此处靠乘积真空和谱流，不能先假定待证的全隙聚类。乘以 $`\|\rho-1\|_{2,\mu}`$ 即得 (1)，其中 $`\xi^2`$ 也可用 $`\xi`$ 控制。

## 2. 准局域尾部

固定达到 $`p`$ 的边，取 $`A=U Q_e U^*`$。按局域谱流作望远镜分解 $`A=\sum_{j\ge0} A_j`$，每层自伴，支撑在半径 $`j+1`$ 的邻域，且 $`\|A_j\|\le C_k(1+j)^{-k}`$ 对任意 $`k`$ 成立。各层可按顶点群和中心变号平均保留对称性。把半径 $`J`$ 以上的尾部记作 $`T`$。我们的目标是

```math
|\langle T\rangle_{f\Omega}-\langle T\rangle_\Omega|
\le \epsilon_J p,\qquad \epsilon_J\to0.
\tag{2}
```

直接用尾部范数不够。取实偶 Schwartz 核 $`b`$，Fourier 变换支撑严格小于一致不变隙，且 $`\widehat b(0)=1`$。令

```math
\mathcal T(B)=U^*\left(\int b(t)e^{itH}B e^{-itH}\,dt\right)U .
```

在相应表示中的本征态对角期望不受此滤波影响。令 $`\bar T`$ 为所有平移平均，仍保持中心和规范对称。$`\bar T\Omega`$ 只含真空和有一致间隔的不变部分，所以

```math
\mathcal T(\bar T)\mathbf0=\langle T\rangle_\Omega\mathbf0 .
\tag{3}
```

这一步只要求总和，单个 $`T`$ 可能改变动量。由[局部消去引理](CANCEL.md)，只需验证 $`\mathcal T(\bar T)`$ 有趋零的七次加权范数。

具体地，固定 $`A_j`$，先将实时间演化截断到新增半径 $`l`$，再将谱流共轭截断到再加 $`l`$。对第一步按 $`|t|\le c l`$ 和其余两段用[有限传播和滤波尾](../flux/LOCAL.md)，对第二步用谱流的一致局域估计。所得支撑半径至多 $`j+1+2l`$ 的近似误差满足

```math
C_k(1+j+l)^3(1+l)^{-k}\|A_j\| .
```

支撑大小按三次方估计。把 $`l=0`$ 项与随后各差相加，七次加权和至多 $`C(1+j)^{10}\|A_j\|`$，可取 $`k=14`$。各平移守同一界，取平均不增加预算。对 $`j\gt J`$ 求和，按 (3) 及消去引理得到 (2)。

## 3. 合并

选固定 $`J`$ 足够大使 $`\epsilon_J\le1/2`$，对前面有限项用 (1)。因 $`\langle A\rangle_\Omega=0`$ 且 $`\langle A\rangle_{f\Omega}=p`$，有

```math
p\le C_J\sqrt{\lambda/M}+\tfrac12 p .
```

移项即证。这个推导只对若干**固定**支撑使用指数坏的条件 Poincaré 常数。不能在 (1) 里直接令半径按体积幂次增长。
