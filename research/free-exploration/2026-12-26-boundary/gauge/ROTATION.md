# 从入射腿拆出一条完整的共同转动

[定理](README.md) · [条件通道](CHANNEL.md) · [两个时间窗](WINDOWS.md)

## 1. 把绝对转动与相对路径分离

令 $`U_i`$ 为从 $`v`$ 向外的 $`d`$ 条腿，反向边先取逆。给定所有其他链路，有限时间两端自由。参考律是各自独立的 Haar 平稳 $`SU(2)`$ Brownian 运动，生成元 $`\Delta_{S^3}/4`$。所有依赖这些腿的权重只看

```math
R_i(t)=U_1(t)^{-1}U_i(t),\qquad R_1=1.
```

确实，所有碰到顶点的面都用到一进一出两条腿。条件化并未固定任何一条腿的端值。

下面给出一项在给定全部 $`R_i`$ 与其他链路后仍然独立的随机性。用标准三维 Brownian 运动 $`B_i`$、$`B_0`$，均相互独立；三维向量视作纯虚四元数。记 $`\bar B=d^{-1}\sum_i B_i`$。取 Stratonovich 方程

```math
dQ_i=\frac{1}{\sqrt 2}\circ d(B_i-\bar B)\, Q_i,\qquad
dH=\frac1{\sqrt{2d}}\circ dB_0\, H ,
```

初值全为独立 Haar。则 $`U_i=H Q_i`$ 给出原参考律。其左增量包含所有腿相同的 $`dB_0/\sqrt{2d}`$ 及用 $`\operatorname{Ad}_H`$ 旋转的中心化增量。两部分交叉变差为零，所得协方差为 $`\delta_{ij}I_3\,dt/2`$，初值仍为乘积 Haar。也可在生成元上把总动能中 $`1/d`$ 倍的共同旋转 Casimir 单独分出；余下是正半定投影在各腿的平方和。磁势只依赖 $`Q_i^{-1} Q_j`$，加入以后 $`H`$ 仍独立，其生成元是 $`\Delta_{S^3}/(4d)`$。

相对路径本身足以还原 $`Q_i`$，只差一个初值。由 $`\sum_i dQ_i Q_i^{-1}=0`$ 和 $`Q_i=Q_1 R_i`$，

```math
Q_1^{-1}dQ_1=-\frac1d\sum_i dR_i R_i^{-1}.
```

等式按 Stratonovich 解释。右侧由相对路径确定，取初值为 1 解得 $`V(t)`$。解可用对称和定义的随机积分及线性方程迭代得到，故对完成的相对路径代数可测。于是 $`Q_i(t)=Q_1(0)V(t)R_i(t)`$。固定全部 $`Q_i`$ 后，$`H Q_1(0)`$ 的分布仍是同一个 Haar 平稳 Brownian 运动，因初值 Haar 且右平移不变。故给定 $`\mathcal R_v`$ 后恰有

```math
U_i(t)=H(t)V(t)R_i(t)
\tag{1}
```

的条件分布。这里已把初值吸收到 $`H`$。在固定环境下各给定时长的有界磁权重使路径律相互绝对连续，所用随机积分等式保留。这个表示对任意长而有限的时间成立。

## 2. 球面上的多时刻方差

令 $`P_t`$ 为 (1) 中 $`H`$ 的热半群。单位三球面的 Ricci 张量为度量的两倍。对热解使用 Bochner 公式，

```math
|\nabla P_t f|^2\le e^{-t/d} P_t|\nabla f|^2 .
\tag{2}
```

具体地，对 $`P_s|\nabla P_{t-s} f|^2`$ 求导，得到 $`1/(2d)`$ 倍的 Hessian 平方和 Ricci 项的和，至少是原量的 $`1/d`$ 倍。积分即得 (2)。又对 $`P_s(P_{t-s} f)^2`$ 求导，利用 (2) 得

```math
P_t f^2-(P_t f)^2
\le \tfrac12(1-e^{-t/d}) P_t|\nabla f|^2 .
\tag{3}
```

初始 Haar 的常数至多 $`1/2`$，由 (3) 令 $`t\to\infty`$ 得到。

在时刻 $`t_1\lt\cdots\lt t_N`$ 观察 $`H`$。对光滑函数 $`f(H_1,\ldots,H_N)`$，记 $`b_i=\|\nabla_i f\|_2`$，$`f_i`$ 为截至第 $`i`$ 次观测的条件均值，$`a_i=\|\nabla_i f_i\|_2`$。对最后一个被保留的位置求导，一项是显式依赖，第二项来自从此点出发的下一次热传播。由 Jensen 和 (2)，

```math
a_i\le b_i+e^{-(t_{i+1}-t_i)/(2d)}a_{i+1},
\qquad a_N=b_N .
```

其中显式项是原 $`\nabla_i f`$ 的条件平均，因为固定下一个点以后，更远的热核都与第 $`i`$ 点无关。将鞅增量的方差用 (3) 逐项估计，记 $`q_i=e^{-(t_i-t_{i-1})/(2d)}`$，$`q_1=0`$，得到

```math
\begin{aligned}
\operatorname{Var}_H f
&\le\tfrac12\sum_i(1-q_i^2)
  \left(\sum_{j\ge i}e^{-(t_j-t_i)/(2d)}b_j\right)^2\\ &=\tfrac12\sum_{j,k}e^{-|t_j-t_k|/(2d)} b_j b_k.
\end{aligned}
\tag{4}
```

最后的等号是对 $`i\le\min(j,k)`$ 求和，$`1-q_i^2`$ 使各项相消。等距时间步长 $`\delta`$ 时，右侧至多

```math
\tfrac12\coth\!\left(\frac{\delta}{4d}\right)\sum_j b_j^2 .
\tag{5}
```

这个上界对观测次数没有依赖。下一页中每项导数带 $`\sqrt\delta`$，恰好给出 $`\delta\coth(\delta/(4d))/2\to2d`$。
