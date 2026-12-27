# 同一次外部抽样里，所有截面的损失能否加起来

[静态费用](LONG.md) · [条件投影与夹层](STITCH.md) · [有限表核验](product.py) · [逐项结果](product.txt)

沿用均匀三维周期格 $`r=1`$、完整表示、无外荷。物理归一化、$`Y,s_j,\pi_j^Y,\mathscr L_j,\lambda,\delta`$ 及 $`K=e^{64/3},\ \kappa=4K/3`$ 见[条件投影](STITCH.md)第 1 节。这里要防止一种遗漏。如果每次抽到的外部中都有一张容易混合的截面，但位置随外部变化，那么事先指定一张截面可能很少看到它。

**结论。** 固定整份切向历史 $`Y`$，对每层分别求一个辅助时间单位的有界奇函数代价。令

```math
 \begin{aligned}
 G_j(Y)&=\inf_{\substack{a(-s)=-a(s)\\\|a(s)\|\le1}}
 \{1-\pi_j^Y\|a\|^2+\langle a,\mathscr L_j a\rangle\},\\  J_L&=\mathbb E_Y\min\left(1,\sum_{j=1}^L G_j(Y)\right).
 \end{aligned}
 \tag{1}
```

$`a`$ 允许取实 Hilbert 空间值。$`G_j`$ 就是[静态费用](LONG.md)式 (4) 中的 $`\Gamma_1`$。已有的有限单元上下界可以逐层使用。下文证明

```math
 \boxed{\displaystyle
 \lambda\ge
 \frac{(1-e^{-1})(1-e^{-1/2}) J_L}{\delta^{-1}+\kappa}.}
 \tag{2}
```

[非负权定理](WEIGHTS.md)给出改进的常数和另一份传播证明。有中性隙下界时，只要固定正概率下各层的**总和**达到固定正数，就给出体积一致的全物理隙。各层的费用在同一份 $`Y`$ 下相加。外部的相邻层、相距很远的层都可以相关。真实真空下的 $`J_L`$ 还没有一致正下界。

此外，$`J_L\to0`$ 等价于一个只要求在每份历史内成立的共同符号条件。这个条件同时检验全部法向层，且可取实标量。第 4 节还给出保留每条纵线乘积时的版本。

## 1. 单位时间费用与所有层的乘积

在 $`L^2(\pi_j^Y)`$ 上令 $`Q_j`$ 为整层反号的奇投影。这里没有加入低谱截断。记

```math
 T_j(u)=e^{-u\mathscr L_j}Q_j,\quad d_j(u)=1-s(T_j(u)),
 \qquad C_Y(u)=1-\prod_j(1-d_j(u)).
 \tag{3}
```

$`u`$ 是重抽时间。对正半定收缩 $`T`$，$`s(T)`$ 是 $`\langle a,Ta\rangle`$ 在点态向量单位球上的上确界，内积包含对分量求和。按[乘积公式](STITCH.md)式 (15)，$`1-C_Y(u)=s(\bigotimes_j T_j(u))`$。在此可以先取各变量的奇部，它们的乘积投影仍保持点态单位球。由可数分割逼近得到的上确界可测。

有两个直接比较

```math
 \tfrac12 G_j\le d_j(1)\le G_j,\qquad
 (1-e^{-1/2})\min(1,\textstyle\sum_j G_j)
 \le C_Y(1)\le\min(1,\textstyle\sum_j G_j).
 \tag{4}
```

第一对的上界用 $`1-e^{-x}\le x`$。反向在 $`s(T_j(1))`$ 中取任意奇试探 $`a`$，代入 (1) 的试探函数为 $`b=e^{-\mathscr L_j/2}a`$，仍在点态单位球内。$`1-\pi_j^Y\|b\|^2`$ 等于该试探的损失，而 $`\langle b,\mathscr L_j b\rangle`$ 至多同样大，因为 $`xe^{-x}\le1-e^{-x}`$。再用 $`1-x\le e^{-x}`$ 和凹函数 $`1-e^{-x/2}`$ 在 $`[0,1]`$ 上的弦即得第二对。

同一推导给一般 $`t\gt0`$。将 $`G_j`$ 的能量乘 $`t`$ 得 $`G_{j,t}`$，相应把 $`d_j(1)`$ 换成 $`d_j(t)`$。由 $`G_{j,N}\le NG_j`$ 和 $`G_{j,N}\le1`$，对 $`1\le N\le L`$ 有

```math
 \frac1L\sum_j\mathbb E G_{j,N}\le J_L .
 \tag{5}
```

所以先前采用 $`N=\lfloor L/2\rfloor`$ 的充分条件可以推出本条件。新判据的系数只为便于比较，没有优化。

## 2. 把各层费用与物理动能比较

令 $`A=\sum_j\mathscr L_j`$，作用在给定 $`Y`$ 后的法向当前行乘积律上。实单通量最低态比值 $`f`$ 满足

```math
 \mathbb E f^2=1,\quad\mu(|f|)^2\ge1-\lambda/\delta,\quad
 \mathbb E_Y\langle f,A f\rangle\le\kappa\mathcal E_x(f)
 \le\kappa\lambda .
 \tag{6}
```

这里 $`f`$ 看切向历史的方式只通过其当前值。每层分别反号时它都是奇的。取 $`a=\operatorname{sgn} f`$，零点置零。在联合空间用 $`I+tA`$ 作加权 Cauchy–Schwarz，得到

```math
 1-\lambda/\delta\le
 (1+t\kappa\lambda)
 \,\mathbb E_Y\langle a,(I+tA)^{-1}a\rangle.
```

在全奇空间，逆算符是 $`\int_0^\infty e^{-v}\bigotimes_j T_j(tv)\,dv`$。分层独立性只用于给定 $`Y`$ 后。逐个 $`v`$ 用 (3) 对有界试探取上界。定义

```math
 B_t=\mathbb E_Y\int_0^\infty e^{-v} C_Y(tv)\,dv .
```

移项给出

```math
 \boxed{\displaystyle
 \lambda\ge\frac{B_t}{\delta^{-1}+t\kappa(1-B_t)},\qquad
 (1-e^{-1})\mathbb E C_Y(t)\le B_t\le\mathbb E C_Y(t).}
 \tag{7}
```

事实上，$`C_Y(u)`$ 是对所有点态向量单位球试探取 $`1-\langle a,e^{-uA}(\prod Q_j)a\rangle`$ 的下确界。每一项由谱定理非负、单调不减且凹，下确界仍有这三个性质。于是 $`C_Y(tv)\ge\min(1,v)C_Y(t)`$，而 Jensen 给出另一侧。取 $`t=1`$，用 (4) 即得 (2)。

还可在没有中性隙输入时保留一条检验。若 $`\eta_j(Y)`$ 是该层奇谱底，那么 (6) 的能量估计对任意归一化实单通量函数的动能都成立。逐层用谱底后再对当前构型条件化，得到

```math
 \lambda\ge\kappa^{-1}\operatorname*{ess\,inf}_{U\sim\mu}
 \mathbb E\left[\left.\sum_j\eta_j(Y)\right| U(0)=U\right].
 \tag{8}
```

这里要求控制下端，不能把本质下确界改为均值。

## 3. 能否回到一个真正的符号表

### 3.1 同时覆盖所有层的等价条件

固定 $`Y`$，对标量函数 $`b=\pm1`$ 要求在任一层单独反号时变号。令

```math
 R_Y=1-\sup_b\langle b,e^{-A}b\rangle .
```

若 $`\sigma,\sigma'`$ 是平稳重抽在时间 0 与 1 的两端，则试探损失为 $`2\Pr(b(\sigma)\ne b(\sigma'))`$。只讨论每份历史各自的符号，暂不要求历史间作同一个选择。此时

```math
 C_Y(1)\le R_Y\le\sqrt{2C_Y(1)}.
 \tag{9}
```

下界由放宽到向量单位球得到。为证上界，在全奇向量单位球中取近最优 $`a`$，损失记为 $`d`$。可先取有限维。选一个可测的全奇单位符号 $`b_0`$，例如各层第一站的第一个非零实坐标符号之积。添加正交分量 $`b_0\sqrt{1-\|a\|^2}`$ 将向量补成单位长度。因为半群正半定，损失只会下降。记补齐后为 $`v`$，用一个标准高斯向量 $`g`$ 对所有配置取同一投影的符号。对给定两单位向量，分开的概率为夹角 $`\theta`$ 除以 $`\pi`$。用 $`2\theta/\pi\le2\sin(\theta/2)`$ 后平均，得到

```math
 2\,\mathbb E_g\Pr(b_g(\sigma)\ne b_g(\sigma'))
 \le \mathbb E\|v(\sigma)-v(\sigma')\|\le\sqrt{2d}.
```

零投影可用 $`b_0`$ 打破平局。令逼近误差趋零便得到 (9)。可测性也可只用有限分割，在反号群的基本域上用可数代数逼近符号集合，再延拓成全奇表。由此 $`J_L\to0`$ 等价于存在可按 $`Y`$ 选取的全奇标量符号，使平均一步翻转概率趋零。

同一条件也等价于存在全奇实函数 $`F(Y,s)`$，$`|F|\le1`$，满足

```math
 \mathbb E(1-F^2)+\mathbb E_Y\langle F,AF\rangle\to0 .
 \tag{10}
```

正向取 $`F=e^{-A/2}b`$，两项分别由一步损失控制。反向用 $`F`$ 试探 (3) 的全层乘积。这仍允许看见 $`Y`$ 的过去与未来，也未控制切向梯度。[条件投影](STITCH.md)第 2 至 4 节给出额外的相容性条件。

### 3.2 一个只在少数截面混合的例子

下面只比较判据的强弱。令 $`Y`$ 均匀指定 $`L`$ 层中的一层。指定层取 $`n=L^2`$ 个独立 Haar 三球，另每层各自先取一个公平符号 $`z`$，再独立按密度 $`1+z x_0/2`$ 取 $`n`$ 个三球。将 $`z`$ 积分后作单站重抽，给定 $`Y`$ 后层间独立。所有单站条件密度比至多 3，光滑且严格正，整层反号不变。这是构造的概率例子，不是磁面作用的条件律。

指定层由方差张量化有 $`G_j=1`$，故 $`J_L=1`$。其他层取 $`a=\operatorname{sgn}\sum_i x_{i0}`$。给定 $`z`$ 后 $`z x_{i0}`$ 的均值为 $`1/8`$，取值在 $`[-1,1]`$。若除当前站外的和绝对值大于 1，重抽不改变读数。由独立有界变量的指数偏差界，对 $`n\ge17`$，

```math
 D(a)\le n\exp(-(n-1)/512).
```

确实，余下的均值总和与 1 至少相差 $`(n-1)/16`$，每项区间长 2。于是对 $`N=\lfloor L/2\rfloor`$，旧平均至多 $`1/L+Nn e^{-(n-1)/512}\to0`$。式 (5) 的反向不能只靠单站密度控制。

## 4. 对保留纵线乘积的夹层同时检验

给定一个预先选定的互不重叠法向层分组 $`J_1,\ldots,J_q`$，各含 $`m`$ 个连续层，允许留下未用层。采用[夹层定义](STITCH.md)第 5、6 节的完整历史版本。留下 $`Y`$、未用层的法向当前值、所用边的伴随像，并在每一组分别留下每条纵线的群乘积。记全部资料为 $`\mathcal B`$。两组可共享切向平面，因为 $`Y`$ 已给定。每组的伴随像与乘积只约束本组，故剩余符号的条件律是 $`\bigotimes_b\nu_b`$。

令 $`A_b`$ 按该文 (27) 在第 $`b`$ 组重抽整条纵线上的符号，$`P_b`$ 是该组的常数投影，$`H_b`$ 是对该组整层偶数次反号取平均。两个投影与 $`A_b`$ 对易。对 $`t\gt0`$ 定义

```math
 \begin{aligned}
 M_b&=e^{-t A_b}(H_b-P_b),\qquad
 Z=1-\prod_{b=1}^q s(M_b),\\  \varepsilon_m&=\min(1,L^2 e^{-\lfloor m/3\rfloor/(8K)}).
 \end{aligned}
```

$`M_b`$ 是正半定收缩，$`s(M_b)`$ 可用该有限表的实半正定规划计算。则

```math
 \boxed{\displaystyle
 \sqrt{\mathbb E Z}
 \le\sqrt{\lambda/\delta}
 +\sqrt{\left(t\kappa+\frac{8K}{3m}\right)\lambda}
 +\sqrt q\,\varepsilon_m .}
 \tag{11}
```

**证明。** 用 $`a=\operatorname{sgn} f`$ 试探乘积，令 $`a`$ 在零点取 1。写 $`B=I-\bigotimes_b M_b`$，则 $`\mathbb E Z\le\mathbb E\langle a,Ba\rangle`$。以 $`c=\mu(|f|)`$，从 $`a`$ 换到 $`cf`$ 所付的 $`L^2`$ 范数至多 $`\sqrt{\lambda/\delta}`$，因为 $`\|a-cf\|_2^2=1-c^2`$。$`B`$ 为正半定收缩。$`f`$ 在每个 $`H_b`$ 的像内，由乘积谱分解有

```math
 \langle f,Bf\rangle
 \le t\sum_b\langle f,A_b f\rangle+\sum_b\|P_b f\|^2.
```

第一项平均后至多 $`t\kappa\mathcal E_x`$，用的是 (27) 及各组法向边互不相交。对第二项，$`P_b`$ 只平均第 $`b`$ 组的符号，其他组的完整符号保留，所以它恰是只选这一组时的 $`R_*`$。由该文 (21) 和平方和的三角不等式，

```math
 \left(\sum_b\mathbb E\|P_b f\|^2\right)^{1/2}
 \le\sqrt{\frac{8K}{3m}\mathcal E_x(f)}+\sqrt q\,\varepsilon_m .
```

再次使用三角不等式即得 (11)。没有把给定切向当前值后的符号律当成分组独立。

例如 $`m=3\lceil32K\log L\rceil`$，充分大体积时可取 $`q=\lfloor L/m\rfloor`$，此时 $`\sqrt q\,\varepsilon_m\to0`$。令 $`\eta_b`$ 为 $`A_b`$ 在 $`H_b`$ 不变的去常数空间的谱底。$`Z\ge1-e^{-t\sum_b\eta_b}`$，所以取 $`t=1`$，只需固定正概率下总谱底有固定正下界。单个随机夹层以很小概率混合得好也有可能达到此条件。要求的是同一次抽样中的总和。

## 5. 有限检验

[核验程序](product.py)从两站概率表构造一次重抽核，用枚举法核对全奇标量符号，用显式对角上界核对向量最优值，再在同一张表上检查 (4)、(7) 的积分比较。夹层部分直接在给定纵线乘积的有限集合上算条件热浴，核对投影、整层反号和 (11) 使用的算符不等式。见[压缩输出](product.txt)。这些小表检验不含原真空的数值输入。
