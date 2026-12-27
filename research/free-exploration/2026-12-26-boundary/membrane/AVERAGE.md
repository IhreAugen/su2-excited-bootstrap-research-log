# 从单通量本征态控制有向核比

[结论](README.md) · [整层翻转](ROTATE.md) · [压力的精确矩阵](../pressure/README.md) · [算术](verify.txt)

本页 $`r=1`$。约定 $`W_x`$ 是**包含** $`x`$ 方向的全部 $`2L^3`$ 个方格半迹的平均值，即 $`\sum_j V_j/(2nL)`$。令 $`\psi`$ 为任意实的、归一的 $`Z_x=-1`$ 物理本征函数，相对真空的能量为 $`\lambda`$。需要的是 $`w_\psi=\langle\psi,W_x\psi\rangle`$ 的上界。单通量态一般没有交换三个坐标方向的对称性。

## 1. 允许星上三个耦合不等

令 $`G(a,b,c)`$ 在三个面取向上的耦合分别为非负数 $`a,b,c`$。用 [六边星](../pressure/README.md) 中无转动各向同性星算符的下界 $`B(d)\ge-6q(d)`$。在任意有限周期格上都有

```math
G(a,b,c)\ge -L^3[q(a)+q(b)+q(c)] .
\tag{1}
```

证明沿用每条边计两个端点、每张面计四个角的分解。星上的时间插入按相应取向分别乘非负权重，逐圈去转动的迹比较仍成立。对无转动的星，把两个相反方向的自由球面路径合成一对 $`U`$，和向量记为 $`S(U,t)`$。三对在自由律下独立同分布。长度 $`s`$ 的时间段取 Haar 初始和自由终端，在对路径的概率空间上置

```math
K_d(U,V)=\exp\!\left(\frac d2\int_0^s
 S(U,t)\cdot S(V,t)\,dt\right).
```

这是有界 Hilbert–Schmidt 核，用 Hilbert 空间内积的张量幂展开即知算符半正定。无转动星的常数到常数矩阵元等于 $`\operatorname{Tr}(K_a K_b K_c)`$。迹的 Hölder 不等式给

```math
\operatorname{Tr}(K_a K_b K_c)\le
  \prod_{d\in(a,b,c)}(\operatorname{Tr} K_d^3)^{1/3}.
```

右边三项分别是等耦合星的矩阵元的立方根，重复的参数按重数计。取对数、除以 $`s`$ 再令 $`s\to\infty`$。正基态与常数有正重叠，故每颗星的下界为 $`-2[q(a)+q(b)+q(c)]`$，再求和乘 $`1/2`$ 得 (1)。

在两个含 $`x`$ 的取向取 $`3/2`$，余下取一。试探态 $`\psi`$ 的能量比原来低 $`L^3w_\psi`$。由 (1) 和 [经独立装配复核的分数界](../pressure/audit.txt)，

```math
\begin{aligned}
w_\psi &\le 2q(3/2)+q(1)-3P_L(1)+\lambda/L^3\\ &\le 2(0.30931)+0.12444-3(0.08185266)+\lambda/L^3\\ &=0.49750202+\lambda/L^3 .
\end{aligned}
\tag{2}
```

这里 $`P_L(1)=-E_0/(3L^3)`$，三个小数都是单向取整的有理数。

## 2. 先取绝对值，再还原带符号的相关

设 $`K=G-E_0`$，$`f=|\psi|`$，$`B=\langle f,e^{-TK}f\rangle`$。用两端各乘 $`f`$、总质量除以 $`B`$ 的真空能平移路径积分定义概率律 $`\nu`$。记 $`\sigma`$ 为两端 $`\psi`$ 符号之积，$`q_*=\lambda T`$。核正性与收缩性给

```math
e^{-q_*}\le B\le1,\qquad
a=\mathbb E_\nu\sigma=e^{-q_*}/B\ge e^{-q_*}.
```

对段内任一时刻 $`t`$，把乘法算符插入本征函数矩阵元，

```math
\mathbb E_\nu[\sigma W_x(t)]=a w_\psi,\qquad
\mathbb E_\nu W_x(t)\le a w_\psi+1-a
\le 0.49750202+\lambda/L^3+q_* .
\tag{3}
```

最后一步用 $`|W_x|\le1`$、$`1-a\le q_*`$ 及 (2) 的正上界。这里没有把 $`f`$ 当作本征函数。

## 3. 条件符号和有向相对熵

给定初始构型、全部切向路径及末端法向构型模各层的独立中心翻转。由于 $`f`$ 在每一层翻转下都不变，剩余 $`L`$ 个末端符号条件独立，权重各正比于本层的 $`Z_j(u,v)`$ 和 $`Z_j(u,-v)`$。置

```math
z_j=\left|\log\frac{Z_j(u,v)}{Z_j(u,-v)}\right|,\qquad
t_j=\tanh(z_j/2),\qquad p=\prod_{j=1}^L t_j .
```

换末端代表不改变这些量。给定上述信息，$`\sigma`$ 是符号乘积再乘一个已知符号，故 $`a\le\mathbb E_\nu p`$。以**实际**末端为分子的有向对数比，条件平均恰为

```math
I(t_j)=t_j z_j,\qquad I(t)=t\log\frac{1+t}{1-t}.
```

在[整层变换 (1)](ROTATE.md) 中先取实际末端，再作这个平均。给定两个完整端点和切向路径，层内条件律正是该式使用的加权桥。对所有层相加并用 (3)，得到

```math
\begin{aligned}
\mathbb E_\nu(1-p)&\le q_*,\\ \mathbb E_\nu\frac1L\sum_j I(t_j)
 &\le n\int_0^T\left(\dot\theta^2+
  2\sin^2\theta\, [0.49750202+\lambda/L^3+q_*]\right)\,dt .
\end{aligned}
\tag{4}
```

直接把绝对对数比的平均换成有向平均会漏掉 $`t_j`$。这个因子在下一步保留。

## 4. 从小能量反推几乎确定的符号

取 $`v=399/400`$，$`\dot\theta=v(\sin\theta+1/n)`$。则 $`1\le T\le\pi\log(1+n)/v`$。先设 $`q_*\le 1/(10^5n)`$。因 $`n\ge36`$，(4) 中方括号的两倍小于 $`v^2`$，故右端至多 $`4vn+v^2T/n`$。

记 $`D=\nu(p\ge1/2)\ge1-2q_*`$。$`I`$ 单调凸，故各层的平均至少为 $`I(u)`$，其中 $`u=p^{1/L}`$。在该事件上

```math
u\ge1-1/L\ge5/6,\qquad
1-u\le -\frac{\log p}{L}\le\frac{2(1-p)}L,\qquad
I(u)\ge\log\frac1{1-u}.
```

最后一步用 $`u\log(1+u)\ge25/66\gt1/e`$ 以及 $`-(1-u)\log(1-u)\le1/e`$。对事件内用 Jensen 及 (4) 的第一式，得到

```math
D\log\frac{LD}{2q_*}\le 4vn+v^2T/n .
```

这里 $`q_*\gt0`$ 来自有限格正基态的唯一性。由 $`D\ge0.999`$、$`\log(1+n)/n\le\log(37)/36\lt4/36`$，

```math
\frac{4vn(1-D)+v^2T/n}{D}\lt 0.37 .
```

所以 $`q_*\ge(L/4)e^{-4vn}`$。当 $`q_*\gt1/(10^5n)`$，由 $`e^{4vn}\ge(3n)^5/120\gt25000n^{3/2}`$ 直接得到同一结论。除以时间上界给出

```math
\boxed{\displaystyle
\lambda\ge \frac{399 L}{1600\pi\log(1+L^2)}\,e^{-3.99L^2}.}
\tag{5}
```

最坏历史给出的面积系数为 $`4\sqrt2`$。引入 (2) 减小了系数。若仍只收取每条法向边的转动代价并用固定正数控制余下磁势，平方配方给 $`\int(\dot\theta^2+v^2\sin^2\theta)\ge4v`$。仅调节角度的时间形状无法去掉面积。
