# 共边双方格的整段时间关联

[研究记录](../../../2026-12-26-boundary.md) · [切面分解](../SEPARATOR.md) · [单面](../innovations/TILT.md) · [常数推导](ESTIMATES.md) · [分数计算](energy.txt) · [独立复核](audit.txt)

**定理。** 取两个同平面、共用一条边的相邻基本面，七条边活动，其余边给它们的线性磁场分别相消。设两面的共同耦合为任意分段连续 $`0\le r(t)\le1`$。时间两端自由，任意时长。两边各看自己不含公共边的三条完整路径，最大相关满足

```math
\rho\le 0.4812155\lt1/2 .
```

条件相消场可在[原模型](../../2026-12-26-gap/DRIFT.md)中实现。在外部每个碰到活动边的面，只有一条活动边。用它的对边指定系数，其余边取单位元。这些对边互不冲突且只用于各自的外面。给公共边的两个外面用相反单位元，给六条其他边各用三个三次单位根，按方向取逆即可。取 $`r=1`$ 时七边及外面耦合均是原值。这里处理了这一种外部，未控制任意外部或整张切面。

## 1. 从七条边到三个转子

记公共边为 $`z`$，另两侧沿相同端点次序绕行得到三边积 $`x,y`$。独立 Haar 初态下，这三个变量独立，原始生成元分别为 $`\Delta/4,3\Delta/4,3\Delta/4`$。每条边的 Casimir 作用在乘积上都给同一个单位三球面 Laplace 算子的一份，逆元不改变它。磁势只有 $`r(z\cdot x+z\cdot y)`$。给定积路径后，三条边的剩余条件分布只依赖本侧积路径，两侧独立。因此原最大相关恰好等于 $`x,y`$ 两条积路径的最大相关。

把时间改成原时长的一半。在下文的时间单位下，三个自由生成元为 $`a_i\Delta_i/2`$，$`(a_z,a_x,a_y)=(1,3,3)`$，磁倾斜为

```math
\exp\left(2\int_0^T r(t)z_t\cdot(x_t+y_t)\,dt\right).
```

给定整条 $`z`$ 后，$`x,y`$ 是条件独立的受迫转子。我们将分别证明

```math
\begin{aligned}
\operatorname{Var}\left(\int v_t\cdot x_t\,dt\ \middle|\ z\right)
&\le \chi\int |v_t|^2\,dt,\qquad \chi\le0.1269861,\\ \eta^2\operatorname{Var}F(z)&\le\mathbb E\int |D_t F|^2\,dt,\qquad
\eta=37/50 .
\end{aligned}
\tag{1}
```

第一行对任意确定系数和每条 $`z`$ 成立。第二行是公共路径**实际边缘**上的 Poincaré 不等式，$`D_t`$ 是球面切空间的时间积分梯度。在 $`F=G(\int h_j(t,z_t)\,dt:1\le j\le k)`$ 上，$`D_tF=\sum_j G_j\nabla h_j(t,z_t)`$，$`G_j`$ 为偏导。

对有界路径函数 $`f(x)`$，令 $`F(z)=\mathbb E[f\mid z]`$。对分子分母微分有

```math
D_tF=2r(t)\operatorname{Cov}(f,P_{z_t}x_t\mid z),\qquad
P_z=I-zz^{\mathsf T}.
```

向任意单位时间平方可积函数测试，用 (1) 第一行及 Cauchy–Schwarz，得 $`\int |D_tF|^2\,dt\le4\chi\operatorname{Var}(f\mid z)`$。这里第二行也适用于这个条件期望。固定有限时长，用有限条独立参考路径对分子分母作样本均值，所得商属于上述积分函数类。分母有一致正下界，分子、分母及其梯度都一致有界。由均方收敛可在函数和积分梯度上同时取极限。连续时间系数可先用分段光滑函数逼近。

代入方差分解并交换两侧，最后用给定 $`z`$ 的条件独立性，得到

```math
\frac{\operatorname{Var}F}{\operatorname{Var}f}
\le\frac{4\chi}{\eta^2+4\chi},\qquad
\rho(x,y)\le\frac{4\chi}{\eta^2+4\chi}.
\tag{2}
```

取闭包推广到平方可积函数。常数用未舍入的分数代入。

## 2. 受迫转子的条件响应

固定 $`z`$ 后将时间再乘 3，受迫热方程变成 $`\Delta/2+h(t)\cdot x`$，$`|h|\le2/3`$。使用[指数重心分解第 1、2 节](../innovations/TILT.md)，过去和未来的消息各可写成

```math
c\,e^{b_j\cdot x} w_j,\qquad |b_j|\le b,\qquad
|w_j-1|\le\delta,\qquad \|w_j-1\|_{2,\mathrm{Haar}}\le\delta/3.
```

这里 $`b=565523723/1250000000`$，$`\delta=5376523453/250000000000`$。最后一个不等式来自程序计算的 $`\delta`$ 是各球谐模长上界乘 $`n+1`$ 之和，而余项从 $`n=2`$ 开始。两消息相乘，故单时刻的梯度型谱隙至少为 $`3/D`$，$`D=((1+\delta)/(1-\delta))^2`$。

对三球面密度 $`\mu\propto e^{u\cdot x}`$，记 $`B=|u|`$，配分函数为

```math
Z(B)=\sum_{k\ge0}\frac{(B^2/4)^k}{k!(k+1)!}.
```

均值是 $`u Z'(B)/(B Z(B))`$。系数比 $`Z'(B)/(B Z(B))`$ 是以级数各项为权对 $`1/(2k+4)`$ 的平均，随 $`B`$ 不增，且至多 $`1/4`$。微分该均值说明所有单位方向的方差至多 $`1/4`$。若 $`B\le2b`$，对单位方向坐标 $`s`$ 还有

```math
\mathbb E_\mu (s-\mathbb E_\mu s)^4
\le M_4=\cosh(2b)/8+6(b/2)^2(1/4+(b/2)^2).
```

因为 $`\mathbb E_\mu s`$ 和 $`\mathbb E_\mu s^3`$ 同号（反射该坐标后相减），四次原点矩由偶化密度与 Haar 四次矩得到。对照指数密度，乘子 $`w_1w_2`$ 与 1 的平方平均根差至多 $`t=(2+\delta)e^b\delta/3`$。归一化后密度比的标准差至多 $`t/(1-t)`$。所以实际单时刻方差至多

```math
v_*=\tfrac14+\frac{t\sqrt{M_4}}{1-t}.
```

回到 (1) 的时间单位，带权动能为单球面梯度型的 $`3/2`$ 倍。用[时变源的积分不等式](../charged/README.md)第 2 节，得 $`\chi\le4 D v_*/9`$。这个常数比只用密度比得到的 $`D^2/9`$ 更小。

## 3. 公共路径边缘的能量估计

现在计算 (1) 第二行。负时间添自由准备段，把所有磁耦合置零。令 $`\Phi=\log u`$，其中 $`u`$ 是**三个转子共同传播**的未来权重。完整正向过程生成元为

```math
L_t=\sum_i a_i(\Delta_i/2+\nabla_i\Phi\cdot\nabla_i).
```

对第一节给出的光滑积分函数 $`F(z)`$，全信息条件期望鞅 $`m`$ 是当前三转子与过去积累量 $`B_j=\int_0^t h_j(s,z_s)\,ds`$ 的函数，准备时间内积累量为零。在固定积累量下写 $`A=\nabla_z m,\ V=\nabla_{x,y}m`$，用 $`f`$ 下标统称快变量 $`(x,y)`$。以下 $`\|\cdot\|`$ 含期望及时间积分。鞅等距给出

```math
\operatorname{Var}F=\|A\|^2+3\|V\|^2 .
```

对 $`(|A|^2+3|V|^2)/2`$ 用 Bochner 公式。末端固定积累量时梯度为零，初端贡献被减去。对积累量求导时 $`\partial_{B_j}m=\mathbb E_t G_j`$，故源项取期望后为 $`A\cdot D_t F`$ 的期望。结果为

```math
\begin{aligned}
\mathbb E\int\Big[&
\tfrac12|H_{zz}m|^2+3|\nabla_f A|^2+|A|^2-H_{zz}\Phi(A,A)\\ &+9\big(\tfrac12|H_{ff}m|^2+|V|^2-H_{ff}\Phi(V,V)\big)
-6H_{zf}\Phi(A,V)\Big]dt\\ &\le\mathbb E\int A\cdot D_t F\,dt .
\end{aligned}
\tag{3}
```

这里 $`H_{ij}`$ 为协变 Hessian 分块。两种次序的混合 Hessian 平方合起来系数为 3，混合漂移项系数为 $`-6`$。

给定截至此时的 $`z`$ 过去，快变量的条件密度为

```math
q(x,y)\propto l_1(x)l_2(y)\exp\Phi(z,x,y).
```

其中两条 $`l_j`$ 是第 2 节的受迫过去消息，未来仍同时积分三者。[常数检验](ESTIMATES.md)证明下列两式对每个过去都成立。第一式对任意快变量梯度 $`V`$ 成立，第二式对任意取值于 $`T_z S^3`$ 的光滑函数 $`A(x,y)`$ 成立，$`d_0\ge1.2854`$、$`d=d_0-\eta/6`$。

```math
\begin{aligned}
\mathbb E_q\left[\tfrac12|\nabla_f V|^2+|V|^2-H_{ff}\Phi(V,V)\right]
&\ge d_0\mathbb E_q|V|^2,\\ 3\mathbb E_q|\nabla_f A|^2+(1-\eta)\mathbb E_q|A|^2
&\ge\mathbb E_q\langle A,\mathcal B A\rangle,\\ \mathcal B&=H_{zz}\Phi+d^{-1}H_{zf}\Phi H_{fz}\Phi .
\end{aligned}
\tag{4}
```

从 (3) 左侧扣除 $`\eta(\|A\|^2+\tfrac32\|V\|^2)`$。丢弃第一项，余下的 $`9d|V|^2-6H_{zf}\Phi(A,V)`$ 配方后正好损失 (4) 中的乘积项。因此

```math
\eta\big(\|A\|^2+\tfrac32\|V\|^2\big)
\le\|A\|\|DF\|.
```

左侧至少 $`\eta\|A\|\sqrt{\operatorname{Var}F}`$，完成 (1) 和定理。准备时间趋于无穷时鞅起点方差消失，理由同[单方格](../innovations/README.md)。

## 4. 在真正的切面上还缺什么

(2) 的方差分解也适用于整张切面。给定切面路径时，若两个半盒的**穿界力**分别有条件协方差算子上界 $`c_L,c_R`$（包含磁系数和球面投影），切面边缘具有 (1) 第二行的常数 $`\eta`$，则两侧的最大相关至多

```math
\sqrt{\frac{c_L c_R}{(\eta^2+c_L)(\eta^2+c_R)}} .
```

必须在给定整条切面路径的半盒上测量这两个响应，并在两半都积分后测量切面 Poincaré 常数。[斜切面的无条件估计](../charged/README.md)解释了切开和恢复耦合的区别。上述三项在完整空间几何上尚未同时得到。

## 复算

```bash
python3 -B -S -O energy.py
python3 -B -S -O audit.py
# 可选，用 NumPy 重新提出一个盒；第二条命令验证提供的候选
python3 -B propose.py 12 /tmp/su2-book-candidate.json
python3 -B -S -O message.py /tmp/su2-book-candidate.json
```

[原候选](coefficients.json)直接由 [propose.py](propose.py) 得到。验证程序不要求在其他硬件上浮点迭代逐位相同。
