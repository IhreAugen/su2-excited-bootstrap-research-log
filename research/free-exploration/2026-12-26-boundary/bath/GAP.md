# 时间记忆核的单边谱控制

[树的定义](README.md) · [向一般输入延拓](LOCAL.md) · [频率积分](RESPONSE.md) · [有理数验证](thresholds.py) · [结果](thresholds.txt)

以下是**辅助单边系统**的结论。令

```math
a=3/4,\quad m=13/20,\quad M=6/5,\quad b=3m,\qquad
J(u)=\theta\int_b^\infty e^{-\omega u}d\mu(\omega),
\qquad 0\le\theta\le1.
```

$`\mu`$ 为概率律，$`\int\omega\,d\mu\le3a`$，先取有限原子。赋予单边 Haar Brownian 路径权重 $`\exp(\int dt\int_0^\infty J(u)X(t)\cdot X(t+u)\,du)`$。取无限时间平稳极限。

**结论。** 在下述转子与谐振子的 Hamiltonian 中，同时变号的奇子空间距基态至少 $`m`$，偶子空间去基态后至少 $`M`$。故

```math
G(u)=\langle X(0)\cdot X(u)\rangle_J
=\int_m^\infty e^{-\lambda u}d\nu(\lambda),\quad
\nu(\mathbb R)=1,\quad \int\lambda\,d\nu=a.
\tag{1}
```

特别是 $`e^{-a u}\le G(u)\le e^{-mu}`$，而 $`G^3`$ 的谱律是三份卷积，输入条件闭合。

## 1. 引入谐振子只是计算这个核的办法

每个频率 $`\omega_k`$ 有四个独立谐振子，令 $`c_k^2=\theta\mu_k`$。真空能减零，记

```math
H=h+\sum_{k,i}\omega_k a_{ki}^\dagger a_{ki}-(C+C^\dagger),\qquad
h=-\Delta_{S^3}/4,\qquad C=\sum_{k,i}c_k X_i a_{ki}.
```

这里 $`X_i`$ 为球面坐标。用谐振子基态变换，每个 $`a+a^\dagger`$ 是方差一、协方差 $`e^{-\omega|t-s|}`$ 的平稳实高斯过程坐标。直接积分高斯源，所得指数为对称双积分的一半，正好等于上文向前时间积分。端点均取裸真空即给出只含时段内各对的配分函数。线性势在有限时长的指数可积，可由截断及高斯尾界取极限。有限个模式时，普通坐标表示中二次束缚控制线性项，算子有紧预解式，正热核给唯一正基态 $`\Omega`$。它在同时 $`O(4)`$ 作用下不变，特别是在全部坐标同时变号下为偶。有限时段两端送远即得此基态的过程。

设 $`q=\int(\omega+a)^{-1}d\mu`$。由 Jensen 和支撑，

```math
1/3\le q\le1/(b+a),\qquad E_0\le-\theta q .
\tag{2}
```

能量界用以 $`X`$ 为参数的实归一相干态，振幅 $`\alpha_{ki}=c_k X_i/(\omega_k+a)`$，转子边缘取 Haar。实相干态间内积为 $`e^{-\|\alpha-\beta\|^2/2}`$，故其球面导数平方和为 $`3\sum_k c_k^2/(\omega_k+a)^2`$。乘动能的 $`1/4`$，加上数算符期望与线性项，正好给 (2)。

## 2. 统一的数算符高阶估计

按谐振子总数 $`n`$ 分块。对给定 $`X`$，$`C`$ 是长度 $`\sqrt\theta`$ 的一个湮灭方向，故从 $`n`$ 到 $`n+1`$ 的范数至多 $`\sqrt{(n+1)\theta}`$，且

```math
\|C^\dagger f\|^2=\theta\|f\|^2+\|C f\|^2 .
```

对比较能 $`E\le M`$，从上向下消去高块时 $`n\ge4`$ 的 Schur 补至少为 $`n`$。事实上后一块至少 $`n+1`$ 给本块下界 $`nb-E-\theta\ge n`$。先对任意有限粒子核心上的二次型证明，不需要截断高态作为近似，最后由型稠密取极限。

球谐阶 $`l`$ 的能量为 $`l(l+2)/4`$，总奇偶为 $`(-1)^{l+n}`$。在偶空间中只删去裸常数乘振子真空这一维，以 $`E=M-\theta/3`$ 比较。各块依次只需

```math
\begin{aligned}
d_3&=3b+a-E-\theta,&
d_2&=2b-E-3\theta/d_3,\\ d_1&=b+a-E-2\theta/d_2,&
d_0&=2-E-\theta/d_1
\end{aligned}
```

为正。末块 $`l\ge2`$。由[分数核验](thresholds.txt)，全部为正。极小极大原理给出第二偶能级至少 $`M-\theta/3\ge E_0+M`$。删除的是裸真空，其与真正基态不必相同。

## 3. 奇空间必须保留频率信息

取 $`E=m-\theta q`$，

```math
h_3=3b-E-\theta,\quad h_2=2b+a-E-3\theta/h_3,\quad
x=E+\theta/h_2 .
```

$`h_3,h_2,a-E,b-x`$ 都为正。消去零粒子与两粒子以上的块，在单粒子向量 $`f`$ 上只需证明

```math
\langle f,(h+\omega-x) f\rangle
\ \ge\,
\langle C f,[(h_{\rm odd}-E)^{-1}+1/h_2] C f\rangle .
\tag{3}
```

这里已对 $`C^\dagger f`$ 用上一节的等式。括号中算子范数至多 $`(a-E)^{-1}+1/h_2`$。对另一因子，消去单粒子逆后，在奇谐空间上得

```math
C(h+\omega-x)^{-1}C^\dagger
=\theta\int\sum_i X_i (h_{\rm even}+\omega-x)^{-1} X_i\,d\mu .
```

其中 $`\sum_i X_i P_0 X_i=P_1/4`$，$`P_0,P_1`$ 为零次和一次球谐投影，因为 $`2X_i`$ 构成一次的正交归一基。其余偶谐能量至少 2。因此只需

```math
\theta\left(\frac1{a-E}+\frac1{h_2}\right)
\int\left[\frac{1/4}{\omega-x}+\frac{3/4}{\omega+2-x}\right]d\mu
\lt1 .
\tag{4}
```

若简单将两项的频率都换成下端 $`b`$，再将 $`q`$ 换成 $`1/3`$，上界可达 1.049676。要把 (2) 与 (4) 用在同一分布上。第一项用比值的上界，第二项对 $`y=1/(\omega+a)`$ 用 $`y/(1+(2-a-x)y)`$ 的凹性。由 $`x\lt2-a`$，积分上界为

```math
\frac{(b+a)q}{4(b-x)}+\frac{3q}{4[1+(2-a-x)q]} .
\tag{5}
```

[核验程序](thresholds.py)将 $`\theta,q`$ 各自的区间等分。每格把 $`E`$ 取成按两个左端计算的上界，在负的 Schur 项及前因子取 $`\theta`$ 的右端，(5) 再用 $`q`$ 右端。各项的单调方向由正分母逐步确定。20 等分时上界 1.005150，40 等分后至多 0.980003，得到 (3)。故奇能级至少 $`m-\theta q\ge E_0+m`$。

最后 $`X_i\Omega`$ 为奇，四个向量的谱测度之和给 (1)。总质量由 $`\sum_i X_i^2=1`$，一阶矩由基态变换得 $`\frac14\sum_i|\nabla X_i|^2=3/4`$。这一步使用完整转子，无有限模式或低自旋替代。
