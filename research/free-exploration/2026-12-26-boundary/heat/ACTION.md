# 原格单通量下界的面积系数

[总览](README.md) · [基本热平均](BASE.md) · [微分 Gauss](DISSIPATION.md) · [识别截面](LABEL.md) · [有理上界](costs.txt)

本页在 $`L^3`$ 均匀周期格 $`r=1`$ 上取 $`n=L^2`$，$`\lambda=m_{100,L}`$。沿用基本证明的正负初态 $`u_\pm`$、磁面和 $`V_j`$ 与末端密度 $`p_j=\int\psi^2 dA_j`$。用 $`\bar w=L^{-1}\sum_j\langle\psi,V_j\psi\rangle`$。这里 $`\bar w`$ 已经包含每道截面的 $`2n`$ 张面。

## 1. 时间表

取光滑正初态 $`u`$，$`\|u\|_2=1`$，规范单态。设 $`K=G-E_0`$，$`g_t=e^{-tK}u`$，$`p=u^2`$，$`\rho_t=p_{s(t)}`$，这里 $`p_s`$ 只在当前截面上作辅助热平均。记

```math
F(t)=\int \rho_t\log(g_t/\sqrt{\rho_t}),\quad
a=3/2,\quad C=44/75,\quad
\eta=89/109,\quad\gamma=263/179 .
```

由[基本式 (15)](BASE.md)，对单态 $`\log(g_t/\sqrt{\rho_t})`$ 使用[一阶 Gauss](DISSIPATION.md)式 (1) 再配方。代入同页式 (6) 的总耗散，写 $`z=e^{-as}`$，$`y=1-z`$，$`x_s=k_A(p_s)/n=z\kappa/(1+Cy\kappa)`$。得到

```math
F'(t)\ge -\langle u,Ku\rangle-y\int p V_j
 + n\gamma\left[\kappa-
  (1+(\eta/\gamma)\dot s^2)\frac{z\kappa}{1+Cy\kappa}\right].
\tag{1}
```

每张被热平均改变的磁面恰经过两条不同的截面边，因此恰好乘 $`z`$。这里的 $`\kappa`$ 只用于此时刻的下界，可以未知。

取固定参数 $`b\ge0`$，令 $`z=\cos^2 x`$，并从 $`x=0`$ 走到 $`\pi/2`$，速度取

```math
\dot x=\frac a2\sqrt{\gamma/\eta}
     \sqrt{1+2b+b^2\sin^2x}.
```

直接求导，$`(1+(\eta/\gamma)\dot s^2)z=(1+by)^2`$。于是括号有不依赖 $`\kappa`$ 的下界，依据是

```math
\kappa-\frac{(1+by)^2\kappa}{1+Cy\kappa}
       +\frac{b^2y}{C}
=\frac{y(C\kappa-b)^2}{C(1+Cy\kappa)}\ge0 .
```

记真实传播时长为 $`T`$，$`J=2\int_0^T y(t)\,dt`$。各初值、各截面使用同一个 $`T`$。在终点 $`s\to\infty`$，两份密度变为同一个 $`p_j`$。按[基本证明第 4.3 节](BASE.md)作正则化，取极限，按所有截面平均，得到

```math
\boxed{\displaystyle
\log(T\lambda)\ge
  I-2T\lambda-J\left(\bar w+\frac{\gamma b^2}{C}n\right).}
\tag{2}
```

这里 $`I`$ 是从末端构型辨认被热平均截面的互信息。它带**正号**，因为在 Jensen 之前平均 $`\int p_j\log(G_+G_-/p_j)`$ 时，要先从混合密度的对数积分中减去 $`I`$。可取 [LABEL.md](LABEL.md) 的显式下界 $`I_L`$ 或直接取零。

## 2. 只用有理数向上控制时间和代价

令 $`T_0=\pi\sqrt{\eta/\gamma}/a`$。函数 $`f(y)=(1+2b+b^2y)^{-1/2}`$ 是凸的，在 $`[0,1]`$ 上用端点割线作上界。因均匀角度的 $`\sin^2 x,\sin^4 x`$ 平均为 $`1/2,3/8`$，有

```math
\begin{aligned}
T&\le T_0\left(\frac1{2\sqrt{1+2b}}+\frac1{2(1+b)}\right),\\ J&\le T_0\left(\frac1{4\sqrt{1+2b}}+\frac3{4(1+b)}\right).
\end{aligned}
\tag{3}
```

若 $`\bar w\le w_0 n+c\lambda/L`$，先把这个非负上界代入 (2)，再把 $`J,T`$ 换成上界 $`J_+,T_+`$。不能假定各个 $`\langle\psi,V_j\psi\rangle`$ 都非负。按下表选数，有

```math
T_+\lambda\exp\left[(2T_++cJ_+/L)\lambda\right]
 \ge \exp(I_L-Dn),\qquad D\ge J_+(w_0+\gamma b^2/C).
\tag{4}
```

| 适用条件 | $`w_0`$ | $`c`$ | $`b`$ | $`T_+`$ | $`J_+`$ | $`D`$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 只用手算，$`L\ge6`$ | 1.6 | 0 | 0.268 | 1.24555 | 1.238434 | 2.20427 |
| 定向六边星，$`L\ge6`$ | 0.92362936 | $`4/3`$ | 0.165 | 1.34701 | 1.343593 | **1.33260** |
| 大格压力，$`L\ge10^5`$ | 0.9102 | 2 | 0.165 | 1.34701 | 1.343593 | **1.31455** |

第一行在 $`\lambda\le1`$ 时使用[基本证明第 6.3 节](BASE.md)。若 $`\lambda\gt1`$，(4) 自动成立，因为 $`I_L\le\log L`$。第二行用[定向六边星](../membrane/STAR.md)的有理证书。第三行把[压力支撑式 (2)](../electric/PRESSURE.md)中含 $`x`$ 方向的面都取 $`d_p=1/2`$，其余为零，有 $`\lambda\ge L\bar w/2-0.4551 L^3`$。这些磁能上界均相对于同一个均匀格，能量比较时才改变系数。

写 $`Y=\exp(I_L-Dn)`$，按 $`T_+\lambda\ge Y`$ 与否分开，得到显式形式

```math
\lambda\ge \frac{Y}{T_+}
 \exp\left[-\left(2+\frac{c J_+}{LT_+}\right)Y\right].
\tag{5}
```

因为 $`I_L=\log L-o(1)`$，渐近下界为 $`(1-o(1))L e^{-D L^2}/T_+`$。面积损失仍在。如果要讨论全物理隙，还须对中性谱底作独立估计。

## 3. 哪些改动影响了指数

固定使用第二行的磁能输入。之前的[端点翻转](../membrane/FRAME.md)得到 3.17145。[密度热平均](BASE.md)保留已有一阶 Gauss 和线性 Fisher 耗散后得到 1.583。只再保留四次 Fisher 项，同一时间表可以取 $`\eta=9/11,\gamma=11/9,b=39/200`$，得到 1.443。继续对 Gauss 约束求导并利用邻点，得到表中的 1.33260。各数是经过单向取整的充分界，未声称最优。
