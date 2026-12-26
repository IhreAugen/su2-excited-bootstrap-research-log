# 两个时刻的矩阵内积测到哪一部分物理谱

[短窗核](README.md) · [前缀导数](CONTROL.md) · [分数检查](kinetic.py) · [结果](kinetic.txt) · [实际路径计算](SAMPLE.md)

对三步开放线 $`P`$，[标量核](README.md)的第一非恒定项是二次项。设

```math
A_P(s,t)=P(t-s)\cdot P(t),\quad s\ge0 .
```

因为两端的顶点群在实四元数上给出标准的 $`SO(4)`$ 作用，两个向量张量的唯一不变量是度量。所以该二次项为

```math
\frac{1}{8w^2}\int_0^w\int_0^w
\operatorname{Cov}\big(P(-u)\cdot P(-v),P(t+u)\cdot P(t+v)\big)\,du\,dv .
```

以下求这个观测的短时间导数。取 $`N=3L^3`$，$`V=\sum_p W_p`$，$`h=\sum_e C_e`$，$`D=H-E_0`$。仍在原始时间单位。

## 1. 第二阶精确算符

取任意不重复边的路径，长 $`n`$。对其四个实分量 $`P_\alpha`$ 定义

```math
B_P(s)=\sum_{\alpha=0}^3 P_\alpha e^{-sD} P_\alpha,\qquad
\mu_n=3n/4 .
```

历史 $`A_P(s,0)`$ 的边界向量是 $`B_P(s)\Omega`$。记[沿各前缀输运的导数](CONTROL.md)之和为 $`X_a=X(T_a)`$，置

```math
K_P=-\frac14\sum_{a=1}^3 X_a^2.
```

每个分量的标架只依赖此前的边，故 $`X_a`$ 无散度，$`K_P`$ 非负，且在顶点规范群下不变。将 $`P`$ 作为二维辅助指标上的酉乘法算符，有

```math
B_P(s)=\tfrac12\operatorname{Tr}_2(Pe^{-sD}P^\dagger),\qquad
P D P^\dagger=D+\mu_n+\tfrac12\sum_a T_a X_a .
```

后一式由乘积法则给出，因 $`P(E P^\dagger)=-(E P)P^\dagger`$。取二阶导数，利用 $`\operatorname{Tr}T_a=0`$ 和 $`\operatorname{Tr}(T_a T_b)=-2\delta_{ab}`$，在光滑向量上得到

```math
B_P(0)=I,\qquad -B_P'(0)=D+\mu_n,\qquad
B_P''(0)=(D+\mu_n)^2+K_P.
\tag{1}
```

这是右导数。单边时 $`K_P=C_e`$。多边时还包含交叉项，不能把动能简单相加。

## 2. 对不立即返回的路径平均

以所有起点和第一步均匀，再从每个顶点的其余五条出边均匀选择下一步，不允许立刻返回。对 $`n=1,2,3`$，每条路径都没有重复边。上划线记对这些路径的平均。物理空间上有

```math
\overline{K_P}=\frac{\eta_n}{N}h,\qquad
\eta_n=n+2\sum_{d=1}^{n-1}(n-d)5^{-d},\qquad
(\eta_1,\eta_2,\eta_3)=(1,12/5,97/25).
\tag{2}
```

**证明。** 对一个光滑实向量 $`\psi`$，把有向边 $`e:v\to w`$ 的三个导数组成向量 $`a_e`$，左乘端在 $`v`$。记 $`R_e=\operatorname{Ad}U_e`$，则 $`a_{\bar e}=-R_e^{-1}a_e`$。设 $`g_v=\sum_{e:v\to}a_e`$。若 $`\psi`$ 满足 Gauss，则 $`g_v=0`$。给定已走到 $`w`$ 的最后一条边 $`e`$，下一步的平均导数转回 $`v`$ 为

```math
\frac15 R_e\sum_{f:w\to,\ f\ne\bar e}a_f
=\frac15(a_e+R_e g_w)=a_e/5 .
```

所以共同输运到根以后，间隔 $`d`$ 的两个导数内积平均等于单步平方平均乘 $`5^{-d}`$。每步在全部有向边上均匀，单步的积分平方平均除以 4 恰为 $`\langle h\rangle_\psi/N`$。展开 $`K_P`$ 的二次型并极化即得 (2)，因其保持物理空间。

对均匀真空，$`h\Omega=(E_0+rV)\Omega`$。把 (1) 作用于真空，平均再去真空分量便得到

```math
\overline{(I-P_\Omega)B_P(s)\Omega}
=\frac{\eta_n r s^2}{2N}(V-\langle V\rangle)\Omega+O_L(s^3).
\tag{3}
```

故对固定 $`t\ge0`$ 有

```math
\lim_{s\downarrow0}\frac{2N}{\eta_n s^2}
\operatorname{Cov}\!\left(\overline{A_P(s,0)},V(U_t)/N\right)
=\frac rN\operatorname{Cov}(V(U_0),V(U_t)).
\tag{4}
```

这里平均同时包含直线、折线等，不能把 $`97/25`$ 当成单独一条 $`xyz`$ 的系数。等式右边包含所有取向的总磁势，与[只改一个取向的响应](../neutral/KUBO.md)不同。只取二次项也未用到完整的非线性生成定理。

## 3. 为什么在时间圆周上还要计入规范荷

连续时间计算使用完整热迹，有限周长不在每个时刻投影到无荷空间。令 $`\langle\cdot\rangle_T`$ 为归一化热迹，$`k=\langle h\rangle_T/N`$。对给定的光滑实单位向量按上一节定义 $`a,g`$，再按热谱权求平均。定义

```math
j=\frac1{4N}\left\langle\sum_v |g_v|^2\right\rangle,\qquad
c=\frac1{4N}\left\langle\sum_{e:v\to w} g_v\cdot R_e g_w\right\rangle .
```

这里内层平方及配对包括 Haar 积分，外层才作热谱加权；$`j`$ 为所有顶点规范 Casimir 平均之和除以 $`N`$。两种方向的边都计入 $`c`$。有 $`|c|\le6j`$。用 (1) 在热迹中同时微分另一段长 $`T-s`$ 的半群，含 $`D`$ 的项相消，得到

```math
-\frac{d}{ds}\mathbb E_T\overline{A_P(s,0)}\bigg|_{0+}=\mu_n,
\quad
\frac{d^2}{ds^2}\mathbb E_T\overline{A_P(s,0)}\bigg|_{0+}
=\mu_n^2+\kappa_n ,
```

```math
\kappa_1=k,\qquad \kappa_2=(12k-j)/5,\qquad
\kappa_3=(97k-12j-c)/25.
\tag{5}
```

验证 (5) 时定义 $`(Ta)_e=R_e\sum_{f:w\to, f\ne\bar e}a_f/5`$。在全有向边的内积中，记 $`A=\sum_e |a_e|^2,G=\sum_v|g_v|^2,C=\sum_{e:v\to w}g_v\cdot R_e g_w`$。因 $`5(Ta)_e=a_e+R_e g_w`$，直接求和为

```math
\langle a,Ta\rangle=(A-G)/5,\qquad
\langle a,T^2 a\rangle=(A-2G-C)/25 .
```

第二个式子中，再走一步补全全部六条出边产生 $`-C`$，扣除回退产生 $`-G`$。除以 $`8N`$ 后第一项 $`A`$ 对应 $`k`$，其余两个量分别对应 $`j/2,c/2`$。这给出 (5)。[精确程序](kinetic.py)用有理四元数直接枚举 9,600 条三步路径，先测一般场，再测满足 Gauss 的场，见[输出](kinetic.txt)。

时间圆周上的有限差分除了 (5) 的规范荷，还受到更高时间导数影响。[数值检查](SAMPLE.md)把这些有限尺度与真空导数分开。

```bash
python3 -BOS kinetic.py
```
