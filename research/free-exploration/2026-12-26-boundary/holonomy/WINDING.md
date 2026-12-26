# 耦合一处的真实绕行最低态及其直线谱权

[定理](README.md) · [通量排序及严格重叠](../flux/README.md) · [真实压力](../pressure/README.md) · [方格二阶矩](../pressure/SECOND.md) · [有理核验](winding.txt)

原三维周期立方格，$`r=1`$，$`L\ge58`$。令 $`P`$ 是一条沿第一轴直绕一次的半迹，$`m_{100,L}`$ 为相应单通量扇区的谱底减真空能，$`\Psi_x`$ 为归一最低向量。证明

```math
\boxed{\displaystyle
m_{100,L}\lt0.743 L,\qquad
0\lt|\langle\Psi_x,P\Omega\rangle|^2
\le \|\mathbf1_{[0,0.743L]}(K)P\Omega\|^2
\le e^{-3L/200000}.}
\tag{1}
```

这里 $`K=G-E_0`$，$`P\Omega`$ 未归一。对归一化的直线态，上界可再乘 $`4/(1-3(2/3)^L)`$。定理说明同一探针可以在每个有限体积严格读出最低能量，同时其谱权没有正的体积一致下界。

## 1. 把每一步朝周围四条三步路径转一点

将直线分成正向链路 $`X_j`$。对它的四张相邻基本面，用 $`Y_{j,l}`$ 表示从同一起点到同一终点的三步替代路径，方向取 $`W_{j,l}=X_j\cdot Y_{j,l}`$。令

```math
T_j=\sum_{l=1}^4Y_{j,l},\qquad
s_j=X_j\cdot T_j,\qquad
v_j=T_j-s_j X_j,\qquad
Z_j=\exp^{S^3}_{X_j}(\tau v_j),\quad \tau=1/50 .
```

用球面指数映射，即 $`Z_j=\cos u\,X_j+\tau\operatorname{sinc}(u)v_j`$，$`u=\tau|v_j|\le0.08`$，在零取连续值。定义试探半迹 $`F=\operatorname{Re}\prod_j Z_j`$。双端规范变换是四维正交变换，所以 $`Z_j`$ 与原链路同变。沿纵向切口的中心翻转恰使其中一个因子取负。横向中心翻转可选离开这条窄带的切口。因此 $`F\Omega`$ 属于目标扇区。没有改变 Hamiltonian。

给定全部非直线链路的整条路径，$`T_j`$ 已知，$`X_j`$ 彼此条件独立。先在有限开时间中估计，再送远两端。由[单边 Fourier 界](LOCAL.md)，

```math
\|\mathbb E\operatorname{Ad}_{X_j}\|\le\sqrt{\sqrt2-1}\lt0.644 .
```

从 $`X_j`$ 到 $`Z_j`$ 的球面距离至多 0.08，相应三维转动矩阵的差模至多 $`2\sin(0.08)\le0.16`$。故可取 $`\beta=0.804`$ 控制每个条件平均 $`\operatorname{Ad}_{Z_j}`$。因任意单位四元数 $`q`$ 满足 $`4(\operatorname{Re}q)^2=1+\operatorname{Tr}\operatorname{Ad}_q`$，得到

```math
\mathbb E F^2\ge(1-3\beta^L)/4 .
\tag{2}
```

## 2. 变形的梯度代价

固定 $`T_j`$，球面上 $`s_j`$ 的本征 Hessian 是 $`-s_j I`$。因此当 $`X_j`$ 沿单位向量变动时，指数映射的 Jacobi 场有初值为该向量、初始协变导数为 $`-\tau s_j`$ 倍该向量。分别平行和垂直于初速，终端倍率是

```math
1-\tau s_j,\qquad \cos u-\tau s_j\operatorname{sinc}(u).
```

这也可直接对球面指数公式求导。由于 $`|\tau s_j|,u\le0.08`$，第二个数非负且不超过第一个数。用 $`\cos u\le\operatorname{sinc}(u)\le1`$ 即可核对。于是 $`X_j`$ 的三方向导数平方和至多 $`3(1-\tau s_j)^2`$。

固定 $`X_j`$，初速变化引起的球面指数微分模至多一。对给定的 $`Y_{j,l}`$，其三条链路每一条的三个正交变化在 $`Y_{j,l}^\perp`$ 中构成正交单位基。再投影到 $`X_j^\perp`$ 的平方和为 $`2+W_{j,l}^2`$，故每条边的导数成本至多 $`\tau^2(2+W_{j,l}^2)`$。

每条三步替代路径有一条独用的纵边，另两条横边各被相邻两个纵向步使用。同一横边的两项用 $`|a+b|^2\le2|a|^2+2|b|^2`$，每条替代路径的总权是 $`1+2+2=5`$。对每个已拆开的导数项，再固定当前 $`X_j`$。若当前因子的导数是四元数 $`D`$，其余 $`L-1`$ 个因子仍条件独立。由 (2) 的同一字符公式，所得半迹导数平方的条件均值至多 $`|D|^2(1+3\beta^{L-1})/4`$，在 $`D=0`$ 时也成立。因此

```math
\mathbb E|\nabla F|^2\le
\frac{1+3\beta^{L-1}}4\sum_j
\mathbb E\left[3(1-\tau s_j)^2+
5\tau^2\sum_l(2+W_{j,l}^2)\right].
\tag{3}
```

## 3. 代入真实真空矩

用每面压力 $`P_L(r)`$，令 $`w=\langle W_p\rangle`$、$`z=\langle W_p^2\rangle`$。此前的[压力两点证书](../pressure/verify.txt)及[二阶矩证明](../pressure/SECOND.md)给出

```math
\begin{aligned}
w=P'_L(1)&\ge2(P_L(1)-P_L(1/2))\\ &\ge2(0.08185266-0.02538)=0.11294532,\\ z&\le0.37298082 .
\end{aligned}
```

四张面各自均值相同，$`\mathbb E s_j=4w`$，无需互相独立，$`\mathbb E s_j^2\le16z`$。真空变换后的 Dirichlet 型为梯度平方的四分之一。由 (2) 和 (3)，

```math
\frac{m_{100,L}}L\le
\frac{1+3\beta^{L-1}}{1-3\beta^L}
\left[\frac34-6\tau w+(10+17z)\tau^2\right].
\tag{4}
```

方括号至多 0.742982831176。前因子随 $`L`$ 递减，$`L=58`$ 时右侧小于 0.742999，在 60 时小于 0.742994。故获得 (1) 的上侧能量估计。若把共用横边的导数只计一次，(3) 将缺少交叉项，不能得到有效证书。

## 4. 同一能量范围内，直线只能有很小的权重

仍给定所有非直线链路路径，并固定时刻零的完整构型。直线各边在未来仍条件独立。在时刻 $`t\gt0`$，由固定起点的单边旋转，条件密度满足 $`-\nabla^2\log q\preceq C_t I`$，其中

```math
C_t=2\sqrt2\left(1+\coth(\sqrt2 t)\right).
```

具体地，在 $`[0,t]`$ 上转角权为 $`\sinh(\sqrt2 s)/\sinh(\sqrt2 t)`$，右侧取衰减指数。将两段代入[二阶路径变分](LOCAL.md)得到上述成本。对基本表示的均值模至多 $`(1+3/C_t)^{-1/2}`$，所以 $`L`$ 条边的半迹条件均值模至多 $`(1+3/C_t)^{-L/2}`$。按[短时间谱投影论证](SPECTRUM.md)，还可在右侧携带任意非直线链路函数 $`g`$，

```math
\|\mathbf 1_{[0,(3/4-\epsilon)L]}(K) P g\Omega\|^2
\le \exp\{L[(3/2-2\epsilon)t-\log(1+3/C_t)]\}\|g\Omega\|^2 .
```

因为 $`3/C_t=3(1-e^{-2\sqrt2 t})/(4\sqrt2)`$，用指数和对数的二阶界有

```math
\log(1+3/C_t)\ge\frac32t-
\left(\frac{3\sqrt2}2+\frac98\right)t^2\ge\frac32t-\frac{13}4t^2.
```

取 $`\epsilon=0.007,\ t=1/500`$，得 (1) 中的指数。严格非零来自[通量严格正性及唯一性](../flux/README.md)。此处指数所约束的是探针的重叠平方。变分部分只给通量能量的上界。
