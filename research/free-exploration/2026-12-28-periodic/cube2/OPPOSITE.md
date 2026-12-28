# 顶点两侧的对向漂移内积非正

[全频率应用](ANGLE.md) · [开时间核](../../2026-12-26-boundary/neutral/REFLECTION.md) · [六腿荷估计](../../2026-12-26-boundary/charged/README.md)

取三维均匀周期立方格 $`L\ge6,\ r\ge0`$，$`\Omega`$ 为实的归一化正真空，$`q=\Omega^2`$。在顶点 $`v`$ 把六条腿均指向外，负方向用相应正向变量的逆。令 $`D_{i,a}`$ 为从该顶点作用的左乘生成元，$`a=1,2,3`$ 对应单位球面正交标架。在第 $`i`$ 条腿上写
```math
h_i=(D_{i,a}\log q)_{a=1}^3,\quad
I=\mathbb E_q|h_i|^2,\quad
J=\mathbb E_q(h_i\cdot h_j)\ (i\perp j),\quad
K=\mathbb E_q(h_i\cdot h_{-i}) .
```

**命题。** 所有奇偶周期都有
```math
-I\le K\le0,\qquad -I/4\le J\le0,\qquad
\mathbb E_q |h_i-h_j|^2\le5I/2\quad(i\perp j).
```
最后一项原来由 Cauchy 给 $`3I`$。关键是先证明波函数作为实对称核半正定，然后将一阶导数的反对称性用于两条腿。仅用同一时刻密度的普通反射正性，无法直接把依赖全格的对数导数拆到两半。

## 1　先对开时间波函数分层

令 $`\Omega_T=e^{-TG}1`$。取过 $`v`$、垂直于 $`i`$ 轴的顶点反射面，固定该面全部切向边。反射把正侧边与负侧边一一对应，必要时在对应中取逆，保持 Haar 测度。从 $`v`$ 向两侧的变量使用完全相同的外向约定。

偶数周期中，对面的第二个顶点反射面也固定全部切向边。给定这两层的起始变量，$`\Omega_T`$ 是两半起始变量 $`x,y`$ 的实半正定核。确实，用从给定构型出发的独立自由 Brownian 运动和权 $`\exp\int_0^T rW`$ 表示它。条件于固定层的完整路径后，层内因子是正标量，其他权因子分成一半及其镜像。两侧路径积分给相同实函数的外积，再平均固定层路径。

奇数周期中，远侧反射面穿过一组互不共端点的法向边。先把这些边的起始值取成单位元。它们的路径 $`N_v(t)`$ 仍是独立的群 Brownian 运动。对侧切向层路径记 $`A,B`$，唯一横跨这道界面的相互作用给核
```math
\mathbb E_N\exp\left\{r\int_0^T\sum_{e=(v,w)}
 A_e(t)\cdot R_e(N(t))B_e(t)\,dt\right\},\quad
 R_e(N)z=N_v z N_w^{-1}.
```
这里的点积是四元数实内积。按插入次数展开，固定每个切向位置和时间 $`t_1\le\cdots\le t_k`$，所需矩阵为
```math
\mathbb E_N\bigotimes_{j=1}^k R_{e_j}(N(t_j)).
```
将各 $`N(t_j)`$ 写作从单位元出发的独立右增量的有序积。每个增量在一个后缀上同时作用，平均给该后缀表示的总 Casimir 的负指数，半正定。后缀嵌套，小后缀 Casimir 与该段上的总群作用及其余腿对易，故所有因子对易。起始值为单位元时没有初始 Haar 投影。所得矩阵半正定，展开的各项都是正核，有限时间绝对收敛。这一推导沿用[开时间传递](../../2026-12-26-boundary/neutral/REFLECTION.md)的增量论证。将两半路径分别按相同的核积分，并对近侧固定层路径取平均，仍得到起始变量 $`x,y`$ 的实半正定核。

原积分中远侧法向边的起始值可任意。条件于这些值，用一侧端点处的顶点规范变换逐条化为单位元，其他起始变量的 Haar 积分不变。变换不接触被微分的两腿，且 $`\Omega_T`$ 规范不变。因此在求下面的积分时，可使用刚证明的核正性。这里没有把整条法向路径固定成常数。

## 2　实反对称算符给出负号

对固定的层内变量，记上述核的算符为 $`A`$。它实对称、半正定、Hilbert–Schmidt。两侧外向腿上的同一个生成元记作 $`D`$。先将其换成有界的 $`D_\delta=(U_\delta-U_{-\delta})/(2\delta)`$，其中 $`U_\delta`$ 是相应的实平移。取实正交本征系 $`A=\sum_n\lambda_n|f_n\rangle\langle f_n|`$。由于 $`D_\delta^*=-D_\delta`$，
```math
\begin{aligned}
\langle D_{\delta,x} A,D_{\delta,y} A\rangle_{\rm HS}
&=\sum_{m,n}\lambda_m\lambda_n
\langle D_\delta f_m,f_n\rangle\langle f_m,D_\delta f_n\rangle\\ &=-\sum_{m,n}\lambda_m\lambda_n
|\langle D_\delta f_m,f_n\rangle|^2\le0 .
\end{aligned}
```
先对有限谱展开计算，再由 Hilbert–Schmidt 收敛通过极限。对固定层及其余变量积分，除以 $`\|\Omega_T\|^2`$。各有限格的热核严格正且预解紧，所以归一化 $`\Omega_T`$ 在 $`T\to\infty`$ 时按 $`L^2`$ 收敛到 $`\Omega`$。保持差商有界完成这一步，再以真空的一阶 Sobolev 正则性令 $`\delta\to0`$，便有
```math
K=4\sum_a\langle D_{i,a}\Omega,D_{-i,a}\Omega\rangle\le0.
```
同一证明也给出任意一对镜像实反对称算符的这个符号，只要它们分别作用于独立的半格变量，且固定远侧法向边的规范变换不影响它们。

最后，顶点规范不变性逐点给 $`\sum_i h_i=0`$，立方对称性给 $`I+4J+K=0`$，用 $`K\ge-I`$ 即证命题。此处的热极限只在固定格上使用。
