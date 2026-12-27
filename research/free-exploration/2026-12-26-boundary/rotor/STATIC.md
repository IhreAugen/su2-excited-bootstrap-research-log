# 保留动能预算的单通量面积界

[总览](README.md) · [磁能支撑线](MAGNETIC.md) · [时变桥](MOVING.md) · [角度核验](angular.txt)

在原均匀三维格、连续虚时间、$`r=1`$、无外荷物理空间取 $`\lambda=m_{100,L}`$，$`n=L^2`$。记 $`I_L`$ 为[识别被平均截面的显式下界](../heat/LABEL.md)，可直接取零，也可用该页的 $`I_L=\log L-o(1)`$。

```math
\boxed{T_+\lambda e^{2T_+\lambda}\ge Y,\qquad
Y=e^{I_L-D n},\qquad \lambda\ge Ye^{-2Y}/T_+.}
\tag{1}
```

| 范围 | $`T_+`$ | $`D`$ |
| --- | ---: | ---: |
| $`L\ge6`$ | 2.126 | 1.098 |
| $`L\ge24`$ | 2.139 | 1.081 |

这给出单通量能量的有限体积下界。先前[定向星与辅助热平均](../heat/ACTION.md)给出的对应面积系数是 1.33260 和大格的 1.31455。这里改变了真实传播时间，比较实际能量下界时也要使用新前因子。

## 1. 一部分耗散用于补偿磁能

沿用[对 Gauss 约束取导数](../heat/DISSIPATION.md)的归一化。固定初始密度 $`p`$，$`p_s=e^{s\Delta_A/4}p`$，$`k_E(p)=\int p|\nabla_E\log p|^2/16`$，$`k`$ 计入所有动态边。记

```math
\begin{aligned}
x_s&=k_A(p_s)/n,\quad a=22/15,\quad C=46149688/47265625,\\ z&=e^{-as},\quad y=1-z,\quad y_m=1-e^{-3s/2}.
\end{aligned}
```

[球面配方](../heat/SPHERE.md)取 $`l=14/15,\ h=1.838`$ 得到 $`-x_s'\ge a x_s(1+Cx_s)`$。在给定末热时间 $`s`$ 后，唯一确定 $`\kappa\in[0,x_0]`$ 使

```math
x_s=\frac{z\kappa}{1+Cy\kappa}.
\tag{2}
```

取 $`0\le\theta\le1`$。下式也用于下一页的双层真实桥，后者只对中间顶点保持规范单态，或完全不要求单态。

```math
\frac{k(p)-k(p_s)}n
\ \ge\ (1-\theta)(x_0-\kappa)+\Gamma(\kappa-x_s),
\tag{3}
```

```math
\begin{aligned}
\Gamma_{\rm full} &=1+\frac{2}{4/(1+\theta/(4\theta+2))+5/6},\\ \Gamma_{\rm middle} &=1+\frac{1}{4/(1+\theta/(4\theta+1))+1},\\ \Gamma_{\rm free}&=1 .
\end{aligned}
```

**证明。** 先拆出所有 $`A`$ 输出的 $`1-\theta`$ 份额，其积分正是 $`(1-\theta)(x_0-x_s)`$。剩余每个有序二阶导的输入为 $`i\in A`$，输出边在 $`A`$ 上的权重为 $`\theta`$，其余为一。对角项的权重也为 $`\theta`$。

全格中，用[两圈端点的逐行计数](../heat/DISSIPATION.md)。在每个切向邻点，四条其他非 $`A`$ 边各给全权，平行的 $`A`$ 边两端平分 $`\theta`$。因此对切向腿的额外回收是 $`1/(4+2/\theta)`$，向外腿的 $`1/5`$ 不变。回到输入的两个端点，用 Cauchy 求出额外倍数 $`\Gamma_{\rm full}-1`$。双层桥中只在中间端点用约束。每个切向邻点的 $`A`$ 输出可给整份 $`\theta`$，额外回收为 $`1/(4+1/\theta)`$。向另一层的腿给全权，对应 $`\Gamma_{\rm middle}-1`$。$`\theta=0`$ 按连续性，或不在邻点回收。

剩余的每一行至少是对角项的 $`\Gamma-(1-\theta)`$ 倍。用球面配方，再从 (2) 倒推并积分，至少得到 $`[\Gamma-(1-\theta)](\kappa-x_s)`$。加回拆出的份额即为 (3)。这里 $`\theta`$ 针对给定的 $`s`$ 选定，在整个回溯区间保持不变，故没有 $`\theta'`$ 项。

## 2. 从正负两支到同一个密度

取规范单态光滑正初值 $`u`$，$`\|u\|_2=1`$，令 $`p=u^2`$。写 $`K=G-E_0`$，$`\rho_t=p_{s(t)}`$，$`g_t=e^{-tK}u`$，$`F(t)=\int\rho_t\log(g_t/\sqrt{\rho_t})`$。用[热平均基本式 (15)](../heat/BASE.md)与全格一阶 Gauss 常数 $`\eta=89/109`$ 配方，得到

```math
\frac{-F'(t)-\langle u,Ku\rangle}{n}
\le y_m\omega+\eta\dot s^2 x_s-\frac{k(p)-k(p_s)}n,\qquad
\omega=\int p V_A/n .
\tag{4}
```

磁势的系数是 $`y_m`$，它由面上两条法向边各自的 $`3/4`$ 衰减决定。选择一条[支撑线](MAGNETIC.md) $`\omega\le w_0+b x_0`$，令 $`\theta=1-b y_m`$。要求 $`\theta`$ 在上节的范围内。用 (3) 后，(4) 右端至多为

```math
w_0 y_m+(\Gamma+\eta\dot s^2)x_s-(\Gamma-b y_m)\kappa .
\tag{5}
```

写 $`R=y_m/y`$，$`\Gamma=\Gamma_{\rm full}`$。取非负参数 $`p_*`$，沿下述速度走，$`\varphi`$ 从 0 到 $`\pi/2`$，$`z=\cos^2\varphi`$。

```math
V=\Gamma-bR+2p_*\sqrt{\Gamma-b y_m}+p_*^2 y,\qquad
\dot s^2=\frac{yV}{\eta z},\qquad
dt=\frac{2\sqrt\eta}{a\sqrt V}\,d\varphi .
\tag{6}
```

记 $`G_0=\sqrt{\Gamma-b y_m}`$，则 $`z(\Gamma+\eta\dot s^2)=(G_0+p_* y)^2`$。由 (2) 完全配方，

```math
(\Gamma+\eta\dot s^2)x_s-G_0^2\kappa
=\frac{p_*^2 y}{C}-
\frac{y(CG_0\kappa-p_*)^2}{C(1+Cy\kappa)} .
```

因此 $`T=\int dt`$，$`D_{\rm point}=2\int(w_0 y_m+p_*^2y/C)dt`$ 已给 (1) 的一组常数。

还可先积完 (4) 的磁能项和 $`x_0`$ 项，再选支撑线。静态初态使 $`\omega,x_0`$ 在积分中都是常数。保持 (6) 和 (3) 的 $`\theta`$ 不变，定义

```math
J=\int y_m\,dt,\qquad B=\int b y_m\,dt,\qquad
D=2\left[Jw_0(B/J)+\int p_*^2 y/C\,dt\right].
\tag{7}
```

$`w_0(B/J)`$ 由表中 $`k=54,55`$ 的两条支撑线作凸组合，使合成斜率恰为 $`B/J`$。因为 $`J\omega-Bx_0\le Jw_0(B/J)`$，它直接代替逐时积分的第一项。这个改进不用于时变桥。

最后分别取 $`u`$ 为单通量最低实态正负部分的归一化，先按[原证明](../heat/BASE.md)用正光滑单态逼近。极限中两份能量均为 $`\lambda`$。每层热平均至 Haar 后两支平方密度相同，因为整层取负交换两支。对 $`L`$ 层的末密度取等权平均，按[末端 Jensen 比较](../heat/ACTION.md)得到

```math
\log(T\lambda)\ge I-2T\lambda-Dn .
```

对 $`\lambda\le1`$ 取 $`I\ge I_L`$，其余情形直接比较 (1) 两边。提高 $`T`$ 的左边常数至 $`T_+`$ 只放宽不等式。最后一条显式下界来自 $`T_+\lambda\ge Y`$ 与 $`T_+\lambda\lt Y`$ 的分情况讨论。

## 3. 选参和复算

[时间表脚本](times.py)取 $`u_0=e^{-s/30}`$，$`x=\sqrt{1-u_0}`$，$`S_k(u_0)=\sum_{i=0}^{k-1}u_0^i`$。于是

```math
z=u_0^{44},\quad y_m=1-u_0^{45},\quad
R=1+z/S_{44},\qquad
dt=\frac{88\sqrt\eta}{a}\frac{u_0^{21}\,dx}{\sqrt{S_{44}V}} .
```

在 $`x_i=(i/16384)^2`$ 的格上取单元常数。$`j=\lfloor 1000\,z(x_{i+1})\rfloor`$，$`k=48+\lfloor(26j+500)/1000\rfloor`$，$`p_*=0.294+0.000032j`$。程序先将 $`z`$ 向下截到 $`10^{-16}`$ 再作千分位取整，整数尺度相容，结果相同。$`z/S_{44}`$ 随 $`u_0`$ 单调递增，其倒数是负幂之和。区间端点用整数幂和整数平方根，按[定点算术](interval.py)外包，乘法只允许非负因子。$`V`$ 在每段都有严格正下界。

[记录](times.txt)的 `static` 和 `joint` 分别给 (5) 与 (7) 的积分结果。时间和面积系数各列出下、上界，均放大 $`10^{10}`$。下列系数向上取整。

| 范围 | $`T_+`$ | $`D_{\rm point}`$ | $`D`$ |
| --- | ---: | ---: | ---: |
| $`L\ge6`$ | 2.126 | 1.105 | 1.098 |
| $`L\ge24`$ | 2.139 | 1.089 | 1.081 |

[角度核验](angular.py)恢复相同单元的参数，在等距 $`\varphi`$ 上计算速度和极值点，再把极值点代回未简化的表达式。该步是浮点检查，结论只用有理区间。
