# 磁势和时间路径的中点公式

[二阶导数](KINETIC.md) · [三阶矩](CUBIC.md) · [路径测量](SAMPLE.md)

记 $`A_n(s)`$ 为不立即返回的所有 $`n`$ 步路径的平均，两端相隔 $`s`$。给它标记的时间为**两端的中点**。定义

```math
\begin{aligned}
a_n&=\frac{3\mu_n-n+\beta_n}{3}+\frac12,
&(\beta_1,\beta_2,\beta_3)&=(0,2/3,144/97),\\ B_n(s)&=\frac{2e^{a_ns}}{\eta_n s^2}
 \left(A_n(s)-e^{-\mu_ns}\right),
&v&=V/N .
\end{aligned}
```

这个 $`B_n`$ 是路径上的实信号，区别于[前页的传播算符](KINETIC.md) $`B_P`$。用 $`g\ge0`$ 表示两个观测段间未被占用的时间。记 $`C(t)=N\operatorname{Cov}(v(0),v(t))`$。在真空中，指定原点为左段的右端，就有

```math
\begin{aligned}
N\operatorname{Cov}(B_n(s),v(g))&=rC(g+s/2)+O_L(s^2),\\ N\operatorname{Cov}(B_n(s),B_m(s))&=r^2 C(g+s)+O_L(s^2).
\end{aligned}
\tag{1}
```

第二行右段从 $`g`$ 开始。这对每个固定格和所有 $`g\ge0`$ 成立。系数由算符推导，不用样本拟合。选指数是为保留正重标，换成 $`1+a_ns`$ 也有同一阶精度。它不含关于 $`s`$ 较大时误差仍小的保证。

## 1. 先算插入算符

取任意常数 $`E_*`$，令 $`D=H-E_*`$。在光滑向量上写 $`\overline{B_P(s)}=\sum_{q=0}^3(-s)^q M_q/q!+O(s^4)`$，其中 $`B_P(s)=\sum_\alpha P_\alpha e^{-sD}P_\alpha`$。相应地记 $`\mathcal K_n=\overline{K_P}`$。从[三次展开](CUBIC.md)保留两端未消去的 $`D`$，得

```math
\begin{aligned}
M_1&=D+\mu_n,\qquad M_2=(D+\mu_n)^2+\mathcal K_n,\\ M_3&=(D+\mu_n)^3+\tfrac32\{D,\mathcal K_n\}
 +(3\mu_n-n)\mathcal K_n+\mathcal B_n+\tfrac32r\eta_n v .
\end{aligned}
\tag{2}
```

这里 $`\mathcal B_n`$ 是前页动能二次型 $`b_n`$ 对应的算符，即按原式将 $`k,j,c`$ 换成对应的二次型。证明中需用

```math
RDR=\tfrac12\{D,R^2\}+\tfrac12[R,[D,R]] .
```

原来 $`DR^2+R^2D`$ 的系数为 1，合起来正好是 $`3/2`$。路径反向及不立即返回求和都给出任意实光滑向量的二次型等式，实极化后复线性延拓。故 (2) 也适用于不同能量之间的矩阵元。

物理空间上有 $`\mathcal K_n=\eta_n h/N`$ 和 $`\mathcal B_n=\eta_n\beta_n h/N`$。常数观测在同一段上用 $`e^{-sD}`$ 表示。对 $`s`$ 从右趋零，(2) 给出 $`B_n(s)`$ 的插入算符

```math
\begin{aligned}
\mathcal I_n(s)
&=\frac{2e^{a_ns}}{\eta_n s^2}
 \left(\overline{B_P(s)}-e^{-s(\mu_n+D)}\right)\\ &=\frac hN-\frac{s}{2}\{D,h/N\}+\frac{s}{2N} H+O(s^2)\\ &=e^{-sD/2}\left(rv+(1+s/2)H/N\right)e^{-sD/2}+O(s^2).
\end{aligned}
\tag{3}
```

余项指作用于每一个固定光滑向量的范数。有限体积热算符的正时间平滑性和谱定理给原展开的四阶余项界，乘法矩阵元光滑。取 $`E_*=E_0`$、作用于真空再去常数，得到 $`r e^{-sD/2}(v-\langle v\rangle)\Omega+O_L(s^2)`$。中间传播 $`e^{-gD}`$ 收缩，故得 (1)，不需要在任意两个无界测试之间控制算符范数。

## 2. 有限周长下如何消掉额外项

取完整运动学热迹，$`T`$ 固定。$`J_g=\sum_v C^{\rm gauge}_v`$ 与 $`H`$ 对易。按[热迹二阶式](KINETIC.md)和前页，

```math
\mathcal K_1=h/N,\quad \mathcal B_1=0,\qquad
\mathcal K_2=(12h-J_g)/(5N),\quad
\mathcal B_2=(8h+J_g)/(5N).
```

故在单边上 (3) 不用物理投影。对二步，在 (3) 最后一行的左右热算符之间需要再加

```math
-\left(1+\frac{19}{18}s\right)\frac{J_g}{12N}.
\tag{4}
```

确实，$`J_g`$ 的相对系数是 $`1+s(a_2-(3\mu_2-2-1)/3)=1+19s/18`$。三步则还有相邻顶点间带链路输运的电荷交叉项，不由 $`[H,J_g]=0`$ 消去。

(3)、(4) 中的 $`H,J_g`$ 都是守恒量，与任意另一观测的平稳关联不依赖间隔。故对于 $`n,m\in\{1,2\}`$，若在 (1) 两边各自取两个不同间隔 $`g,g'`$ 的差，结论在完整时间圆周上仍然成立，$`C`$ 换成同一热迹的磁势协方差，余项为 $`O_{L,T}(s^2)`$。为使此处余项可积，只需 $`g,g'\ge0`$ 并且另一条未占用弧有固定正下界。事实上可在长弧插入本征基，把正的热权留在初态一侧。短弧 Taylor 余项在任一固定整数阶图范数中由常数乘初态移正能量的某一固定次幂控制，因插入光滑、半群在图范数中收缩，且椭圆图范数与相应 Sobolev 范数等价。长弧热权使求和收敛。这个论证不需要把反向热算符作用于一般向量。

例子是取 $`s=1/4`$、$`g=0,g'=3/8`$，混合项应比较 $`C(1/8)-C(1/2)`$，自相关比较 $`C(1/4)-C(5/8)`$。需要同时测到相应的两个磁势间隔。[实验](SAMPLE.md)只使用原始网格已有的时差，不对数据作指数插值。

对于有限时长的小样本，段内平均的方差含直接 Brownian 噪声，乘 $`s^{-2}`$ 后会增强。公式 (1) 只用于**不重叠**区间之间的期望，不能将 $`B_n(s)`$ 视作沿每条样本轨迹逐点趋于磁势。
