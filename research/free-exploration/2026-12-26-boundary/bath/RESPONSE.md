# 保留时间频率的跨界响应

[定义](README.md) · [单边谱](GAP.md) · [解析步骤](LOCAL.md) · [计算](thresholds.py) · [常数](thresholds.txt)

所有推导中的 $`X`$ 均服从单边核的平稳过程。记 $`m=13/20,\ M=6/5,\ a=3/4`$，令

```math
R(u,v;t)=\operatorname{Cov}(K_{0,u},K_{t,v}),\qquad
Y(u,v;t)=e^{-m(u+v)}R(u,v;t).
```

以第一变量的起点为输出，第二起点为输入，对时间作卷积、对正长度积分。$`R`$ 是归一化单边标记对记忆核的导数。可先在有限时段求导，再用[局部解析性](LOCAL.md)取极限。以下估计对任意满足[输入条件](GAP.md)的定常单边核成立。

## 1. 为什么只需要对角长度

固定任意有限个长度，$`K_{t,u}`$ 为平稳实信号，时间协方差矩阵的 Fourier 变换半正定。具体地，对有限长窗口内作复指数积分的方差除以窗口长，窗口趋大时由时间可积性得到该矩阵的二次型。时间可积性来自分开区间间的偶隙 $`M`$。由二阶主子式，对于每个时间频率 $`\xi`$，

```math
|\widehat Y(u,v;\xi)|\le
\sqrt{\widehat Y(u,u;\xi)\widehat Y(v,v;\xi)} .
```

因此其长度算子二范数至多为对角积分。全时间作 Plancherel，周期时用 Fourier 级数，零频时普通的定常响应也服从此界。这一步不需要逐时间的协方差非负。

同长区间的滞后 $`0\le t\le u`$，用单个 $`K_{0,u}`$ 的方差。向量 $`(X_i X_j\Omega)_{ij}`$ 为偶，总模平方 1，基态投影模平方 $`\sum_{i,j}(\delta_{ij}/4)^2=1/4`$。由偶隙及 Jensen，

```math
|R(u,u;t)|\le\tfrac14+\tfrac34e^{-M u}-e^{-2a u}.
```

滞后 $`t\ge u`$，令 $`D=H-E_0`$。区间末端的向量 $`F_u=\sum_i X_i e^{-uD}X_i\Omega`$，沿中间空隙用去基态的偶传播。向量乘法的伴随为压缩，故

```math
\begin{aligned}
|R(u,u;t)|&\le e^{-M(t-u)}\big(\|F_u\|^2-G(u)^2\big),\\ \|F_u\|^2-G(u)^2&\le G(2u)-G(u)^2\\ &\le G(u)(e^{-mu}-G(u))\le e^{-2mu}-e^{-(m+a)u}.
\end{aligned}
```

正负滞后相同。将两段积分，再对长度带 $`e^{-2mu}`$ 积分，得

```math
\begin{aligned}
T&=2\left(\frac1{16m^2}+\frac{3/4}{(2m+M)^2}
-\frac1{(2m+2a)^2}\right)
+\frac2M\left(\frac1{4m}-\frac1{3m+a}\right),\\ \|Y\|&\le T,\qquad 3T=\frac{10212257}{11179350}\lt0.914 .
\end{aligned}
\tag{1}
```

## 2. 真正的不动点

考虑定常单边方程 $`G\mapsto G_{r^2G^3}`$。定义域取支撑在 $`[m,\infty)`$ 且一阶矩至多 $`a`$ 的概率律的 Laplace 变换。它在 $`\|e^{-mu}G\|_2`$ 中完备。事实上概率律紧，任一弱极限保留约束，支配收敛给出范数收敛，Laplace 变换唯一。它是凸集，由[谱引理](GAP.md)及[局部延拓](LOCAL.md)映回自身。

两输入之间线性插值，每一点满足同样的谱条件。对变化量写 $`h=e^{-mu}\delta G`$。输出在同一坐标上给

```math
Y\,\big(3r^2 e^{2mu}G(u)^2 h\big).
```

括号内的乘法范数至多 3。沿插值积分，得到全局收缩因子 $`3T`$，故 (3) 有唯一解，自由谱出发的反复迭代收敛。考虑全格各边不同的扰动时，矩阵的行、列绝对和都仍至多 3，下一节给出精确式子。

## 3. 空间与时间加权

令 $`\eta=1/1000`$。时间起点乘 $`e^{\eta t}`$ 或其倒数。对 $`Y`$ 相对于未加权算子的改变量，用 $`|e^{\pm\eta t}-1|\le\eta |t| e^{\eta|t|}`$。重叠区间有 $`|R|\le1`$，不交区间有 $`|R|\le e^{-M l}`$，其中 $`l`$ 为间距。记 $`s=u+v,\ y=M-\eta`$。对滞后用绝对积分，除去 $`\eta e^{-ms}`$，上界为

```math
e^{\eta s}\left(s^2+\frac{2s}{y}+\frac2{y^2}\right).
```

重叠部分的滞后范围长 $`s`$，外侧两条射线上用 $`|t|\le s+l`$。对时间用卷积不等式，长度用 Hilbert–Schmidt 范数。于是改变量小于 $`8\eta`$，因为

```math
\int_0^\infty s e^{-2(m-\eta)s}
 \left(s^2+\frac{2s}y+\frac2{y^2}\right)^2 ds
\lt64 .
```

故时间加权下 $`\|Y\|\le k=5/16`$，余量 $`k-T-8\eta=3169/1341522000\gt0`$。

在空间取基本面和实边的二部关联图距离，给每一步乘 $`z=101/100`$。可从输入面集起算距离。设外源变化为 $`h_p(t)`$。令 $`U_e(t,u)=e^{-mu}\delta G_e(t,u)`$。对[生成规则](README.md)线性化，得

```math
\begin{aligned}
U&=Y(Bh+A U),\qquad \delta M=C h+B^* U,\\ (Bh)_e(t,u)&=\tfrac14 r e^{mu}G(u)^3
\sum_{p\ni e}[h_p(t)+h_p(t+u)],\\ (AU)_e(t,u)&=\tfrac14 r^2 e^{2mu}G(u)^2
\sum_{p\ni e}\sum_{b\in p\setminus\{e\}} U_b(t,u),\\ (Ch)_p(t)&=\tfrac14\int_\mathbb R G(|v|)^4 h_p(t+v)\,dv .
\end{aligned}
```

$`B^*`$ 按原始未加权的时间、长度和空间计数测度取伴随，可直接把变化的第一端和第二端分开检验。在上述两种权重同时作用下，写下标 $`w`$ 表示共轭以后的算子。每边四面、每面四边，故

```math
\|A_w\|\le3z^2,\qquad
\|B_w\|^2,\|(B^*)_w\|^2\le\frac{4z^2}{2(2m-\eta)},\qquad
\|C_w\|\le\frac1{2(4m-\eta)}.
```

第一式用行列和，第二式用面边关联矩阵范数至多 4、每次平移代价至多 $`e^{\eta u}`$、再积长度平方。对伴随用反向权重得同一界。第三式直接积指数。于是

```math
3z^2 k=\frac{30603}{32000}\lt1,
```

```math
\left\|\left(C+B^*(I-YA)^{-1}Y B\right)_w\right\|
\le\frac1{2(4m-\eta)}
+\frac{4z^2 k}{2(2m-\eta)(1-3z^2 k)}
\lt12.
```

可先对有限次 Neumann 和用紧支撑输入，再分别在加权和无权空间取极限，两极限在任意有界时间窗一致。撤去权重，两面共边一步对应二部图两步，得到[主界](README.md) (1)。周期源的实路径延拓由[解析步骤](LOCAL.md)给出。取孤立有限窗时，周期复制的线性响应等于对各个副本的全线响应求和，由刚证明的指数界可送周期至无穷。也可直接在全线用卷积算子和 Neumann 级数定义两次标记的和。
