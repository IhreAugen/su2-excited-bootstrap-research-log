# 在两个时刻插入无穷小旋转

[私边估计](PRIVATE.md) · [增量积分](INCREMENTS.md) · [定理](README.md)

以下只在同时偶空间，用 $`[x,y]=p_x p_y-\langle q_x,q_y\rangle`$，其中 $`x=(p_x,q_x)`$ 是常数分量与其余部分。记 $`\mathcal J(p,q)=(p,-q)`$。将 $`[x,x]\gt0,\ p_x\gt0`$ 的向量归一到 $`[x,x]=1`$。切空间条件为 $`[v,x]=0`$，其范数为 $`|v|_x^2=-[v,v]`$，严格正定由 Cauchy 不等式得出。

## 1. 切向传播

单位化的流与其切向导数满足

```math
\dot x=M x-\alpha x,\qquad
\dot v=M v-\alpha v-\dot\alpha_v x,\qquad
\alpha=[x,Mx]=\langle q_x,Aq_x\rangle\ge0 .
```

这里 $`\dot\alpha_v`$ 表示沿 $`v`$ 的变分。未归一的 $`[x,x]`$ 不减。用 [A 的下界](PRIVATE.md)，

```math
\frac12\frac{d}{dt}|v|_x^2=-\langle q_v,Aq_v\rangle-\alpha |v|_x^2
\le-g |v|_x^2 .
\tag{1}
```

左右群平移固定常数并等距作用于切空间，故穿过总时间 $`u`$ 至少得到 $`e^{-gu}`$ 的衰减。对任意初始切向量，先在光滑稠密集证明，再按连续性延拓。对伴随传播同样成立。

两个方向的态在任一切口配对时，使用普通内积 $`\langle x,y\rangle=[x,\mathcal J y]\ge1`$。从两端各作一次变分，所需估计为

```math
\left|\partial_v\partial_z\log\langle x,y\rangle\right|
\le |v|_x |z|_y .
\tag{2}
```

证明时把 $`y,z`$ 换成 $`\mathcal J y,\mathcal J z`$，内积改为方括号。令 $`c=[x,\mathcal J y]`$。在两向量张成的平面内取正交标架，使两向量坐标为 $`(1,0)`$ 和 $`(c,\sqrt{c^2-1})`$。对应的单位切向量为 $`(0,1)`$ 和 $`(\sqrt{c^2-1},c)`$。混合导数在这一方向是 $`-1/c^2`$，公共正交补上是负内积除以 $`c`$，没有交叉块。$`c=1`$ 时两态重合，直接代入。这也说明任一端自身归一化因子仅依赖一边的参数，作混合导数时消失。

## 2. 一对私边的离散传播

时间步长 $`\delta=T/N`$，第 $`k`$ 步先传播 $`e^{\delta M}`$，再在 $`U`$ 上作由两个端点增量决定的左右旋转 $`R_k`$。记总传播 $`S=R_N e^{\delta M}\cdots R_1 e^{\delta M}`$，$`Z=\langle 1,S1\rangle`$。允许不同步用不同实 $`|r|\le1`$。在顶点 $`i`$ 的第 $`k`$ 步用坐标 $`y_{ik}\in\mathbb R^3`$，群增量为

```math
h_{ik}=\exp(\sqrt{\delta/2}\,y_{ik})\in SU(2),
```

其中三维向量视为纯虚四元数。记该私边对的端点为 $`i,j`$，步内方向为 $`u=(u_i,u_j)`$，写 $`b(u)=|u_i|+|u_j|`$。

沿直线改变一个坐标向量，右对数导数是
$`\int_0^1\operatorname{Ad}_{\exp(s\xi)}\xi'\,ds`$，其中 $`\xi=\sqrt{\delta/2}\,y`$。模至多 $`|\xi'|`$。再微分一次，因 $`|[v,w]|\le2|v||w|`$，模至多 $`\int_0^1 2s|\xi'|^2 ds=|\xi'|^2`$。逆元及左导数有相同估计。由[私边的旋转界](PRIVATE.md)，在任意这样的切口，一个方向的旋转插入给出的切向量范数至多 $`\sqrt{a\delta/2}\,b(u)`$。因旋转反自伴并固定常数，此处普通范数与切向范数相等。

在两个不同步 $`k,l`$ 分别变分。将靠前的变分传到较晚旋转的前面，较晚的旋转划归反向态。两切口之间恰含 $`|k-l|`$ 个时间步。由 (1)、(2)，

```math
\left|\partial_{ku}\partial_{lv}\log Z\right|
\le \frac{a\delta}2 b(u)b(v)e^{-g\delta|k-l|}.
\tag{3}
```

同一步内令 $`K=R'R^{-1}`$，两侧单位化态为 $`x,y`$，变动的旋转在 $`x`$ 中。二阶导数中 $`K^2`$ 项写为 $`-\langle Kx,Ky\rangle`$，$`K'`$ 项写为 $`\langle K'x,y\rangle`$；除以至少一的内积，另减非负的一阶对数导数平方。于是

```math
\partial_{ku}^2\log Z\le
\frac{a\delta}{2}\left[b(u)^2+|u_i|^2+|u_j|^2\right]
\le \frac{3a\delta}{2}(|u_i|^2+|u_j|^2).
\tag{4}
```

一阶导数的模至多 $`a\sqrt{\delta/2}\,b(u)`$。因此固定有限步时二阶导数也有双侧有界性。

## 3. 端点观测

用实有界函数 $`f,g_1`$ 分别插入两端。定义

```math
F=\langle 1,S f\rangle/Z,\qquad G=\langle g_1,S1\rangle/Z .
```

传播保正，故 $`|F|\le\|f\|_\infty`$，同理对 $`G`$。从常数沿 $`1+z f`$ 作变分，归一后在偶空间的切向量是去掉常数的偶部。奇部对单次变分没有贡献。(1) 到 (3) 给出

```math
\begin{aligned}
|\partial_{ku}F|&\le \|f\|_2 \sqrt{a\delta/2}\,b(u)e^{-gk\delta},\\ |\partial_{ku}G|&\le \|g_1\|_2\sqrt{a\delta/2}\,b(u)e^{-g(T-k\delta)},\\ |\langle g_1,S f\rangle/Z-FG|&\le \|f\|_2\|g_1\|_2 e^{-gT}
\qquad\text{(both even)}.
\end{aligned}
\tag{5}
```

第三行取两端源 $`(1+z_1 f),(1+z_2 g_1)`$ 的对数混合导数。若两端同时为奇，改用 $`\|S_{\rm odd}\|\le e^{-9T/25}`$ 和 $`Z\ge1`$。后者可由未归一的方括号不减及正常数分量直接推出。
