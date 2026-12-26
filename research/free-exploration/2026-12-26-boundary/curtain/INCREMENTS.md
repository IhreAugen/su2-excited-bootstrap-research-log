# 切面上全部增量的联合积分

[定理与几何](README.md) · [旋转导数](ROTATION.md) · [独立检查](check.py)

令 $`d`$ 为横向图的最大度数。对每个顶点 $`i`$ 和时间步 $`k`$ 用独立的标准三维实 Gaussian 向量 $`y_{ik}`$。对每条横向边 $`e=ij`$ 用上一页的私边配分函数 $`Z_e`$。两端 Haar 且无观测时，全部增量的边缘概率为

```math
d\nu\propto e^{-\Phi(y)}dy,\qquad
\Phi(y)=\frac12\sum_{i,k}|y_{ik}|^2-\sum_e\log Z_e(y).
\tag{1}
```

时间步 $`k`$ 对应 $`t_k=k\delta`$。对任意 $`0\le\tau\lt g`$，定义矩阵 $`B`$ 在第 $`k`$ 步乘 $`e^{\tau t_k}`$。下面只用

```math
\eta=1-\frac{2da g}{g^2-\tau^2}\gt0.
\tag{2}
```

## 1. 带时间权的正定性

对不同步 $`k,l`$，由 [混合导数](ROTATION.md) 的 (3)，每对步之间所有边的块范数至多 $`ad\delta e^{-g\delta|k-l|}`$。因为

```math
\sum_{ij\in E}(|u_i|+|u_j|)^2\le 2d\sum_i |u_i|^2 .
```

同一步由 (4) 得上界 $`3ad\delta/2`$。对 $`B\Phi''B^{-1}`$ 取对称部分，跨步块多出 $`\cosh(\tau\delta|k-l|)`$。把相邻两项的积用平方和的一半放大，可得

```math
\begin{aligned}
\operatorname{Sym}(B\Phi''B^{-1})
&\ge\left[1-\frac32 ad\delta
 -ad\delta\sum_{m\ge1}(e^{-(g-\tau)m\delta}+e^{-(g+\tau)m\delta})\right]I\\ &\ge\left(\eta-\tfrac32ad\delta\right)I.
\end{aligned}
\tag{3}
```

这一步用了 $`\delta/(e^{c\delta}-1)\le1/c`$。取足够小的 $`\delta`$，可用 $`\eta/2`$ 作为统一下界。取 $`\tau=0`$ 也成立，所以普通 Hessian 一致正定。以 $`d=4,\tau=11/20`$ 为例，(2) 严格为正；若把时间指数提到 $`14/25`$，余量变为 $`-1/176`$。

## 2. 从 Hessian 到加权协方差

对光滑有界且梯度有界的函数，

```math
|\operatorname{Cov}_\nu(F,G)|
\le \frac{2}{\eta}\|B\nabla F\|_{L^2(\nu)}
                 \|B^{-1}\nabla G\|_{L^2(\nu)}.
\tag{4}
```

为看清权重方向，取辅助扩散 $`dY_s=-\nabla\Phi(Y_s)ds+\sqrt2\,dB_s^{(0)}`$，记半群为 $`P_s`$。这里 $`s`$ 与物理虚时间无关。固定有限格和步数时，漂移光滑且导数有界，(1) 只是在标准 Gaussian 上乘有界正权，分部积分得不变概率 $`\nu`$。普通强凸性给同步耦合的指数收缩，故 $`P_s F`$ 在 $`L^2(\nu)`$ 中趋向均值。同步变分矩阵 $`J_s`$ 满足 $`J'_s=-\Phi''(Y_s)J_s`$。用 (3) 的转置得到

```math
\|B^{-1}J_s B\|\le e^{-\eta s/2},\qquad
\|B\nabla P_s F\|_2\le e^{-\eta s/2}\|B\nabla F\|_2 .
```

第二式在 $`\nabla P_s F=\mathbb E J_s^T\nabla F(Y_s)`$ 中用 Jensen 和不变性。对 $`\int (P_s F)G\,d\nu`$ 求导，分部积分再从零积到无穷即得 (4)。可以先截断空间再取极限；Gaussian 尾和一阶导数界保证边界项消失。

## 3. 复原两个端态之间的关联

先看偶函数乘积 $`f=\prod_e f_e,\ h=\prod_e h_e`$，即在每对私边上同时取负都不变。给定全部增量后，[单边端点式](ROTATION.md)的 $`F_e,G_e`$ 相乘给出条件均值 $`F,G`$。条件联合均值也按边分解。将每个因子之差依次抽出，条件协方差至多 $`C_{f,h}e^{-gT}`$。这里和下文的常数允许依赖固定函数和有限图，但不依赖 $`T,N`$。

由该页 (5) 及乘积法则，$`\|\nabla_k F\|\le C_f\sqrt\delta e^{-gt_k}`$，$`\|\nabla_k G\|\le C_h\sqrt\delta e^{-g(T-t_k)}`$。于是 $`\|B\nabla F\|_2`$ 有界，而 $`\|B^{-1}\nabla G\|_2\le C'_h e^{-\tau T}`$。这里用 $`\delta\sum_{j\ge0}e^{-2(g-\tau)j\delta}\le\delta+1/[2(g-\tau)]`$。将条件协方差的均值和条件均值的协方差相加，得到

```math
\left|\mathbb E(f_0 h_T)-\mathbb E(f_0)\mathbb E(h_T)\right|
\le C_{f,h,\tau}e^{-\tau T}.
\tag{5}
```

若两端分别只用边集 $`A,C`$ 且不相交，条件协方差恰为零，还可乘空间权。将 $`B`$ 改成在 $`i,k`$ 处乘 $`\exp(\tau t_k+\zeta\,\operatorname{dist}(i,V(A)))`$，$`V(A)`$ 是 $`A`$ 的所有端点，距离取横向图距离。每条边两端距离差至多一。每个跨步方向先分别对两顶点块使用 (3) 以前的估计，再按 $`(k,l)`$ 与 $`(l,k)`$ 配对，至多多出 $`e^\zeta`$。同步的步内块也要控制非对角项；由[旋转页](ROTATION.md) (4) 后的一阶导数界和 (4) 的推导，其绝对范数至多 $`(3a/2+a^2)\delta`$ 每边，乘权后仍为 $`O(\delta)`$。因此只需

```math
2da g e^\zeta\lt g^2-\tau^2
```

即可在 (5) 右侧再乘 $`e^{-\zeta\,\operatorname{dist}(V(A),V(C))}`$。不连通的分量直接独立。对归一到模至多一的各因子，梯度估计只需对各支撑求和，因此在此处前因子与全图大小无关。四度取 $`\tau=2/5,\zeta=1/10`$ 即可，由 $`e^{1/10}\le10/9`$ 验证。
