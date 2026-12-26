# 只观察整个群字时，前缀转动还剩多少噪声

[定理](README.md) · [单边方程](LOCAL.md) · [相对熵](ENTROPY.md) · [有序二阶项](TRIANGLE.md)

在同一给定外部的概率空间中写 $`Q=X_1\cdots X_m`$，$`\ell_j=j-1`$，$`A_j=\operatorname{Ad}_{X_1\cdots X_{j-1}}`$，$`Y_j=A_jb_j`$，$`U=\sum_jY_j`$。帽号指投影到 $`\mathcal O_t`$，即从观察窗开始到当前只看 $`Q`$ 的全部历史。定义线性映射 $`L(y)v=[v,y]`$。四元数标架给出

```math
\sum_a[e_a,[e_a,y]]=-8y,\qquad \|L(y)\|_F^2=8|y|^2 .
\tag{1}
```

目标是把 $`\|\widehat U\|_{2,T}`$ 从与 $`\sqrt m`$ 同阶的先验估计降到对数增长。下文两种漂移和二次变差仍按 $`dt/2`$ 计算。

## 1. 完整路径上的 Itô 方程

前缀中每一条边的噪声在左端坐标是 $`A_i\,dW_i`$，漂移是 $`Y_i`$。不同边噪声正交。前缀的伴随表示作用到一个固定向量时，除了一阶括号，按 (1) 每条边的二阶修正为 $`-2`$ 倍该向量。将 [漂移自身的方程](LOCAL.md) 乘上前缀，并保留乘积的交叉变差，得

```math
\begin{aligned}
dY_j&=(-2\ell_j Y_j+F_j)\,dt+\sum_i G_{ji}\,dW_i,\\ F_j&=-\tfrac12 A_j\nabla_j V+\sum_{i\lt j}\mathcal C(T_{ji}),\\ G_{ji}&=A_j D_i b_j+\mathbf1_{i\lt j}L(Y_j)A_i .
\end{aligned}
\tag{2}
```

这里 $`T_{ji},\mathcal C`$ 见[有序二阶项 (1)](TRIANGLE.md)。具体地，前缀自带的漂移给 $`[Y_i,Y_j]`$，前缀和 $`b_j`$ 的交叉变差给 $`\sum_a[A_i e_a,A_j(D_i b_j)e_a]/2`$。由于 $`A_i`$ 正交，合在一起恰是 $`\mathcal C(T_{ji})`$。没有假定前缀和当前漂移独立。

## 2. 对观测历史取条件期望

定义观测创新 $`I`$，其微分是 $`Q`$ 的右对数微分减去 $`\widehat U\,dt`$ 后除以 $`\sqrt m`$。右对数取三个切向分量。于是 $`d[I^a,I^b]=\delta_{ab}dt/2`$。有

```math
\begin{aligned}
d\widehat Y_j&=(-2\ell_j \widehat Y_j+\widehat F_j)\,dt+
  \left(\frac{\ell_j}{\sqrt m} L(\widehat Y_j)+N_j\right)dI,\\ N_j&=\frac2{\sqrt m}
  \left(\sum_i\widehat T_{ji}-\widehat Y_j\widehat U^t\right).
\end{aligned}
\tag{3}
```

给出投影公式的推导。投影后减去条件平均的漂移积分，用任一过去的有界观测测试增量，得到观测鞅。在自由观测律下，由起点及三个右对数 Brownian 分量生成这一滤过，平方可积鞅有关于这三分量的表示。这一点可先对有限段确定权的指数鞅和起点函数的乘积验证，再利用有限维 Gaussian 指数函数的稠密性。转回实际观测律，给鞅乘以密度过程后在自由律表示，再用商法则，便得到关于 $`I`$ 的表示。必要时先在密度和倒数有界时停下，再局部化。

为定出该表示系数，以 $`\int v^t dI`$ 测试，$`v`$ 为有界观测可预测向量。在完整滤过中，$`dI=(\sum A_i\,dW_i+(U-\widehat U)\,dt)/\sqrt m`$。把测试鞅乘 $`Y_j`$ 用乘积法则，再和乘 $`\widehat Y_j`$ 的期望比较，已知漂移项相消。剩余的观测扩散系数为

```math
\frac1{\sqrt m}\left(\sum_i\widehat{G_{ji}A_i^t}
 +2\widehat{Y_j U^t}-2\widehat Y_j\widehat U^t\right).
```

系数 2 来自二次变差的 $`1/2`$。代入 (2) 后，与二阶条件化相同的矩阵 $`T_{ji}`$ 又出现一次，得到 (3)。

## 3. 两个不含未知投影量的估计

写 $`Y(w)=\sum_j w_jY_j`$，其余量同样记。对确定的 $`|w_j|\le1`$，支撑在前 $`p`$ 项、至多 $`k`$ 个非零系数，由[有序二阶项 (2)、(4)](TRIANGLE.md)，

```math
\begin{aligned}
\|\widehat F(w)\|_{2,T}
 &\le(16000p+2k)\sqrt{1+T},\\ \|N(w)\|_{2,T}
 &\le2(8000+16\cdot13 B^2)\sqrt{k(1+T)}
 \le25000\sqrt{k(1+T)} .
\end{aligned}
\tag{4}
```

第二行对 $`\widehat Y(w)\widehat U^t`$ 先用四阶矩，再去掉条件平均。第一行的 $`2k`$ 只用了 $`|\nabla_j V|\le4`$。

## 4. 把前缀长度分成倍增区间

取 $`n=1,2,4,\ldots`$，取一个非空区间 $`n\le\ell_j\le h\le\min(2n-1,m/2)`$。令 $`M`$ 为所有支撑在此区间、模至多一的确定实系数下 $`\|\widehat Y(w)\|_{2,T}`$ 的上确界。有限字下这个数有限。写 $`w_j(v)=w_j e^{-2\ell_j v}`$。对 (3) 乘积分因子再求和，

```math
\begin{aligned}
\widehat Y(w)_t={}&
\widehat Y(w(t))_0+\int_0^t\widehat F(w(t-s))_s\,ds\\ &+\int_0^t N(w(t-s))_s\,dI_s
 +\frac1{\sqrt m}\int_0^t L(\widehat Y(\ell w(t-s))_s)\,dI_s .
\end{aligned}
\tag{5}
```

$`\ell w`$ 表示逐项乘以前缀长度。估计每项时先固定滞后 $`v=t-s`$，因此只对确定权使用 (4) 和 $`M`$，没有对路径依赖的系数取上界。

* 初值项由[二阶矩](ENTROPY.md)得到 $`\sqrt{7\cdot13}\, B\sqrt n/\sqrt{4n}\lt22`$。
* 普通卷积由积分三角不等式、$`p\le2n,\ k\le n`$ 及 (4) 得 $`16001\sqrt{1+T}`$。
* 第一项随机卷积由鞅等距和 $`\int_0^\infty e^{-4nv}dv=1/(4n)`$ 得 $`(25000/\sqrt8)\sqrt{1+T}`$。
* 最后一项的模平方由 (1) 及鞅等距控制为
```math
\frac{4M^2}{m}\int_0^\infty
    \sup_{n\le x\le h} x^2 e^{-4xv}\,dv
=\frac{h+e^{-2}(h-n)}m M^2
\le\frac9{16}M^2 .
\tag{6}
```

积分的最大点依次为 $`h,1/(2v),n`$，两处分界为 $`1/(2h),1/(2n)`$。末步用了 $`h\le m/2`$、$`h-n\le h/2`$ 和 $`e^{-2}\lt1/4`$。式 (6) 中的系数若在右端大于等于一，就不能由这条方程得到界。这是必须利用读出噪声和前缀噪声的共同部分的地方。

将最后的 $`3M/4`$ 移到左边，得

```math
M\le 100000\sqrt{1+T}.
\tag{7}
```

## 5. 后半段从另一端读

前半段留 $`\lceil m/2\rceil`$ 项。把整个群字反序且逐项取逆，观测变为 $`Q^{-1}`$，滤过不变。对原第 $`j`$ 项，反向漂移是 $`-\operatorname{Ad}_{X_j^{-1}} b_j`$，故带新前缀的量是 $`-\operatorname{Ad}_{Q^{-1}}Y_j`$。当前 $`Q`$ 已观测，这个正交转动可以穿过条件期望。因此后半段可在反序字的前半段作同一估计。两个端点的零长度前缀直接以 $`B`$ 控制。

取 $`J_m=1+\lfloor\log_2 m\rfloor`$，每半至多有 $`J_m`$ 个区间。即使 $`m=1`$ 保留两倍也只放宽。得到

```math
\boxed{\|\widehat U\|_{2,T}
\le (9+200000 J_m)\sqrt{1+T}.}
\tag{8}
```

结合[相对熵式 (1)](ENTROPY.md) 和[单时刻初值式 (6)](LOCAL.md)，只要 $`k=\lceil m/13\rceil\ge2`$，就有

```math
D(P_\zeta\Vert M_m)
\le \log(1+36(2/3)^{k-2})+
\frac{(9+200000 J_m)^2(1+T)}m .
```

若同时观测多个群字，可以对整条轨迹用[条件熵的链式法则](JOINT.md)。这需要每条物理边在所有群字中合计最多使用一次。
