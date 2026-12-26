# 同一动量和同一中心通量中的维数上界

[全零动量定理](ZERO.md) · [两态形式](README.md) · [双激发的维数下界](DOUBLE.md)

设有限周期格全零动量、中性去真空隙为 $`d_L`$。固定动量 $`k`$、通量 $`b`$，把此同时特征空间中能量在 $`[0,a]`$ 的正交归一基写成 $`f_i\Omega`$，维数 $`n`$。相对能量记为 $`\lambda_i`$。在真空测度 $`d\mu=\Omega^2dU`$ 上用 $`\mathcal E(f)=\frac14\int |\nabla f|^2d\mu`$。则

```math
n\ge1\quad\Longrightarrow\quad
(1-1/n)d_L\le2a .
\tag{1}
```

特别是 $`a\lt d_L/4`$ 时，至多一维。若 $`2a\lt d_L`$，则

```math
n\le (1-2a/d_L)^{-1}.
```

只固定通量、保留全部动量时，把这个上界乘以 $`M=L^3`$ 即可。这里包含真空本身，不需要预先扣除它来估计维数。

### 推导

把基函数排成复列 $`F`$，记 $`h_F=F^*F`$。矩阵 $`R=FF^*`$ 的每个元素 $`f_i\overline{f_j}`$ 都有零通量、零动量，均值矩阵为单位阵。故

```math
d_L\left(\int h_F^2 d\mu-n\right)\le\sum_{i,j}\mathcal E(R_{ij}).
```

对每个实方向 $`\partial`$，由秩一外积有

```math
\|\partial R\|_{\mathrm{HS}}^2
=2h_F|\partial F|^2+2\operatorname{Re}((F^*\partial F)^2)
\le2 h_F|\partial F|^2+\tfrac12 |\partial h_F|^2 .
```

以 $`h_F f_i`$ 测试第 $`i`$ 个本征方程取实部，求和有

```math
\tfrac14\int h_F|\nabla F|^2d\mu
=\int h_F\sum_i\lambda_i|f_i|^2d\mu
-\tfrac12\mathcal E(h_F).
```

故右侧矩阵能量不超过 $`2a\int h_F^2d\mu-\mathcal E(h_F)/2`$。结合 $`\int h_F^2d\mu\ge n^2`$ 即得 (1)。特别地，单个归一函数令 $`\rho=|f|^2`$，矩阵只剩这一项，

```math
d_L(\|\rho\|_2^2-1)\le\mathcal E(\rho)
\le \tfrac43 \lambda\|\rho\|_2^2 .
```

所以 $`\lambda\le d_L/4`$ 时有 $`\|\rho\|_2^2\le3/2`$。所有乘法与分部积分只在固定有限格上使用，椭圆正则性保证光滑性。

第一条结论的严格不等号不能仅从这个论证改为非严格。单位圆的自由扩散 $`-\partial_\theta^2`$ 以平移半圈作对合，不变去真空隙为 4，反对称扇区的正弦、余弦构成能量 1 的两个态。这只检验二次型步骤，不是原格的反例。
