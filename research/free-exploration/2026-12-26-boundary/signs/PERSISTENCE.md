# 不先输入中性隙，改查虚时间里连续未命中的概率

[单层最优权](WEIGHTS.md) · [同时检查所有层](PRODUCT.md) · [两状态与慢变量](persistence.py) · [精确分数](persistence.txt)

在均匀 $`r=1`$ 的三维周期格上，记 $`D`$ 为真空变换后的全空间正生成元，$`P_t=e^{-tD}`$，$`\mu=\Omega^2dU`$，$`\lambda=m_{100,L}`$。这里给出一个只用于单通量的判据。它不需要输入中性隙，也不取最坏当前构型上的静态下界。

## 1. 先把非负权变成一次可重复的检验

对一份切向历史 $`Y`$ 和当前各法向层 $`s_j`$，取[非负对偶](WEIGHTS.md)的 $`N=1`$ 最优权 $`\theta_j(Y,s_j)`$。它在 $`[0,1]`$ 中，在第 $`j`$ 层反号下为偶。定义当前整行 $`U`$ 上的未命中概率

```math
 q(U)=\mathbb E\!\left[\prod_{j=1}^L(1-\theta_j(Y,s_j))
                       \ \middle|\ U(0)=U\right],\qquad w=1-q .
 \tag{1}
```

由可测版本及唯一性，$`q`$ 在空间顶点规范变换与中心翻转下不变。也可以最后对这些变换平均，此举对以下物理函数平方的积分没有影响。给定 $`Y`$，各层独立。令 $`G_j=\pi_j^Y(\theta_j)`$，$`J_L=\mathbb E\min(1,\sum_j G_j)`$。则

```math
 (1-e^{-1})J_L\le\mu(w)
   =\mathbb E[1-\prod_j(1-G_j)]\le J_L .
 \tag{2}
```

对任何物理单通量函数 $`f`$，由 $`1-\prod(1-\theta_j)\le\sum\theta_j`$ 和[逐层形式界](WEIGHTS.md)式 (4)，

```math
 \int w |f|^2\,d\mu\le\kappa\,\mathcal E_x(f)
 \le\kappa\,\mathcal E(f),\qquad \kappa=\tfrac43 e^{64/3}.
 \tag{3}
```

一次检验可这样实现。固定真实当前行 $`U`$，按给定这行的真空条件律另抽一份双向历史。再给定该历史及当前行，各层用独立均匀数以概率 $`\theta_j`$ 命中。任一层命中就算命中。本页的物理界只需要 (3)，因此还允许任意经过证明的可行非负对偶，此时 (2) 中的 $`G_j`$ 换成实际可行权的均值。

## 2. 单通量隙与持续未命中

沿一条平稳的真实全格真空轨迹，每隔 $`\tau\gt0`$ 取一行。各次检验给定这些行后使用相互独立的辅助历史和均匀数。定义

```math
 S_m=\mathbb E_\mu\prod_{k=1}^m q(U(k\tau)),\qquad
 B=P_{\tau/2} M_q P_{\tau/2},\qquad \rho=\|B\|_{2\to2}.
```

$`M_q`$ 表示乘法。时间行由真实 $`P_\tau`$ 连接。不同检验共用一份实际切向历史一般会改变 $`S_m`$，不能以这种方式代替 (1) 的重新条件抽取。

有

```math
 \boxed{\displaystyle
 \rho=\lim_{m\to\infty} S_m^{1/m},\qquad
 \lambda\ge\frac{1-\rho}{\tau+\kappa}.}
 \tag{4}
```

事实上 $`S_m=\langle1,B^m1\rangle`$。有限体积下 $`B`$ 是紧致的、保正的半正定收缩。若 $`q`$ 并非几乎处处为零，最大特征值有非负的归一化特征函数 $`g`$，可用取绝对值不减 Rayleigh 商看出。于是

```math
 \mu(g)^2\rho^m\le S_m\le \rho^m.
 \tag{5}
```

对归一化最低单通量态比值 $`f`$，$`P_{\tau/2}f=e^{-\tau\lambda/2}f`$，从而

```math
 \rho\ge \langle f,B f\rangle
      =e^{-\tau\lambda}\mu(q f^2)
      \ge e^{-\tau\lambda}(1-\kappa\lambda)
      \ge1-(\tau+\kappa)\lambda .
 \tag{6}
```

若 $`q=0`$，(3) 已足够。因此 (4) 成立。给定 $`\rho`$ 的上界也可直接解 (6) 的非线性不等式至 $`\lambda=1/\kappa`$。

常数函数给 $`\rho\ge1-\mu(w)`$。因此一致收缩必然要求 $`J_L`$ 一致为正。新判据进一步要求未命中的历史不能长期占据一个缓慢变化的小集合。它既不要求其他所有中性观测都迅速混合，也不能给出中性谱隙。

## 3. 只检查有限个主轨迹时刻

在 (5) 中，单个 $`S_m^{1/m}`$ 通常只给 $`\rho`$ 的下界。需要防止最大特征函数的平均极小。原模型给出一个有限长度的反向界。取 $`\tau=1`$，记 $`N_e=3L^3`$。则对所有 $`m\ge1`$，

```math
 \boxed{\displaystyle
 \rho\le\min\{1,(e^{26N_e} S_m)^{1/(m+2)}\}.}
 \tag{7}
```

由[逐边对数振幅界](../compression/README.md)，$`\operatorname{osc}\log\Omega\le32 N_e/3`$。因为 Haar 归一且 $`\|\Omega\|_2=1`$，所以 $`\inf\Omega\ge e^{-32N_e/3}`$。面数为 $`N_e`$，磁势上界为 $`N_e`$，常函数试探给 $`E_0\le0`$。用 $`P_t f=e^{tE_0}\Omega^{-1}e^{-tG}(\Omega f)`$ 中的 Feynman–Kac 和自由热核的半群恒等式，

```math
 \|P_{1/2}\|_{2\to\infty}
 \le e^{(32/3+1/2)N_e}
    \big(\sup p_1\big)^{N_e/2}\le e^{13N_e}.
```

这里 $`p_1`$ 是一条自由链路相对概率 Haar 的热核。[热核级数](TAIL.md)第 2 节实际给出 $`\sup p_1\le\sum_{l\ge0}(l+1)^2 2^{-l}=12`$。因此 $`\rho\|g\|_\infty\le e^{13N_e}`$，$`1\le\|g\|_\infty\mu(g)`$。放回 (5) 得到 (7)。

例如，只要对某个固定 $`A\gt0`$、$`a\gt0`$，$`m=\lceil A N_e\rceil`$ 能证明

```math
 S_m\le e^{-26N_e-a(m+2)}
 \quad\Longrightarrow\quad
 \lambda\ge\frac{1-e^{-a}}{1+\kappa}.
 \tag{8}
```

这是充分条件。它允许有限的体积指数前因子，没有逐初始构型的上确界。它的数值常数很保守。有限长度只指主轨迹时刻数。计算 (1) 仍须处理双向条件历史和连续对偶。要使用有限近似，必须严格控制误差的方向。普通样本中零次看到持续未命中不能证明 (8)。

## 4. 等价的低动能集中问题

设

```math
 \sigma=\inf_{\|u\|_2=1}
          \{\tau\mathcal E(u)+\mu(w |u|^2)\}.
```

这里保留常数函数，允许整个形式域。取非负函数就够，有限格的正基态由对称性还可取为物理中性。则

```math
 \frac{\sigma}{1+\sigma}\le1-\rho\le \tfrac43\sigma .
 \tag{9}
```

令 $`v=P_{\tau/2}g`$，有

```math
 1-\rho=1-\|v\|^2+\mu(wv^2),\quad
 \tau\mathcal E(v)\le1-\|v\|^2,\quad \|v\|^2\ge\rho .
```

中式是 $`x e^{-x}\le1-e^{-x}`$。于是 $`\sigma\rho\le1-\rho`$。反向对任意归一化 $`u`$ 令 $`v=P_{\tau/2}u`$，有 $`1-\|v\|^2\le\tau\mathcal E(u)`$，且

```math
 \mu(w |v|^2)\le\tfrac43\mu(w|u|^2)+4\|v-u\|^2.
```

谱参数 $`x=\tau D`$ 上有

```math
 1-e^{-x}+4(1-e^{-x/2})^2\le\tfrac43 x.
```

令 $`y=1-e^{-x/2}`$，右减左在零点为零，对 $`y`$ 的导数为 $`2(1-3y)^2/[3(1-y)]`$。用 $`u`$ 测 $`B`$ 并把第一项与平方差合并，就得第二个不等式。直接将 $`|f|`$ 代入 $`\sigma`$ 也有 $`\lambda\ge\sigma/(\tau+\kappa)`$。于是判据失败恰好意味着有一串归一化非负低动能函数，其平方质量渐近集中于 $`w`$ 趋零的区域。这些函数没有零均值要求。

另有只需一次条件演化的充分条件。若 $`\operatorname{ess\,inf}_U P_\tau w(U)\ge d`$，则 $`\rho\le1-d`$。确实 $`B`$ 和 $`M_{\sqrt q}P_\tau M_{\sqrt q}`$ 的范数相等，后者用 $`\sqrt q`$ 作 Schur 权即可。$`q=0`$ 的集合可先删去。这一检验允许 $`w`$ 自身的下确界为零。

## 5. 两个可精确核验的边界例

用两个等权状态，时间一步转移矩阵对角为 $`1-d`$，非对角为 $`d`$，$`0\lt d\lt1/2`$。这是可逆连续时间链的单位时间转移，非平凡本征值为 $`1-2d`$。令 $`q=(1,0)`$，则

```math
 \mu(w)=1/2,\qquad
 S_m=\tfrac12(1-d)^{m-1},\qquad \rho=1-d .
```

令 $`d\to0`$，固定均值不能阻止判据失效。反过来，固定 $`d=1/4`$，再乘一条独立、翻转概率趋零的同类链，检验仍只读第一份。中性背景链的隙趋零，$`w`$ 的最小值为零，但 $`\rho=3/4`$ 始终成立。两例用于检验推断的方向，不声称它们给出原磁势的真空。

原模型中需要继续证明的是 (7) 所需的持续概率上界、(9) 的一致正下界或其他等价收缩。这里未从静态均值、双副本有限样本或单个辅助协变梯度的逆核推出这一步。
