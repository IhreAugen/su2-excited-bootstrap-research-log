# 切向历史相同时，两份法向层还能测出什么

[数据与再现](README.md) · [采样和奇核奇性](KERNEL.md) · [全层目标](../signs/PRODUCT.md) · [时变横向传播](../rotor/MOVING_WALK.md)

均匀三维周期格 $`L\ge6,r=1`$，完整电表示，无外荷。动能为 $`-\sum_e\Delta_e/4`$，每张面磁势为负半迹。以下公式针对给定切向双向真空历史 $`Y`$ 后的一张法向层。有限开时间窗用相同的定义和自由端条件律。$`n=L^2`$，$`X(t)=(X_i(t))_{i=1}^n`$，每个分量为三球上的四元数，拼成 $`4n`$ 维实列。$`\mathbb E_Y`$ 在本页表示固定 $`Y`$ 后积分，$`\mathbb E`$ 还平均外部。

## 1. 共同外部中的平方相关

固定 $`Y`$，两份条件**独立**路径用上标 1、2 标记。定义

```math
 \begin{aligned}
 M_{st}&=\mathbb E_Y X(s)X(t)^\top,\qquad
 \chi_{st}=\|M_{st}\|_F^2/n,\\  O_s&=\sum_i X_i^1(s)\cdot X_i^2(s),\qquad
 \chi_{st}=\mathbb E_Y(O_s O_t)/n .
 \end{aligned}
 \tag{1}
```

展开四个坐标的点积即得末式。先固定外部再平方，故会保留随着切向平行移动旋转的方向。$`Y`$ 下整层全时反号对称，单个 $`X_i`$ 均值为零。令 $`\rho_{st}`$ 为两个时刻单层奇函数之间的最大相关，则

```math
 \chi_{st}\le\rho_{st}^2\sqrt{\chi_{ss}\chi_{tt}} .
 \tag{2}
```

在两端等时协方差的像上白化，有 $`M_{st}=M_{ss}^{1/2} T M_{tt}^{1/2}`$ 且 $`\|T\|\le\rho_{st}`$。用矩阵内积的 Cauchy–Schwarz 和 $`\|T M_{tt} T^\top\|_F\le\|T\|^2\|M_{tt}\|_F`$ 即得。式 (2) 从下方检测最大相关，单独测出 $`\chi_{st}`$ 小不能限制任意奇函数。

令 $`w_s`$ 是均匀真空或均匀开时间律在时刻 $`s`$ 的单面平均半迹。有

```math
 \chi_{ss}\ge1/4,\qquad \mathbb E\chi_{ss}\ge1/4+w_s^2 .
 \tag{3}
```

每个同站块为迹 1 的四阶正半定矩阵，平方和至少 $`1/4`$。相邻块与相应的正交平移矩阵 $`R_{ij}`$ 作 Frobenius 内积得到给定外部的面半迹均值，$`\|R_{ij}\|_F^2=4`$。对 $`4n`$ 个有向邻对求和再用 Jensen 即得。自由耦合 $`r=0`$ 时各站独立，$`M_{st}=e^{-3|s-t|/4}I/4`$，所以 $`\chi_{st}=e^{-3|s-t|/2}/4`$。

## 2. 线性读数在物理动能下的严格界

将 $`s`$ 固定，记 $`\pi`$ 为当前层条件律，$`\chi_0=\chi_{ss}`$。对线性信号 $`F=\sum_i a_i\cdot X_i`$，系数可依赖外部。令 $`\mathcal E_\pi(F)=\frac14\sum_i\pi|\nabla_i F|^2`$，则

```math
 \boxed{\displaystyle
 \frac{\mathcal E_\pi(F)}{\pi F^2}
 \ge\frac{1-\beta}{4L\sqrt{\chi_0}}
 \ge\frac{1}{15 L\sqrt{\chi_0}},\qquad
 \beta=\frac{1+3\sqrt{\sqrt2-1}}4.}
 \tag{4}
```

只考虑分母非零的信号。对单位四元数 $`a`$，$`4(a\cdot X_i)^2=1+\operatorname{Tr}\operatorname{Ad}(a^{-1}X_i)`$。由[单边 Fourier 界](../holonomy/LOCAL.md)式 (4) 的二次表示，$`\|\pi\operatorname{Ad}(X_i)\|\le\sqrt{\sqrt2-1}`$。对单边历史给定后的界混合即可，双向真空用有限格远端遗忘。球面梯度平方为 $`|a_i|^2-(a_i\cdot X_i)^2`$，而 $`\|M_{ss}\|\le\|M_{ss}\|_F=L\sqrt{\chi_0}`$。比较两式即得 (4)，最后一步可平方核对 $`1-\beta\ge4/15`$。

**更强的径向估计。** (4) 的最后一项可以提高到 $`1/(12 L\sqrt{\chi_0})`$。应用[双极角平均](../reveal/SCREEN.md)第 2 节。单站对数 Hessian 下界为 $`-4\sqrt2 I\succeq-6I`$。沿 $`a,-a`$ 两极的角平均之和乘 $`e^{3u^2}`$ 单调不减，所以对递减的 $`\cos^2 u`$ 有

```math
 \pi(a\cdot X_i)^2\le
 \frac{\int_0^{\pi_{\rm circ}/2}\cos^2u\sin^2u\,e^{-3u^2}du}
      {\int_0^{\pi_{\rm circ}/2}\sin^2u\,e^{-3u^2}du}
 \lt 2/3 .
```

将上下积分延伸到无穷，高斯 Fourier 积分给出两者之比 $`(1+z+z^2+z^3)/4`$，其中 $`z=e^{-1/3}\lt0.72`$。延伸后分母大于 0.07，分母增加不足 $`1/6000`$，故有限区间的比值至多是无穷比值乘 $`420/419`$。代回球面梯度平方即得。

若某个物理单通量函数固定其余资料后对每层分别线性，则可在每层分别用 (4) 后相加。要将随机分母换成典型值仍需处理函数平方权。

## 3. 所有逐站相加的奇球谐

对 $`S^3`$ 上的实 Haar 正交归一球谐 $`U_\alpha`$，记次数为 $`k_\alpha`$，$`\mu_\alpha=k_\alpha(k_\alpha+2)`$。以下只用奇数次。跨站之和采用有向对，$`i\not\sim j`$ 在此排除同站和四个最近邻。定义

```math
 B=\sum_{i\not\sim j}
 \sum_{\alpha,\beta}
 \frac{|\pi[U_\alpha(X_i)U_\beta(X_j)]|^2}
      {\mu_\alpha\mu_\beta} .
 \tag{5}
```

对所有 $`F=\sum_i f_i(X_i)`$，其中每个 $`f_i`$ 是任意奇的一阶 Sobolev 函数，有

```math
 \boxed{\displaystyle
 \frac{\mathcal E_\pi(F)}{\pi F^2}
 \ge\frac1{4e^7(5/3+\sqrt B)} .}
 \tag{6}
```

每个单站边缘 $`q_i`$ 是偶的。由[单边消息](../holonomy/LOCAL.md)式 (3)，每个时间方向对数 Hessian 下界为 $`-2\sqrt2 I`$。混合密度的对数 Hessian 另加非负的分数协方差，故 $`\nabla^2\log q_i\succeq-4\sqrt2 I`$。双向极限也可先在自由端有限窗中证明下述密度比再取极限。从最大点或其对跖点走到任一点只需长度 $`\pi_{\rm circ}/2`$，这里 $`\pi_{\rm circ}`$ 为圆周率。因此

```math
 \sup q_i/\inf q_i\le e^{\pi_{\rm circ}^2/\sqrt2}\lt e^7 .
```

将同站和相邻项各用平方和控制，合计至多 $`5\sum_i\pi f_i^2`$。单站 Haar 下奇函数均值为零，首个正特征值是 3，故 $`\pi f_i^2\le(e^7/3)\pi|\nabla_i f_i|^2`$。其余对在 Haar 展开中用 (5) 作 Hilbert–Schmidt 上界，至多

```math
 \sqrt B\sum_{i,\alpha}\mu_\alpha|\widehat f_i(\alpha)|^2
 \le e^7\sqrt B\sum_i\pi|\nabla_i f_i|^2 .
```

先在有限和上作此估计。有限格上两站密度有界，由逐站条件密度比界及混合即知，故 Bessel 不等式保证 $`B`$ 有限，逼近即得 (6)。

### 如何用两份样本估计 (5)

Haar 概率下的奇 Green 核为

```math
 \begin{aligned}
 G(x,y)&=\sum_\alpha\frac{U_\alpha(x)U_\alpha(y)}{\mu_\alpha}
 =\frac{\pi_{\rm circ}}4\cot\theta,\qquad
 \cos\theta=x\cdot y,\\  B/n&=\frac1n\sum_{i\not\sim j}
 \mathbb E_Y[G(X_i^1,X_i^2)G(X_j^1,X_j^2)] .
 \end{aligned}
 \tag{7}
```

第一式按平方平均理解。奇逆 Laplacian 的源为 $`(\delta_y-\delta_{-y})/2`$，两极外的径向方程是 $`(\sin^2\theta\,G')'=0`$。Haar 径向权 $`2\sin^2\theta/\pi_{\rm circ}`$ 使北极通量为 $`1/2`$，奇性消去常数。这也给 $`\int G^2=\pi_{\rm circ}^2/16`$，而 $`\int G^4=\infty`$。有限截断下第二式由独立性逐项展开，一般情形由两站密度有界和平方平均收敛得到。代码中五次截断用加法定理，逐次项为 $`(k+1)\sin((k+1)\theta)/(\mu_k\sin\theta)`$。

## 4. 一个必要的反例

即使 $`\chi_0=1/4`$ 且 $`B=0`$，高阶奇信号也能很慢。取 $`N`$ 个互不相交的三元组，先取一个全局公平符号 $`z`$。给定 $`z`$ 后，各组三球变量相互独立地按如下联合密度抽取

```math
 1+za\,V,\qquad V=\tfrac12\operatorname{Tr}(X_1 X_2 X_3),
 \qquad 0\lt a\le1/2 .
```

剩余站独立 Haar。对组内任一变量积分就消去相互作用，所以每对不同站都为独立 Haar，且单站完全条件密度比至多 3。混合后整层反号不变。给定 $`z`$ 后 $`zV`$ 的均值为 $`a/4`$。取关于 $`\sum V`$ 的奇截断，在 $`[-1,1]`$ 内取恒等，两侧取端点常数。其平方均值趋于 1。每个变量的球面梯度至多 1，非零只在 $`|\sum V|\le1`$，对充分大的 $`N`$，该事件由有界独立偏差界至多 $`e^{-c_a N}`$。故总动能至多 $`3N e^{-c_a N}/4`$，单站热浴能量同样指数小，后者可对其余组的和用阈值 2。

此例用于检验推理。它没有施加原磁面作用。式 (4)、(6) 只限制指定函数类中的 Rayleigh 商，不能由此排除含有这些分量的混合慢模，更不能把有限样本量代作[全层判据](../signs/PRODUCT.md)中的 $`G_j`$。
