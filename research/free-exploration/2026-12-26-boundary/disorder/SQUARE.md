# 一个孤立方格上的两种精确尺度

[多面结论](README.md) · [连续群平均](FOREST.md) · [整数验证](square.py) · [最终输出](square.txt) · [最初的精度失败](square-initial.txt)

这是一项独立归一化检验。空间图**只有一个方格、四条边**，没有其余磁面和外荷。取 $`G=h-rW`$，$`C_e=-\Delta_e/4`$。任意非空的两侧边分割下，设 $`\rho_A`$ 为真空的单侧偏迹。令 $`Z`$ 只翻转一条边。这里证明

```math
\lim_{r\to\infty} r^{3/4}\|\rho_A\|
  =\frac{2^{11/4}}{\sqrt\pi},\qquad
\lim_{r\to\infty}-r^{-1/2}\log\langle Z\rangle=4(\sqrt2-1).
\tag{1}
```

第一项的证明取一段连续边对剩下的一段。若两侧交替，各自包含两段，额外方向重数只会减小非平凡表示的单个特征值，最大值仍由常表示给出。第二项给出[虚时间插入上界](PULSE.md)中 $`\sqrt r`$ 尺度的独立例子。这两条极限不保证三维格的常数或幂次相同。

## 1. 规范约化和偏迹

沿一棵树固定三条边后，只剩整圈积的共轭类，令其角度为 $`\theta`$。把类函数乘 $`\sqrt{2/\pi}\sin\theta`$，映到区间 $`(0,\pi)`$ 上的 Lebesgue 空间。归一字符基 $`\chi_n=\sin((n+1)\theta)/\sin\theta`$ 的电能为 $`4(n/2)(n/2+1)=n(n+2)`$，磁半迹乘法的上下副对角均为 $`1/2`$。故一维算符为

```math
-\frac{d^2}{d\theta^2}-1-r\cos\theta,\qquad
u_r(0)=u_r(\pi)=0 .
```

取归一正基态 $`u_r`$，字符系数 $`a_n=\sqrt{2/\pi}\int u_r(\theta)\sin((n+1)\theta)d\theta`$。连续边分割时，展开 $`\operatorname{Tr}(D_n(A)D_n(B))`$ 并用 Haar 正交，得到 $`(n+1)^2`$ 个相等的 Schmidt 系数 $`|a_n|/(n+1)`$。若交替则有 $`(n+1)^4`$ 个 $`|a_n|/(n+1)^2`$，因为每边各留一个正交矩阵元。由 $`|\sin(d\theta)|\le d\sin\theta`$，两种情形共同给出

```math
\|\rho_A\|=a_0^2,\qquad
\langle Z\rangle=\sum_n(-1)^n |a_n|^2
 =\int_0^\pi u_r(\theta)u_r(\pi-\theta)\,d\theta\gt0 .
\tag{2}
```

## 2. 最大 Schmidt 权重

取 $`\ell=(r/2)^{1/4}`$，$`\xi=\ell\theta`$，$`v_r(\xi)=\ell^{-1/2}u_r(\xi/\ell)`$。将能量加 $`1+r`$ 后除以 $`\ell^2`$，新区间的势为

```math
V_\ell(\xi)=2\ell^2(1-\cos(\xi/\ell)),\qquad
4\xi^2/\pi^2\le V_\ell(\xi)\le\xi^2 .
```

势在紧集上一致趋于 $`\xi^2`$。取紧支试探，再逼近半线 Dirichlet 谐振子的最低态，能量上极限至多 3。下界使零延拓的 $`v_r`$ 具有一致一阶 Sobolev 范数和一致二阶空间矩，局域紧性及尾部控制给强二范数子列极限。先取固定窗口内能量下极限，再放大窗口，得到半线谐振子的试探能量下界 3。其简单正最低态是 $`2\pi^{-1/4}\xi e^{-\xi^2/2}`$，可由全线最低奇态直接验证。所以全列趋向此函数，且在紧区间上一致收敛。

再用 $`\xi^2 v_r`$ 测试本征方程，记缩放能量为 $`\mu_\ell`$，分部积分得

```math
\int \xi^2|v_r'|^2+\int \xi^2 V_\ell v_r^2
       =1+\mu_\ell\int \xi^2 v_r^2 .
```

因此四阶空间矩一致有界，由 Cauchy 得 $`\int_R^\infty \xi |v_r|=O(R^{-1/2})`$。在 $`\ell^{3/2}a_0`$ 的积分中就可以将 $`\ell\sin(\xi/\ell)`$ 换成极限 $`\xi`$。结果为 $`2\pi^{-1/4}`$，即 (1) 的第一式。

## 3. 中心重叠的指数

取 $`\varepsilon=r^{-1/2}`$，$`V=1-\cos\theta`$，$`e_r=(E_0+1+r)/r`$。上节给出 $`e_r/\varepsilon\to3/\sqrt2`$。令

```math
G(\theta)=\int_0^\theta\sqrt{1-\cos s}\,ds
      =2\sqrt2(1-\cos(\theta/2)),\qquad
L=-\varepsilon^2\partial_\theta^2+V-e_r .
```

对 $`b_\alpha=e^{-\alpha G/\varepsilon}`$，

```math
L b_\alpha/b_\alpha=(1-\alpha^2)V+\varepsilon\alpha G''-e_r .
```

固定 $`0\lt\delta\lt1`$，取 $`\theta_0=R/\ell`$，其中 $`R`$ 足够大且固定。对充分大的 $`r`$，在 $`[\theta_0,\pi]`$ 上 $`V-e_r`$ 严格为正，$`b_{1-\delta}`$ 为上解，$`b_{1+\delta}-b_{1+\delta}(\pi)`$ 为下解。前者因 $`V(\theta_0)/\varepsilon\to R^2/\sqrt2`$ 可任意大，后者用 $`G''\le1/\sqrt2`$ 且减去常数只降低 $`L`$ 作用的值。由前节紧集收敛，$`u_r(\theta_0)/\sqrt\ell`$ 趋于一个严格正数，$`G(\theta_0)/\varepsilon`$ 有界。取两个只依赖 $`\delta,R`$ 的正常数作边界比较，由一维最大值原理得

```math
c\sqrt\ell\,[b_{1+\delta}(\theta)-b_{1+\delta}(\pi)]
\le u_r(\theta)\le C\sqrt\ell\, b_{1-\delta}(\theta).
```

上界在 $`[0,\theta_0]`$ 也由紧集收敛成立。$`G(\theta)+G(\pi-\theta)`$ 在 $`\pi/2`$ 最小。在 (2) 中全区间用上界，取中点的任意固定小邻域用下界，后者扣去的常数相对指数小。取对数乘 $`-\varepsilon`$，再令邻域和 $`\delta`$ 趋零，得到 $`2G(\pi/2)=4(\sqrt2-1)`$。

## 4. 如何核验极小的正数

[程序](square.py)先用有限三对角的反向比值递推和 Newton 步提出近似向量，随后把能量 $`z`$ 和向量全部转成有理数。下列检查使用整数。

* 计算整个半无限算符的残差，包括最后一列向外的 $`-r/2`$。除以向量模后至多为输出的 $`\delta`$。
* 在第 $`n`$ 列切开唯一的一条键，左右两端对角各减 $`r/2`$，由平方非负得到原算符的下界。下段尾部至少 $`n(n+2)-r`$。给定 $`a=\lfloor z\rfloor+7/3\gt z+1`$，验证高块在 $`a`$ 上方，低块的前导子式符号序列只有一次变化。故 $`a`$ 以下至多一个能级。残差保证 $`[z-\delta,z+\delta]`$ 内有一个能级，它只能是真空。
* 近似单位向量在真空补空间的模至多 $`\delta`$。因此中心对合期望的绝对误差至多 $`2\delta`$，每个方向块概率和其最大值误差至多 $`\delta`$。打印的十进制另有末位舍入。

最初每个点只要求残差小于 $`10^{-22}`$。在 $`r=10^4`$ 上，中心交错和给了约 $`-8\cdot10^{-58}`$，在所证误差内无法判号。[原输出](square-initial.txt)可用 `--initial` 重放。扩大维度并提高精度后，第一次尝试用 $`\lfloor z\rfloor+2`$ 作阈值，$`r=4`$ 时恰为零，首个前导子式为零。改用上面的分母三阈值，二倍整数矩阵不可能在这个有理非整数处有本征值。最终另验中心交错和大于 $`10^{12}\delta`$。在 $`r=10^4`$ 得 $`1.1899810312\cdot10^{-69}`$，在 $`10^6`$ 得 $`2.9597161754\cdot10^{-716}`$，后者的残差小于等于 $`10^{-824}`$。定理 (1) 的证明不使用这些数据。
