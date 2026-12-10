# 真空矩到物理激发能上界

[研究总览](../RESEARCH_PLAN.md) · [下界接口](CERTIFICATE_INTERFACE.md) · [有限恒等式核验](../reproduce/check_interfaces.py)

## 1. 对易子直接给相对能量

在真实物理真空中，$`G\Omega=E_0\Omega`$。对定义域合法的局部规范不变算符 $`A`$，

```math
(G-E_0)A\Omega=[G,A]\Omega.
```

取 $`\widehat A=A-\omega(A)`$。如果方差非零，则

```math
\Delta\le\frac{\omega(\widehat A^\dagger[G,\widehat A])}
{\omega(\widehat A^\dagger\widehat A)}.
```

谱展开说明右边是能量差的正权平均，所以方向是上界。对有限算符族定义 $`S_{ij}=\omega(\widehat A_i^\dagger\widehat A_j)`$、$`D_{ij}=\omega(\widehat A_i^\dagger[G,\widehat A_j])`$，最小广义 Rayleigh 商仍是上界。有限 $`D-\gamma S\succeq0`$ 只能控制所测子空间。

一个反例是 $`G=\mathrm{diag}(0,1/10,3)`$，只取 $`A=|2\rangle\langle0|+|0\rangle\langle2|`$。精确矩为 $`S=1,D=3`$，但真实 gap 是 $`1/10`$。该例说明遗漏方向造成的逻辑障碍，与数值精度无关。

## 2. 单方格的精确 SU(2) 恒等式

四条边互不相同的基本方格取 $`W=\mathrm{Tr}(U_p)/2`$。磁项与 $`W`$ 都是乘法算符。角色乘法及 Casimir 给

```math
W=\chi_{1/2}/2,\qquad W^2=(1+\chi_1)/4,\qquad
hW=3W,\quad h(W^2)=8W^2-2.
```

电拉普拉斯的乘积法则给出算符恒等式

```math
[W,[G,W]]=2(1-W^2).
```

此处 $`hW`$ 表示拉普拉斯作用于函数 $`W`$；双对易子右侧为乘法算符。在有限体积，光滑 Wilson 乘法保持所需椭圆算符定义域。用基态平稳性得

```math
\omega(W[G,W])=\tfrac12\omega([W,[G,W]])=1-\omega(W^2).
```

记 $`w=\omega(W),q=\omega(W^2)`$，则

```math
\boxed{\Delta\le\frac{1-q}{q-w^2}}\qquad(q-w^2>0).
```

Haar 真空有 $`w=0,q=1/4`$，上界为 $`3`$。它在自由物理 gap 为 $`3`$ 的格子上饱和；在存在两边绕行的二维 $`L=2`$ 环面上仍是上界，但不饱和该环面的 $`3/2`$ gap。

## 3. 有限真空矩证书怎样使用

bootstrap 必须提供包含真实真空矩的认证允许区域。若证得 $`|w|\le w_+`$、$`q\ge q_-`$ 且 $`q_->w_+^2`$，由于 $`q\le1`$，便有

```math
\Delta\le\frac{1-q_-}{q_--w_+^2}.
```

对矩形允许区域取最坏情形会损失精度，但保持方向正确。更好的计算可保留 $`w,q`$ 的相关约束。不能把某个可行浮点矩点的商直接当成真空的认证上界。

本轮只重写并精确检查了这个接口，没有运行新的真空矩 SDP。早期 [infinite_su2 报告](../legacy/infinite_su2/研究报告.md) 已使用单方格方差与 Dirichlet 上界；接下来要增加的是由 SDP 自身改善真空矩输入的证据。

## 4. 无限体积和下界的边界

在已构造的物理真空 GNS 中，若零能核只有真空，中心化局部向量属于 $`K^{1/2}`$ 的定义域，则同一 Rayleigh 上界成立。用有界局部量和有限体积 Dirichlet 形式传递单方格关系，可以避免为了这个上界先建立全部无界电场词的核心。

若要求下界，需要 Poincaré 型不等式对完整二次型核心成立；若使用 $`K^2-\gamma K`$，则涉及 $`K`$ 的图范数核心。有限矩阵正性、有限词阶或普通 Hilbert 空间稠密性不能替代这一步。

## 5. 文献关系

Lin–Zheng 的 [2507.21007](https://arxiv.org/abs/2507.21007) 正文式 (6) 使用基态正性，附录 D 式 (D1) 给 adjoint 扇区 gap 上界。其开放颜色指标不属于本项目无外荷的物理激发算符。这里使用闭合 Wilson loop 完成对应的物理构造。

Cho–Gabai–Lin–Yeh–Zheng 的 [2511.08560](https://arxiv.org/abs/2511.08560) 扩展到连续时间两点函数的半正定界。该方法可指导后续激发谱上界与谱权重计算；有限探针的关联函数精度本身不排除不可见的低能方向。
