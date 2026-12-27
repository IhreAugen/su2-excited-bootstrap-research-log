# 从两个小周期盒得到体积一致的全物理隙

[双变量重叠积分](GRAM.md) · [基态能的两侧比较](SCHUR.md) · [全部热激发](FLUX.md) · [复算及失败记录](REPLAY.md) · [四方向传播](../ratios/STRETCH.md)

**定理。** 空间为三维周期立方格，链路空间是完整的 $`L^2(\mathrm{SU}(2))`$，时间连续。取无外荷物理空间，保留全部中心通量。记
```math
G_L=H_L/\kappa=h-rW,\qquad
h=-\tfrac14\sum_e\Delta_{S^3,e},\qquad
W=\sum_p\tfrac12\operatorname{Tr}U_p.
```
每个无向面计一次。若 $`m_L`$ 是 $`G_L`$ 的第一激发与基态之差，则
```math
\boxed{\displaystyle 0\le r\le\frac7{20}\quad\Longrightarrow\quad
\inf_{L\ge3} m_L\ge\frac1{380}.}
\tag{1}
```
这里是固定格距的有限体积一致界。证明在边长 3 估计物理热迹，在边长 4 只用一个有限电多项式试探态。大体积由正传递核推出，无须在变大或改变耦合的格子上跟踪任何低能带。

## 核心问题

[原有十四阶表](../periods/README.md)只能给出真空压力差的多项式部分。利用真空方程，还能从这些系数和一张重叠表算出一对有限试探态的**真实**矩阵元。再用小盒常数补空间上的正下界控制遗漏方向，就可以把级数余项的问题换成有限次多项式不等式。下列证明只在原点附近用到级数定义，在目标区间只使用有限向量和完整算子。

## 从有限输入到 (1)

写 $`Z_L(T)=\operatorname{Tr}_{\rm phys} e^{-TG_L}`$，$`B_L=-\min G_L`$ 为总负基态能，$`P_L=B_L/(3L^3)`$。设 $`b`$ 为边长 3 的总负基态能上界。在整个区间上有

| 所需估计 | 已证常数或构造 | 证明 |
| --- | --- | --- |
| $`B_3\le b`$ | $`b=\sum_{j=2}^{14}[z^j]B_3(z)\,r^j+\tfrac{25}{2}r^{14}`$ | [常数块的 Schur 补](SCHUR.md) |
| $`b-81P_4\le\varepsilon`$ | $`\varepsilon=0.0000197`$ | [七阶试探态](SCHUR.md) |
| $`Z_3(57)e^{-57b}\le 1+u_1+u_2`$ | $`u_1\le0.000072700440,\ u_2\le0.000006762008`$ | [直线、方格及其余物理谱](FLUX.md) |

取 $`T=57`$，大盒时长为 $`4T/3=76`$。从大盒热迹保留真空一项，并用 $`\log(1+x)\le x`$，
```math
\begin{aligned}
S_{3,4}(T)&=\frac{256}{81}\log Z_3(T)-\log Z_4(4T/3)\\ &\le\frac{256}{81}\left[T(b-81P_4)+u_1+u_2\right]\\ &\lt0.003801\lt0.0039 .
\end{aligned}
\tag{2}
```
系数来自 $`(4/3)^4`$ 与 $`3\cdot4^3(4T/3)=256 T`$。由[已证相邻盒定理](../ratios/README.md)的 $`3\to4`$ 行，所有整数 $`L\ge3`$ 满足 $`T m_L\ge0.15`$。相除即得 (1)。该行包含 55 次伸长、14 个有限覆盖区间和无穷加倍尾。经[分数](../ratios/check.txt)和 [Arb](../ratios/interval.txt) 两种方式核验。

[主计算](bridge.txt)直接用未舍入的热贡献得到 $`S_{3,4}\le0.003800059092`$。另一套[独立验证](alternate.txt)对高自旋使用更宽的动力学空间计数，得到 $`S_{3,4}\le0.003803649276`$，也通过同一门槛。两个数都是上界。

## 适用范围

[第一篇的漂移界](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap)在其重合区间内给出强得多的下界，例如 $`L\ge6,\ r\le2/9`$ 时为 $`0.360`$。本证明扩展了可达耦合和小周期覆盖范围。$`r=1`$ 的体积一致下界仍未解决。[原单面试探为什么不足](../hinges/README.md)和此处的变分证书使用同一热迹判据，但试探态及所处耦合区间不同。

标准库快速复跑在本目录执行 `python3 -BOS replay.py`。[完整重建](REPLAY.md)重算两套重叠表和两组局部矩阵。
