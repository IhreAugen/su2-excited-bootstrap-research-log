# 总和湮灭乘积真空时的局部估计

[动量定理](README.md) · [单边密度](DENSITY.md) · [有限维核验](check.py)

设 $`\mathbf0=\bigotimes_e 1_e`$，每个 $`1_e`$ 是某个 Hilbert 空间的单位向量，单边维数任意。记 $`Q_e=I-|1_e\rangle\langle1_e|`$。取归一态 $`\phi`$，令 $`p=\sup_e\langle\phi,Q_e\phi\rangle`$。在有限周期格上令

```math
B=\sum_\alpha B_\alpha,\qquad B_\alpha=B_\alpha^*,
\qquad B\mathbf0=\langle B\rangle_{\mathbf0}\mathbf0 .
```

$`B_\alpha`$ 支撑在半径 $`R_\alpha`$ 内，按链路起点取周期最大范数。若下式右端的和绝对收敛，则有体积无关的常数 $`C`$，使

```math
|\langle B\rangle_\phi-\langle B\rangle_{\mathbf0}|
\le C p\sum_\alpha(1+R_\alpha)^7\|B_\alpha\|.
\tag{1}
```

若逐项都湮灭乘积真空，只需三次方。这里**只有总和**满足真空本征条件。用单项的 Cauchy–Schwarz 一般只能得到 $`\sqrt p`$。

### 证明

在全体边上任意固定一个全序。在支撑区域 $`Y=Y_\alpha`$ 上记 $`P_Y=|0_Y\rangle\langle0_Y|`$ 为区域乘积投影，$`Q_Y=I-P_Y`$，$`b=\langle B_\alpha\rangle_{\mathbf0}`$。在其原支撑内分解

```math
B_\alpha-b I= Q_Y(B_\alpha-b I)Q_Y
 + |v_\alpha\rangle\langle0_Y| + |0_Y\rangle\langle v_\alpha|,
\qquad v_\alpha=Q_Y B_\alpha |0_Y\rangle .
```

首项的期望绝对值至多 $`2\|B_\alpha\||Y|p`$，因为 $`Q_Y\le\sum_{e\in Y} Q_e`$。

将 $`v_\alpha`$ 补区域外真空成为全空间向量 $`\widehat v_\alpha`$，则 $`\sum_\alpha\widehat v_\alpha=0`$。用对易的 $`Q_e`$ 把**所有**非真空占据模式按同一个规则分组。取占据集合的最小边 $`u`$，再取其到全部占据边的最大距离 $`j`$。组标签为 $`(u,j)`$。记这一组在 $`\widehat v_\alpha`$ 上的投影为 $`v_{\alpha,u,j}`$。每组的向量也各自和为零。

在一项里非空标签最多 $`|Y|(2R_\alpha+1)`$ 个，因 $`u\in Y,\ j\le2R_\alpha`$。同一标签的所有向量在以 $`u`$ 为心半径 $`j`$ 的公共盒 $`Z`$ 之外为真空。对这样的向量 $`v`$，定义 $`C_W(v)=|v_W\rangle\langle0_W|`$ 在 $`W`$ 之外张量恒等，其中 $`v=v_W\otimes0_{W^c}`$。这里可分别取 $`W=Y,Z`$。将上述产生项按标签拆开，再从每一项减去

```math
C_Z(v_{\alpha,u,j}).
```

总和不变，因为固定标签时 $`Z`$ 与 $`\alpha`$ 无关，向量之和为零。差 $`C_Y(v)-C_Z(v)`$ 在 $`Y\cup Z`$ 上真空入射时为零，其伴随同样为零。该差及伴随在 $`\phi`$ 上的期望绝对值合计至多

```math
4\|B_\alpha\|\,|Y\cup Z|\,p .
```

最后 $`|Y|,|Y\cup Z|\le C(1+R_\alpha)^3`$。将标签数的四次方与体积三次方相乘即得 (1)。即使支撑绕过周期缝，共用的最小边与半径规则仍适用。可数和在固定有限格上按范数收敛，分组求和合法。

如果没有真空本征条件，取一条边的 $`|1\rangle\langle0|+|0\rangle\langle1|`$ 作用在 $`\sqrt{1-p}|0\rangle+\sqrt p |1\rangle`$，就得到 $`2\sqrt{p(1-p)}`$。故真空到非真空的矩阵元必须处理。
