# 在同一格上放置两份低激发，比对谱窗维数

[主定理](ZERO.md) · [选区证明](PIN.md) · [谱窗秩](RANK.md) · [滤波](FILTER.md) · [几何核验](pinning.py)

使用[选区式 (1)](PIN.md)所得稀疏支撑 $`Y`$、顶点 $`z`$、归一物理向量 $`v`$。它有某个中心通量 $`b_0`$，与乘积真空正交。令 $`Z=Y^R`$，仍然稀疏，且 $`\{z\}^R\subset Y`$。所有步骤在同一有限周期格上进行，**没有**将原模型的激发能换成两个无相互作用系统的能量。

## 1. 制备与能量差

在 $`Y`$ 内取秩一算符

```math
C=|v_Y\rangle\langle0_Y|\otimes I_{Y^c},\qquad
v=v_Y\otimes0_{Y^c}.
```

它范数为一，满足 $`C\mathbf0=v`$。单一规范变换是各边上左右旋转的乘积，外部常数保持不变，故 $`v_Y`$ 在作用于 $`Y`$ 的那一部分下不变，$`C`$ 保持规范。同理每个中心对合的共轭给 $`C`$ 乘相应的通量符号。

在乘积表示用[平台型核](FILTER.md)作能量差滤波，记 $`A=\mathcal F_b(C)`$，其中 $`\widehat b=1`$ 于 $`[-a_2,a_2]`$，支撑在 $`(-a_3,a_3)`$。于是

```math
\|A\|\le\|b\|_1,\qquad
\|A\mathbf0-v\|=O(M^{-\infty}),\qquad
\|A-B\|=O(M^{-\infty})
```

对某个支撑在 $`Z`$ 的算符 $`B`$ 成立。第二项用 $`a_1\lt a_2`$ 与选区能量误差，第三项用局域滤波和半径 $`R`$。只要求 $`|Y|\le M`$ 来吸收支撑大小。

## 2. 两个平移

记 $`A_u,B_u,v_u`$ 为按 $`u`$ 平移的版本。取所有满足 $`(Z+u)\cap(Z+w)=\varnothing`$ 的有序平移对 $`(u,w)`$。坏的相对位移至多 $`|Z-Z|\le |Z|^2=o(M)`$ 种，所以好对数至少为 $`(1-o(1))M^2`$。

对每个好对，记 $`v_{uw}`$ 为在两个不交区域分别放入 $`v_u,v_w`$、其余取局部真空的归一乘积向量。由不交支撑的张量积及上一节，

```math
\|A_u A_w\mathbf0-v_{uw}\|
\le \|(A_u A_w-B_u B_w)\mathbf0\|
+\|B_u B_w\mathbf0-v_{uw}\|
=O(M^{-\infty}).
\tag{1}
```

在第一项中只需范数界，第二项中用 $`B_u\mathbf0,B_w\mathbf0`$ 各自的近似。两个真正滤波算符无须彼此对易。

令 $`P`$ 为 $`D'`$ 在**零中心通量物理空间、全部动量、相对能量 $`[0,2a_3]`$** 的谱投影。滤波保持 $`C`$ 的通量变换律。两次施加后通量相加模二为零，每次能量最多升 $`a_3`$，由离散谱展开可知

```math
A_u A_w\mathbf0=P A_u A_w\mathbf0,\qquad
\langle v_{uw},P v_{uw}\rangle\ge1-o(1)
\tag{2}
```

对全部好对一致。不能只根据两份单体试探能的期望来推断这样的谱窗结论。

## 3. 允许双激发重叠的秩估计

在同时测量 $`Q_x`$ 的占据集合 $`S`$ 上，定义事件投影

```math
J_{uw}=\mathbf1\{|S|\le2|Y|,\,
S\cap\{z+u\}^R\ne\varnothing,\,
S\cap\{z+w\}^R\ne\varnothing\}.
```

选区的两个支撑条件给 $`|v_{uw}\rangle\langle v_{uw}|\le J_{uw}`$。对任一固定 $`S`$，有占据的半径 $`R`$ 盒中心数至多 $`|S|(2R+1)^3`$。故逐模式有

```math
\sum_{\text{好对 }(u,w)} J_{uw}
\le \left(2|Y|(2R+1)^3\right)^2 I=o(M)\,I .
```

取与 $`P`$ 的迹内积，由 (2) 得

```math
(1-o(1)) M^2
\le\sum_{\text{好对}}\langle v_{uw},P v_{uw}\rangle
\le o(M)\operatorname{rank} P .
\tag{3}
```

另一方面，$`4a_3\lt d=\liminf d_L(r_L)`$，[秩估计](RANK.md)给

```math
\operatorname{rank}P\le M(1-4a_3/d_L(r_L))^{-1}=O(M),
```

与 (3) 矛盾。此处不需要知道双副本在**指定**动量的投影非零，也没有假定不同标记对的态彼此正交。
