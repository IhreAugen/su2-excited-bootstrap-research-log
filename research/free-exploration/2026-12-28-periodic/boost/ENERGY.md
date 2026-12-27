# 两个有限试探态和一条带截距的电能界

[新下界](README.md) · [双变量重叠](../overlap/GRAM.md) · [上一版残差](../overlap/SCHUR.md) · [公式实现](energy.py)

固定[参数表](entries.csv)一行，右端点记为 $`R`$。用 $`B_L=-\min G_L`$ 表示整盒负能量，$`P_L=B_L/(3L^3)`$。要找同一个 $`b=b(r)`$，在 $`0\le r\le R`$ 满足
```math
B_3\le b,\qquad b-81P_4\le\varepsilon.
\tag{1}
```
主要损失来自在小盒上估计试探态遗漏的方向。这里保留电能分母对激发高度的依赖。高电能残差的代价因而更小。

## 1. 支撑线与区间延拓

用[六边星的推导](../overlap/SCHUR.md)取
```math
\lambda=\tfrac35,\quad q=\tfrac{9553}{250000}=0.038212,\qquad
b_0=\tfrac{168}{25}R^2,\quad k=1-R/\lambda,\quad d=81q R/\lambda-b_0 .
```
[两套装配](localstar.py)分别以逐球积分和 Laplace 分部积分计算低空间的 154 阶矩阵。高空间下界为 $`19/2+6q-6\lambda=766159/125000`$。由低空间带全部越界列的 Schur 补为正，[逐次保守取整与 Bareiss 消元](localstar.txt)得 $`G_3(\lambda)\ge-81q`$。故
```math
A_*:=G_3(R)+b_0\ge kh-d .
\tag{2}
```

采用中间归一化 $`\langle1,\psi(z)\rangle=1`$。$`p_j,\psi_j`$ 是 $`B_3(z),\psi(z)`$ 的逐阶系数。取
```math
b(r)=\sum_{j=2}^{14}p_jr^j+
\ell \left(2-\frac{r^2}{R^2}\right)r^{14}.
\tag{3}
```
$`\ell`$ 为表中的 `loss` 列。它给定一个候选上界。先检验 $`b(r)\ge168r^2/25`$，将两边之差除以 $`r^2`$ 验证符号。由 $`(R-r)^2\ge0`$，有
```math
A(r):=G_3(r)+b(r)\ge
\tfrac rR A_*+(1-\tfrac rR)(h-b_0).
\tag{4}
```
截距 $`-b_0`$ 使 (4) 的第二项也能在同一个比较中使用。对所有参数，$`3k\gt d\gt0`$ 且 $`3(1-k)+d\gt b_0`$。所以在中性空间扣除常数后的压缩上，$`h\ge3`$ 保证 $`A(r)\ge kh-d\gt0`$。另由 (4)，[线环与方格上的端点估计](GRAPH.md)只须做一次。

## 2. 小盒的 Schur 补

记 $`Q_0`$ 为平凡中心通量物理空间内扣除常数的投影。仍在边长 3，取
```math
\begin{aligned}
\Phi&=\sum_{i=0}^6 a_i\psi_i,\qquad
a_i=r^i\ (0\le i\le5),\qquad
a_6=r^6(1-\tfrac45 r^2),\quad a_7=0,\\ \mathcal R&=Q_0A(r)\Phi=hY+Z,\qquad
Y=\sum_{i=1}^7 y_i\psi_i,\quad Z=\sum_{i=1}^7 z_i\psi_i,\\ y_i&=a_i-ra_{i-1},\qquad
z_i=b\,a_i-r\sum_{j=2}^{7-i}p_j a_{i+j-1}.
\end{aligned}
\tag{5}
```
这里 $`z_7=0`$。第二行由 $`W\psi_j=h\psi_{j+1}+\sum_{m=2}^{j+1}p_m\psi_{j+1-m}`$ 逐项代入。取 $`D=kh-d`$ 在 $`Q_0`$ 上的限制。以 $`\Phi`$ 和 $`Q_0`$ 的像作直和，完成平方得 $`A(r)`$ 在中性物理空间非负的充分条件
```math
\langle\Phi,A(r)\Phi\rangle\ge
\langle\mathcal R,D^{-1}\mathcal R\rangle .
\tag{6}
```
分解成立是因为 $`\langle1,\Phi\rangle=1`$，而 $`Q_0 A Q_0\ge D`$ 使逆序比较有效。所有试探向量都是有限电表示多项式。

令 $`U=Z+(d/k)Y`$。以 $`\mathcal R=DY/k+U`$ 展开，右边恰等于
```math
\frac{\langle Y,hY\rangle}{k}
+\frac{2\langle Y,Z\rangle}{k}
+\frac d{k^2}\|Y\|^2+\langle U,D^{-1}U\rangle.
\tag{7}
```
向量取实。$`Q_0`$ 里电能为 3 的向量由所有基本方格特征标张成，其余电能至少 $`9/2`$。这是因为三个周期均为奇数，中性要求总二倍自旋之和为偶，又没有二步环。$`U`$ 保持平移和立方群不变，因而在电能 3 的投影只能沿 $`\psi_1=W/3`$。置
```math
F=\frac{|\langle\psi_1,U\rangle|^2}{N_{11}},\qquad
\langle U,D^{-1}U\rangle\le\frac F{3k-d}+
\frac{\|U\|^2-F}{9k/2-d}.
\tag{8}
```
这里 $`N_{ij}=\langle\psi_i,\psi_j\rangle`$，$`h_{ij}=\langle\psi_i,h\psi_j\rangle`$。据同一分解，
```math
F_7=N_{17}^2/N_{11},\qquad
N_{77}\le F_7+\tfrac29(h_{77}-3F_7).
\tag{9}
```
(7) 和 (8) 的合并上界中 $`N_{77}`$ 的系数恰为 $`dy_7^2/k^2+(z_7+dy_7/k)^2/(9k/2-d)`$，因为 $`z_7=0`$，故可以代入 (9)。此处保留了其余全部交叉项，尤其是 $`\langle Y,Z\rangle`$。检查 (6) 的左边减去合并上界，其前十四项精确为零，余下多项式除以 $`r^{14}`$ 后在全区间严格为正。原点由等号包括。唯一严格正的真空为中心中性，由此得到 (1) 左式。

## 3. 大盒试探与输入的阶数

边长 4 时，下标改指该盒。取 $`\Xi=\sum_{i=0}^6 r^i\psi_i+a_7 r^7\psi_7`$，此处 $`a_7`$ 取表中的 `a7` 列。设 $`J=\langle\Xi,G_4\Xi\rangle`$，$`N^+`$ 为在范数平方中按 (9) 代入所得的上界。[四周期的电谱和交错变号](../overlap/SCHUR.md)给出 (9) 以及 $`W_{77}=0`$。验证
```math
N^+\gt0,\qquad -J\ge0,\qquad
(\varepsilon-b)N^+-\tfrac{81}{192}J\gt0 .
```
变分原理给 $`81P_4\ge-81J/(192N^+)\ge b-\varepsilon`$，完成 (1)。

用到的 $`h_{77}`$ 由真空方程在两个变量的恒等式确定。压力需要十四阶，重叠只要十三阶。[计算表](check.txt)给出向下舍入的 Bernstein 系数下界，依次对应 (3) 的二次下界、(6) 的判别式、$`N^+`$、$`-J/r^2`$ 和最后的比较。另有[分段有理区间验证](validate.txt)。所有不等式只作用于有限个具体矩阵元，未假设真空序列在 $`R`$ 收敛。
