# 把多个顶点的角动量配对放在一起估计

[短盒问题](README.md) · [六腿星比较](../../2026-12-26-boundary/pressure/README.md) · [旧的逐点极分解](../cube2/POLAR.md) · [权重与支撑](vertex/1127) · [复算](vertex/replay.py)

在 $`A=(2,3,3)`$、$`r=1`$，记 $`G_j=h-W_\sigma`$，$`W_\sigma=\sum_p\sigma_p\operatorname{Tr}(U_p)/2`$。$`j=0,1,2`$ 表示有磁缝的长轴数。$`h=q/4`$，$`q=\sum_e n_e(n_e+2)`$，$`n_e`$ 为链路的二倍自旋。$`E_i`$ 是物理空间的谱，按重数从基态 $`i=0`$ 起计。短向平行边分开。设置

```math
a_i=E_i+4.47,\qquad V_j(u)=\sum_{i\ge1}e^{-u a_i},\qquad U_j(u)=e^{-u(B_{A,j}-4.47)} V_j(u),\quad B_{A,j}=-E_0 .
```

**结果。** 三种磁缝分别有 $`B_{A,j}-4.47\gt 0.002518,0.001403,0.000302`$，见[真空收缩](sector_heat.py)。下表每个上界同时适用于 $`V_j`$、$`U_j`$ 和正短向电通量的 $`U_j^+`$。最右列为 [PHASE](PHASE.md) 的同量上界。

| $`u`$ | $`t`$ | $`z`$ | 包括辅助基态的上界 | 扣去的下界 | $`V_j(u)`$ 上界 | 旧值 |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2.04 | 1.66408 | 196.665734 | 2.574602 | 195 | 619 |
| 5.5 | 2.08 | 1.64566 | 157.284086 | 3.124884 | 155 | — |
| 6 | 2.13 | 1.63851 | 132.677165 | 3.806155 | 129 | 410 |
| 7 | 2.22 | 1.61294 | 108.511243 | 5.840564 | 103 | — |

使用 $`V_j(6)\lt 129`$ 和[原有低能谱下界](STRIP.md)，目标 $`U_j(T)\lt 0.020`$ 的首个充分整数时间依次为 63、64、64，$`U_j^+(T)\lt 0.003`$ 的为 62、62、63。[两种算法](vertex/times.py)对同一上界检验了相邻两个整数。这里固定低能谱估计，单独考察迹预算的作用。两者同时满足的时间从 65 降到 64。这个时间还不能保证跨边界递推所需的压力差。

## 1　同一个出发态面对多张方格

以二周期盒 $`C=(2,2,2)`$ 证明新的每面压力上界

```math
\lambda=1127/1000,\quad b=10771/100000,\qquad h-\lambda W+24b\succeq0 .
\tag{1}
```

固定真实链路标号 $`i`$，对应物理空间为每个顶点单态空间的张量积。令 $`T_e`$ 表示从 $`i`$ 经单面跃迁 $`e`$ 到某个实际标号的块。此处 $`e`$ 包含四条边上的升降选择。它的目标轨道记为 $`j(e)`$。令 $`w_e=\lceil 10^9\|T_e\|\rceil`$。沿用[角点映射](../recouple/README.md)，面在某个顶点碰到二倍自旋 $`a,b'`$，变化为 $`s,t\in\{-1,1\}`$。写 $`C_n=n(n+2)`$。两腿先耦合到 $`c`$ 的投影为 $`P_c`$，每种通道的奇异值平方为

```math
u_c=\frac{2(a+1+s)(b'+1+t)-st(C_c-C_a-C_{b'})}{4(a+1)(b'+1)} .
```

取非零跃迁。对这两腿非零、顶点至少有四条非零腿且单态维数大于一的角，保留

```math
M_{ev}=\sum_c\frac{\lceil10^6\sqrt{u_c/\max_\ell u_\ell}\rceil}{10^6} P_c .
```

其余角和不参与的顶点取单位阵。于是 $`0\preceq M_{ev}\preceq I`$ 且 $`10^9|T_e|\preceq w_e\bigotimes_v M_{ev}`$。对一个固定出发标号，收集所有跃迁所用的顶点，按单态维数和顶点编号排序，顺次并组，每组维数乘积不超过 32。若 $`e`$ 碰到 $`k_e\gt 0`$ 组，则

```math
I-\bigotimes_v M_{ev}\succeq
\frac{1}{k_e}\sum_{g\ {\rm touched}}\left(I-\bigotimes_{v\in g}M_{ev}\right).
\tag{2}
```

右端各项在组外张量单位阵。不同组作用在不同因子上，总乘积不大于任一组的乘积，取平均即得。$`k_e=0`$ 时右端按零计。组内保留乘积。同一顶点上不同面的配对投影一般不交换，这些算符只相加，证明没有把它们同时对角化。顶点间有纠缠的态同样满足 (2)。

## 2　从有限个矩阵恢复全空间型不等式

只在 $`C`$ 的压力计算中利用正基态的零通量和空间群不变性。去掉常数和 24 个单方格标号，记其余零通量空间为 $`\mathcal R`$。取[分层支撑](../window52/PRESSURE.md)

```math
P=h+24b-S(q),\qquad L=\tfrac{\lambda}{1.5}(h+24\cdot0.30931).
```

$`S`$ 由 [case.json](vertex/1127/case.json) 的整数除以 $`10^7`$ 给出，覆盖 $`q\le60`$ 需要的所有层以及高区的一步邻居。其它高层取 $`S=h+24b-L`$。二分图与 Gauss 约束保证 $`q`$ 为偶。表中支撑为正，未列出的公式在 62 已为正且斜率为正。由六腿星比较，$`L-\lambda W\succeq0`$。低区读入[正整数权重](vertex/1127/case.gz) $`x_i\gt 0`$、$`0\le y_i\le x_i`$，取 $`f_i=y_i/x_i`$，高区取 $`f_i=1`$。从 $`P-\lambda W`$ 减去 $`f(L-\lambda W)f`$，高区之间的跃迁消失。

写 $`M=10^9`$，$`K_{ij}=\sum_{e:i\to j}w_e`$，每个轨道以一个出发标号为准，$`m_i`$ 为轨道大小。剩余跃迁的系数非负。极分解在两端给

```math
2\operatorname{Re}\langle v_j,T_e v_i\rangle\le
(x_j/x_i)\langle v_i,|T_e|v_i\rangle+
(x_i/x_j)\langle v_j,|T_e^*|v_j\rangle .
```

记 $`D_j=\lfloor M(P_j-L_j)/\lambda\rfloor`$。逐一验证相邻高层 $`D_j\gt 0`$。流入非零的高点取

```math
x_j=y_j=1+\left\lfloor
\frac{\sum_{i\ {\rm low}}m_i K_{ij}(x_i-y_i)}{m_j D_j}
\right\rfloor .
```

这是用 $`m_iK_{ij}=m_jK_{ji}`$ 和标量范数直接满足高行。零流入点可取任意正权，程序用零占位。其余无邻接的高行只需 $`P-L\ge0`$。低行先用纯标量

```math
v_i=\lfloor MP_i/\lambda\rfloor x_i^2-\lceil ML_i/\lambda\rceil y_i^2-
\sum_j K_{ij}(x_ix_j-y_iy_j) .
```

对 $`v_i\le10^4 x_i^2`$ 的行，按 (2) 逐组证明

```math
A_{ig}:=\sum_{e\ {\rm touching}\ g}
\frac{w_e(x_ix_{j(e)}-y_iy_{j(e)})}{k_e}\left(I-\bigotimes_{v\in g}M_{ev}\right)
\succeq 1000x_i^2 d_{ig} I .
\tag{3}
```

$`d_{ig}`$ 为[候选文件](vertex/1127/target.gz)中按出发编号及组序排列的非负整数。只在低行利用这一项。把代表元的分组连同各个腿的编号经格对称搬到轨道内任一标号，得到相同标量下界，不要求整个态有空间对称性。由上面的极分解式乘 $`M x_i^2/\lambda`$，现在只需 $`v_i+1000x_i^2\sum_g d_{ig}\gt 0`$。各行均满足，除以 $`M x_i^2/\lambda`$ 后至少为 0.000171850921。故在 $`\mathcal R`$ 有 $`h-\lambda W+24b\succeq S`$。先在有限 Peter–Weyl 和上相加，再对动能型域取闭包。

最后令 $`A_C=h-\lambda W+24b`$、$`\phi=W1`$。空间不变部分的单方格方向只有 $`\phi`$。在该部分取 $`Q`$ 投影到常数和 $`\phi`$ 的正交补。用同一组[分层内积](../cube2/moments.txt)和参数表的 `trial_1e9` 除以 $`10^9`$，将常数分量固定为 1 的基态芽的一至六阶列线性组合为 $`v`$。验证 $`\langle \phi,v\rangle\ne0`$ 以及

```math
\langle v,A_C v\rangle-\frac{\lambda^2|\langle\phi,v\rangle|^2}{24b}
-\sum_{q\gt 0}\frac{\|\mathbf1_{\{4h=q\}}QA_Cv\|^2}{S(q)}
\ \ge\ 0.000375042638 .
```

每个不变态可写作 $`a1+cv+Qw`$。先对常数再对 $`Qw`$ 完全平方，得 (1)。[两种收缩方法](../window52/PRESSURE.md)共享上游矩。有限列只用作试探向量。最后按[三轴反射比较](../cube2/SIGNED.md)，任意符号和任意各周期至少为 2 的盒上 $`h-\lambda W_\sigma+N b\succeq0`$，其中 $`N`$ 为面数。

## 3　证书怎样检查

- [跃迁带](vertex/tape.py)在一次性副本中记录每个有效角的顶点、六腿中的非零标号、配对的实边及两个升降号。[重建程序](vertex/histogram.py)使用最高权算法，逐出发行比较 2,283,976 个有角记录的跃迁，含 1 至 4 个角。其余跃迁仍进入标量 $`K`$。低区一共 38,241 行，同一组权重去掉 (3) 有 33,197 行非正。这一对照只针对本组权重。
- [第一路](vertex/polars.py)用非交叉反对称括号构造单态基。每腿单项式 $`x^{n-r}y^r`$ 的内积权为 $`(n-r)!r!`$。核对基数、Gram 秩以及两腿 Casimir 在此基中的不变性和自伴性，以插值造各 $`P_c`$ 并验幂等、秩和分解单位。[逐组验证](vertex/exact.py)将 (3) 的差清分母为 $`D`$，计算 $`\det(tI+D)`$。$`D`$ 关于正定 Gram 自伴，谱实。多项式全部系数非负且首一，故无正根，排除任何负本征值。
- [第二路](vertex/cross_local.py)从零权空间取升算符的核。升腿乘一个变量，降腿以反对称张量作微分，两腿再以反对称张量合并。直接构造 $`T^*T`$，从特征多项式求有理根并重建归一化正算符。1,130 个非平凡局部算符全部通过换基核对。[第二组矩阵](vertex/cross_blocks.py)独立分组并直接构造对称二次型。分数自由消元的置换为恒等，逐项检验对称三角因子、枢轴和缩放。39,846 组、2,622,006 项、356,820 个正主元。两路共享标号清单、权重和整数目标。
- [第一路结果](vertex/primary.txt) · [第二路结果](vertex/alternate.txt) · [几何结果](vertex/geometry.txt)。上游标量范数的有界整数范围和高区覆盖见[窗口扩大](EXTEND.md)。角点六腿编码每条腿小于 10，编码整数小于 $`10^6\cdot144\cdot18`$，用 64 位。矩阵计算用任意精度整数和有理数。

## 4　全局比较后扣去辅助基态

对表中各行，$`0\lt z\lt t\lt u`$、$`(u-z)/(u-t)=\lambda`$。算符恒等式

```math
uG_j=(t h-zW_\sigma)+(u-t)(h-\lambda W_\sigma)
```

与 (1) 的反射推广给出逐序号本征值比较。令 $`\mathcal F(t,z)`$ 为[四森林和立方体收缩](PHASE.md)对 $`\operatorname{Tr}_{\rm phys}\exp(-th+zW_\sigma)`$ 的上界。以[短盒的八阶列](sector_heat.py) $`\psi_n`$ 构造 $`v_j=\sum_{n=0}^8(z/t)^n\psi_n`$，记 $`\ell_j`$ 为 $`zW_\sigma-th`$ 在该向量上的 Rayleigh 商。逐序号比较可从 $`i=1`$ 开始，故

```math
V_j(u)\le\exp\big((u-t)54b-4.47u\big)
\left(\mathcal F(t,z)-\exp(\min_j\ell_j)\right).
```

扣掉的是辅助谱序号 0 的贡献下界。需要压力式在整个物理空间成立，第一步只在激发子空间成立的比较一般不能这样扣除。计算见[整数传递和 13 点求积](vertex/thermal.py)与[独立的荷枚举和 14 点求积](vertex/cross_thermal.py)，结果见[整数包围](vertex/thermal.txt)及[区间复核](vertex/cross_thermal.txt)。本页上界仍属[全偶面限制](BARRIER.md)中的整体比较，接下来主要用途是给分层后的余谱计费。

## 复算

从本页所在目录运行。第一条从空目录开始重建 $`C`$ 图并核对两种角度算法和全部热迹表。第二条使用已经认证的[短盒低谱](STRIP.md)验证新的时间。第一条可用 `--cache DIR` 读回按摘要校验的图和角点带。

```sh
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO vertex/replay.py --keep DIR
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO vertex/times.py
```

可选的候选生成需要 NumPy、SciPy 及 C++17。用新目录 `OUT`，从低区标量方程开始，迭代时以各行组矩阵最小本征值修正权重，调节支撑并重算真空余量。`assign.py` 对归一化后的组最小本征值向下取整再少取一，最小留零。浮点候选必须另过两套精确检查。

```sh
python3 -B vertex/search_cluster.py DIR/C60 DIR/pc.txt OUT
python3 -B vertex/assign.py DIR/C60 DIR/pc.txt OUT/1127
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO vertex/exact.py DIR/C60 DIR/pc.txt OUT/1127
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO vertex/cross_blocks.py DIR/C60 DIR/pc.txt OUT/1127
```
