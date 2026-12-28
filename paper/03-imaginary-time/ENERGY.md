# 从单盒的物理谱到全体积的下界

[四向证明](PERIODIC.md) · [本节的有理数复算](witness.py) · [逐项余量](witness.txt) · [模型输入和完整复算](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/README.md)

**定理 3。** 取[第 1 节](PERIODIC.md)的固定格距 Hamiltonian，在 Gauss 不变空间保留所有中心通量。对每个 $`L\ge3`$ 和周期真空的物理 GNS 表示，
```math
\begin{aligned}
0\le r\le 0.62 &\quad\Longrightarrow\quad m\ge \frac{25\log5}{2216},\\
0\le r\le 0.66069 &\quad\Longrightarrow\quad m\ge\frac5{4026}.
\end{aligned}
```
第一行的**有限体积传播**可用定理 1 手核。第二行需要第 4 节的双时间比较。另有 $`m_{2,3,3}\ge3/200`$ 覆盖 $`0\le r\le1`$，仅适用于该辅助盒。

## 1　两类输入

从 $`A=(2,3,3)`$ 沿最短边伸长到 $`B=(3,3,3)`$。记 $`B_X=-\min G_X`$，$`H_X(v)=\log Z_X(v)-vB_X`$。本节的 $`v`$ 用实际虚时间，故第 4 节的 $`t`$ 对应 $`v=tT`$。分解为
```math
0\le H_B(v)\le\delta(v)=\tfrac32\log Z_A(v)-vB_B
=v(\tfrac32B_A-B_B)+\tfrac32 H_A(v).
```
第一项随时间线性增长，第二项衰减。即使知道 $`A`$ 的第一激发，仍需控制能差和其余激发，才有合适的起始时间。

以下每行均为 $`[0,R]`$ 的上界 $`3B_A/2-B_B\le\epsilon`$ 和下界 $`\beta=(\beta_0,\beta_6,\beta_{12},\beta_{27})`$。下标为从电空间移去的最高层 $`q=4h`$。

| $`R`$ | $`10^9\epsilon`$ | $`10^6\beta`$ 向下取整 |
| ---: | ---: | --- |
| 0.62 | 387241 | 1129518, 1439518, 2061318, 2487318 |
| 0.66069 | 727667 | 1038114, 1267155, 1823982, 2169016 |

说明这些有限证书怎样进入证明。取 $`\lambda=207/200,\ b_*=0.0901013,\ c=4.469`$，在 $`A`$ 上有
```math
G_A(r)\succeq(1-r/\lambda)h-54b_*r/\lambda,\qquad B_A\ge cr^2 .
```
前者由[三次空间切分](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/cube2/SIGNED.md)将 $`2^3`$ 格的[压力上界](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/cube2/README.md)传给 $`A`$，后者来自七阶试探态。对 $`q\le36`$ 的块保留其多重度，以两组正权从目标压缩中减去上述第一式的夹乘。余下的高层对角严格为正，逐行配方即可消去全部高邻居。在[节点表](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/targets.csv)每个 $`a,b`$ 上按[比较式 (2)](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/README.md)得到端点下界，再对连线减去 $`c(r-a)(b-r)`$ 取最小，产生表中的四个数。这同时给出 $`A`$ 到 1 的下界。

为界定能差，在 $`A`$ 上用零通量去常数投影 $`Q`$，在该空间上给 $`Q(G_A+b)Q`$ 一个正的分层下界 $`S`$。若 $`v_A`$ 的常数分量为 1，则写任意中性向量为 $`a v_A+y`$，$`Qy=y`$。交叉项与 $`\langle y,Sy\rangle`$ 的和至少为 $`-|a|^2\|S^{-1/2}Q(G_A+b)v_A\|^2`$。所以只需核对
```math
\langle v_A,(G_A+b)v_A\rangle\ge\|S^{-1/2}Q(G_A+b)v_A\|^2,\qquad
\langle v_B,(G_B+3b/2-\epsilon)v_B\rangle\le0 .
```
真空严格正且单重，故在中性空间。两式给 $`B_A\le b`$ 和 $`B_B\ge3b/2-\epsilon`$。[两盒试探系数](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/uniform_gap.py)与[参数表](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/table.csv)唯一确定这些多项式。有限阶试探只用在变分及上述配方中。

## 2　全部激发权重

设 $`k=1-R/\lambda,\ \nu_q=kq/4+cR^2-54b_*R/\lambda,\ z=e^{-3kv/4}`$。在 $`q\ge37`$ 上，$`2cR\le(37/4+54b_*)/\lambda`$ 保证 $`\nu_q`$ 是全区间可用的下界。对每次去掉若干自由态的压缩使用极小极大原理，依[电层维数](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/filters/census.txt)给出
```math
\begin{aligned}
e^{H_A(v)}-1\le U(v)={}&9e^{-\beta_0 v}+138e^{-\beta_6 v}
+162214e^{-\beta_{12}v}+9092226e^{-\beta_{27}v}\\
&+3009348e^{-\nu_{37}v}+19658439e^{-\nu_{38}v}
+e^{-\nu_{39}v}\sum_{j\ge13}a_jz^{j-13}.
\end{aligned}
```
这里 $`j=\sum_e 2j_e`$，有 $`q\ge3j,\ q\equiv j\bmod 2`$。$`a_j`$ 界定占用数为 $`j`$ 的自由维数。把 $`1\le j\le12`$ 的上界按奇偶分别减掉已计入的 $`0\lt q\le36`$ 重数，便得到式中的 3009348、19658439。

给出一种在 18 个顶点上重算回路数的方法。由[基本表示的配对](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/recouple/HEAT.md)，$`a_j`$ 可取为循环非回退路无序多重集的数目，忽略定向，允许非本原路。记 $`N`$ 为有向边非回退矩阵，$`P`$ 为顶点邻接矩阵。设 $`R_0,S_0`$ 为边到起、终点的指示矩阵，$`J`$ 交换边的定向。则 $`N=S_0R_0^\top-J`$。提出 $`I+tJ`$ 并用 $`(I+tJ)^{-1}=(I-tJ)/(1-t^2)`$ 及矩阵行列式引理，有
```math
\det(I-tN)=(1-t^2)^{36}\det(I-tP+5t^2I).
```
$`P`$ 的特征值由 $`(2,-2),(2,-1,-1),(2,-1,-1)`$ 三表各取一项相加得到，计重数。若长度 $`j`$ 的本原路有 $`p_j`$ 条，则 $`\operatorname{tr}N^n=\sum_{j\mid n}2jp_j`$。对本原路取所有正幂，再取多重集，得到
```math
C(t)=\sum a_j t^j=\prod_{m\ge1}\det(I-t^m N)^{-1/2}.
```
作对数微分即可递推系数。取 $`\rho=1/10`$，有序路列的几何和给 $`C(\rho)\le8/7`$，因为单路权重连同从长 24 起的上界 $`108\cdot5^{23}\rho^{24}/(1-5\rho)`$ 合计小于 $`1/8`$。对 $`0\lt z\le\rho`$，只将剩余权重放到 24 阶，
```math
\sum_{j\ge24}a_jz^{j-13}
\le z^{11}\rho^{-24}\left(8/7-\sum_{j=0}^{23}a_j\rho^j\right).
```
若保留整个 $`8/7`$，第二行的早时刻不等式会超出约 $`4.66\cdot10^{-6}`$。主线证明用更精确的有序路列值。本节在较粗常数下扣掉已计数的有限部分。

## 3　两条传播

由 $`\log(1+U)\le U`$ 得 $`\delta(v)\le D(v)=v\epsilon+3U(v)/2`$。[有理数运算](witness.txt)给出第一行 $`D(11.08)\le0.004440020097\lt9/2000`$，代入定理 1 即得第一个有限体积下界。

第二行取 $`u=11.8,\ T=12.078,\ \alpha=1.9`$，并从[最后一条路径](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/separate/paths.json)读取 $`x=4.729742347477,\ s=0.00879,\ g=0.015`$。置 $`\ell(y)=\log(1+e^{-y})`$。有
```math
D(u)\le0.009189323608\lt\ell(xu/T),\qquad
D(\alpha T)\le0.016698648507\lt\alpha s .
```
前式使 $`H_B(tT)\le\ell(tx)`$ 对一切 $`t\ge1`$ 成立，因为各激发相对权重取 $`tT/u`$ 次幂再求和。后式使 $`\delta(tT)\le ts`$ 对 $`t\ge\alpha`$ 成立，因为 $`F_A(v)/v`$ 不增。该路径第一次直接调用短盒的时刻为 $`2.107726T`$，故两个输入均足够。第 4 节与[长程窗口检验](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/window_test.txt)给出 $`Tm_L\ge g`$。两行的无限体积部分均由[同一组收敛窗口](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/limit/README.md)确保周期真空收敛，再依[谱测度传递](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/limit/GNS.md)传递各自的有限体积下界。

## 4　复算范围

```sh
python3 -BOS four_axes.py
python3 -BOS witness.py
```

本地两份程序复核四向递推及本节的热尾、时间比较。算子行、能差多项式和长路径取自[主线固定版本](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/998ba186a0918c241c713be4db223190fb3c199f/research/free-exploration/2026-12-28-periodic/lever/verification.txt)。在该版本的 `research/free-exploration/2026-12-28-periodic/lever` 运行

```sh
python3 -BOS replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --alternate --upstream --design
```
