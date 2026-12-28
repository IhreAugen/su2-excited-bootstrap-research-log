# 用短盒的第六列把体积一致下界推至 0.576

[研究入口](../../../2026-12-28-periodic.md) · [新增真空能](../longer/README.md) · [分层内积](../pairing/TWELFTH.md) · [参数表](table.csv) · [有理核验](rational.txt) · [独立核验](arb.txt) · [复算入口](replay.py)

固定格距，时间连续。周期立方格上的均匀 Hamiltonian 为
```math
G_L=H_L/\kappa=h-rW,\qquad
h=-\tfrac14\sum_e\Delta_{S^3,e},
\qquad W=\tfrac12\sum_p\operatorname{Tr}U_p.
```
每条正向链路一个 SU(2) 群元，每张面一次。$`m_L`$ 为全 Gauss 空间上 $`G_L`$ 的第一激发能减真空能。我们包括三向全部中心通量，无电表示截断。

**定理。** 对每个 $`L\ge3`$，在整个区间 $`0\le r\le R`$ 上有下列界。对 $`H_L`$ 用右栏乘以 $`\kappa`$。所列下界也适用于[周期真空极限的物理 GNS 表示](../limit/GNS.md)。

| $`R`$ | $`T`$ | 两盒能量差上界 $`\epsilon`$ | 总费用上界 | $`m_L\ge`$ |
| ---: | ---: | ---: | ---: | ---: |
| 0.45 | 11.1 | 0.000047115 | 0.000953701852 | $`11/37`$ |
| 0.4735 | 12.6 | 0.000062495 | 0.000983412431 | $`11/42`$ |
| 0.5 | 13.5 | 0.000088017 | 0.001908391025 | $`5/27`$ |
| 0.52 | 16.1 | 0.000117303 | 0.002876591523 | $`20/161`$ |
| 0.528 | 17.3 | 0.0001328 | 0.002941878288 | $`20/173`$ |
| 0.55 | 19 | 0.000194302 | 0.004457194798 | $`29/380`$ |
| 0.56 | 21.3 | 0.000235843 | 0.005495161500 | $`19/355`$ |
| 0.57 | 22.8 | 0.000291064 | 0.007473449486 | $`7/285`$ |
| 0.575 | 24.6 | 0.000325395 | 0.008492425558 | $`1/123`$ |
| 0.576 | 24.8 | 0.000332944 | 0.008767225943 | $`3/2480`$ |

## 1. 两个辅助盒

置 $`A=(2,3,3),B=(3,3,3)`$，短边两条正向边分别保留。记 $`B_X=-\min G_X`$。只要证明
```math
B_A\le b,\quad 3b/2-B_B\le\epsilon,\quad
e^{-Tb} Z_A(T)\le1+u,
\qquad Z_X(T)=\operatorname{Tr}_{\rm phys}e^{-TG_X},
\tag{1}
```
就有 $`\delta=\tfrac32\log Z_A(T)-TB_B\le T\epsilon+3u/2`$。对这个数使用[双时间传播](../separate/PROOF.md)。空间伸长和时间伸长都只在物理热迹上进行。

相对[五阶结果](../kinetic/README.md)，大盒仍用七阶试探列，短盒试探列从五阶升至六阶。要证明的正性余量从十二次起变成从十四次起。关键是能用有限阶真空能和逆动能矩来证明整个余空间的下界。

## 2. 只需第七列范数的单侧界

在 $`A`$ 上用 $`\langle1,\psi\rangle=1`$ 的扰动列，记 $`p_i=[r^i]B_A`$ 和
```math
N_{ij}=\langle\psi_i,\psi_j\rangle,\quad
H_{ij}=\langle\psi_i,h\psi_j\rangle,\quad
W_{ij}=\langle\psi_i,W\psi_j\rangle .
```
[已有矩阵](../fifth/inputs5.py)给 $`i+j\le13`$ 的 $`N`$。由[十四和十五阶压力](../longer/README.md)，用[左右波方程](../overlap/GRAM.md)得
```math
H_{ij}=\sum_{a=1}^i\sum_{c=1}^j p_{a+c}N_{i-a,j-c},\qquad
W_{ij}=\sum_{\substack{0\le a\le i,\ 0\le c\le j\\a+c\ge1}}p_{a+c+1}N_{i-a,j-c}.
\tag{2}
```
故对 $`0\le i,j\le7`$，$`H,W`$ 都已知。$`H_{77}`$ 需要 $`p_{14}`$，$`W_{77}`$ 需要 $`p_{15}`$，均不需要 $`N_{77}`$。

每个方格乘入至多增加四个基本表示槽，每边至多增加一个。逆动能不改变各边标签。所以在 $`\psi_7`$ 的支撑上 $`0\le n_e=2j_e\le7,\ \sum_e n_e\le28`$。逐标签有
```math
4h=\sum_e n_e(n_e+2)\le9\cdot28=252,\qquad N_{77}\ge H_{77}/63.
\tag{3}
```
把 $`N_{77}`$ 换成此下界，其余条目不变，所得矩阵记为 $`N^-`$。这给出 $`N\ge N^-`$，因为差只有一个非负对角元。下文逐项说明替换的方向。

## 3. 正性检验

短盒系数 $`v_0=1`$，$`v_i=r^i-d_i r^{7+\mathbf1_{2\mid i}}`$，取
```math
(d_1,\ldots,d_6)=(0.004,0.0116,0.0032,0.0344,0.082,0.414),\qquad v_7=0 .
```
取各行有理数 $`\eta`$（表的 `loss` 列），
```math
b=\sum_{i=2}^{14}p_i r^i+\eta r^{14}(3-2r^2/R^2).
```
把 $`G_A+b`$ 作用到该试探态，投到中性非常数空间 $`Q`$ 后得到 $`hY+Z`$。这里和下文把系数列与相应的向量同记。由波方程，
```math
Y_i=v_i-rv_{i-1},\qquad
Z_i=bv_i-r\sum_{d=2}^{7-i}p_d v_{i+d-1},\qquad 1\le i\le7.
```
特别 $`Z_7=0`$。所有这些列的第零分量取零。令 $`L_i=5Z_i/(14i),\ X=Y+L`$，$`J_{ij}=\langle\psi_i,h^{-1}Q\psi_j\rangle`$。只需[六列的逆动能矩](../pairing/inverse6.txt)。定义
```math
\begin{aligned}
U&=Y^tHY+2Y^tN^-Z+Z^tJZ,\\ V&=L^tHL-2L^tN^-Z+Z^tJZ,\\ F(w)&=w^t(H-rW+bN^-)w .
\end{aligned}
```
$`U,V`$ 正好是 $`q=h^{1/2}Y+h^{-1/2}Z`$ 和 $`q-h^{1/2}X`$ 的平方范数。因 $`Z_7=v_7=0`$，两式和 $`F(v)`$ 都没有用到替换项。$`F(X)`$ 中 $`N_{77}`$ 的系数为 $`bX_7^2\ge0`$，故 (3) 给正确的下界。

记 [短盒的动能斜率](../recouple/README.md)为 $`t=t(R)`$。对 $`4.46r^2\le b\le4.54r^2`$，
$`D=h^{-1/2}Q(G_A+b)Qh^{-1/2}`$ 在 $`Q`$ 上满足 $`tI\le D\le MI`$，其中 $`M=2-t+3R^2`$。用[谱弦不等式](../kinetic/README.md)取 $`\theta=23/25`$ 得
```math
\langle q,D^{-1}q\rangle\le
\mathcal R=\frac1t\left(
U-\frac{\theta}{M}\left[F(X)-tX^tHX-\frac{M-t}{1-\theta}V\right]\right).
```
于是 $`F(v)\ge\mathcal R`$ 即保证中性空间正性。确实任意向量可唯一写成试探态的一个倍数加 $`Q`$ 中的向量，后者完成平方后所需费用正是左端。完整基态严格正且唯一，中心对称性迫使其在中性空间，故得 $`B_A\le b`$。

## 4. 整个区间和所有体积

大盒取[完整七阶列](../fullgram/README.md)及[既定系数](../kinetic/estimate.py)的向量 $`w`$。记 $`n=\langle w,w\rangle,\ f=-\langle w,G_Bw\rangle`$。变分给 $`B_B\ge f/n`$。[第一套程序](verify.py)按 Bernstein 系数证明以下六个多项式严格为正。
```math
\frac{b-4.46r^2}{r^2},\quad
\frac{4.54r^2-b}{r^2},\quad
\frac{F(v)-\mathcal R}{r^{14}},\quad
n,\quad f/r^2,\quad f+(\epsilon-3b/2)n .
```
先精确检查所有约去的低次系数均为零，故允许在原点连续延拓。再用[计入所有表示的热尾](../recouple/HEAT.md)给出 (1) 最后一项。[第二套程序](columns.py)把 (2) 换成逐条反对角线扫过左右波方程，重建 $`J`$，对平移缩放后的多项式用负系数和作下界，必要时二分。热尾和传播改用谱计数及 Arb 区间。两套程序还共用几何数据、自旋块不等式和解析证明。

末行费用小于 $`0.00878`$，传播给 $`Tm_L\ge0.03`$。除以 $`T=24.8`$ 即得结论。此行每个 $`3\le L\lt1992`$ 都另经区间核验，其后用四向加倍。代入[周期局域态证明](../limit/README.md)，$`H=1992,\ t_{\rm end}=891.87955`$，$`0.03t_{\rm end}/(4H)\gt1/300`$。故在 $`L\ge3984`$、端点集在每个方向装入至多 $`\lfloor L/4\rfloor-1`$ 层的条件下，
```math
\|\rho_{L,X}-\rho_{\infty,X}\|_1\le8e^{-L/300}.
```
[两带关联](../limit/CLUSTER.md)的相应指数率可取 $`1/150`$，要求 $`s-2\ge1992`$ 及原支撑条件。压力与局部高阶响应同样适用。[各行常数](local.txt)分别复算。

## 5. 复算和反向测试

共 26 个通过区间。[另九行](unpassed.csv)中的 $`R=0.577`$ 给出费用上界 0.009034313063，超过当前最大传播门槛 0.00879。这只排除了所选参数的认证。主动降低余项系数、压低两盒能量差、压低预算、虚增隙或缩短时间，五个错误证书都被[检验拒绝](negative.txt)。

在本目录执行，Python 3.11 或更新版本。第一条读取逐词档案重建有理证书。第二条还原另一路区间算法、重做上游核验并重选全部参数。完整生成原始词见[十四与十五阶](../longer/README.md)和[十二阶电能分布](../pairing/TWELFTH.md)。
```sh
python3 -BOS replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --alternate --upstream --design
```
