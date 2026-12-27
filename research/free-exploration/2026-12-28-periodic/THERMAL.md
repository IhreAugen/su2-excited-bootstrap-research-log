# 完整物理热迹的局部自旋截断误差

[研究记录](../../2026-12-28-periodic.md) · [热迹判据](PURITY.md) · [低能投影和压力](ENERGY.md) · [有理证书](thermal.csv) · [验证器](thermal_audit.py) · [输出](thermal.txt)

沿用[四向热迹](PURITY.md)的空间周期立方格，$`N=3L^3`$，$`0\le r\le1`$。以下每次压缩都对 Hamiltonian 本身做。令 $`n=2j`$，$`c_n=n(n+2)/4`$。在边 $`e`$ 上投到 $`n`$ 的算符记作 $`A_{e,n}`$。令

```math
P=\prod_e\sum_{n\lt K} A_{e,n},\quad
G_L^{[K]}=PG_LP|_{\mathrm{Ran}P\cap\mathcal H_{\rm phys}},\quad
Z_L^{[K]}(T)=\operatorname{Tr}e^{-T G_L^{[K]}}.
```

$`K`$ 指第一个被丢掉的二倍自旋。例如 $`K=8`$ 保留 $`j=0,1/2,\ldots,7/2`$。投影和 Gauss 约束对易。

## 1. 一项有限检验

**定理。** 在 $`L=T=6`$ 时，

```math
0\le 1-\frac{Z_6^{[8]}(6)}{Z_6(6)}
 \le \frac{43969362}{10^{12}}\lt\frac1{20000}.
\tag{1}
```

因此同一耦合下有

```math
\boxed{\quad
\frac{Z_{12}^{[8]}(12)}{Z_6^{[8]}(6)^{16}}\ge \frac{49}{50}
\quad\Longrightarrow\quad
\inf_{L\ge6} m_L\ge\frac{\log 2}{192}.\quad}
\tag{2}
```

证明只在起点使用有限矩阵。由极小极大原理，大盒压缩迹不超过完整物理迹。将 (1) 用在分母，完整比值至少为 $`(49/50)(1-1/20000)^{16}\gt47/48`$。接下来对**完整模型**使用[四向递推](PURITY.md)。没有给截断模型假设空间反射正性。左边仍需独立求界，尤其在 $`r=1`$。

## 2. 固定一条边时的带荷热迹

对固定边 $`e=(x,y)`$ 略去边下标，令 $`D_n=A_n G A_n|_{\mathrm{Ran} A_n\cap\mathcal H_{\rm phys}}`$。取

```math
\alpha=\begin{cases}13/9& L=3,\\ 22/15& L\ge4.\end{cases}
```

**引理。** 对任意 $`T\gt0`$ 及 $`n\ge0`$，

```math
\operatorname{Tr} e^{-T D_n}
 \le (n+1)^2 e^{-T\alpha c_n}\operatorname{Tr}e^{-T D_0},
\qquad D_n-E_0(G)\ge \alpha c_n I .
\tag{3}
```

### 从其余链路中分出电荷的费用

基本面乘法在边 $`e`$ 上只改变 $`n`$ 一个单位，所有含 $`e`$ 的项在 $`D_n`$ 内消失。删去此边和四个相关磁面，记剩余 Hamiltonian 为 $`B`$，动能为 $`h'`$。在剩余图上 $`J_v^2`$ 表示顶点规范旋转的正 Casimir，采用与单边相同的单位。物理的 $`n`$ 块在端点 $`x,y`$ 各要求剩余图带自旋 $`n/2`$，其他顶点皆为单态。直接把两端各五条边的电能用 Cauchy 不等式比较，可分出 $`(J_x^2+J_y^2)/5`$。下面还利用邻居的中性条件。

下述分解细化[顶点 Casimir 分离](../2026-12-26-boundary/SEPARATOR.md)。在余图上的实余切向量中，令 $`u_{v,f}`$ 表示边 $`f`$ 在端点 $`v`$ 诱导的三分量旋转动量，$`s_v=\sum_{f\ni v}u_{v,f}`$。一条边两端的向量只差正交变换及符号，故有同一长度。在此记号下 $`h'`$ 的主符号是各边模平方之和，$`J_v^2`$ 的主符号是 $`|s_v|^2`$。

称从 $`x,y`$ 出发的十条边为辐条。对只接一条辐条的邻居 $`v`$，余下五边称作外边。若某外边出现在两位这种邻居的外边表中，给它权 $`w_f=1/2`$，否则给 1。各外边总权至多 1。对任意 $`\eta\gt0`$，辐条 $`e_v`$ 满足

```math
|u_{v,e_v}|^2
\le (M_v+\eta)
 \left(\sum_{\rm outer} w_f|u_{v,f}|^2+\eta^{-1}|s_v|^2\right),
\qquad M_v=\sum_{\rm outer} w_f^{-1}.
```

这是将辐条写成 $`s_v`$ 减去其余五条后使用带权 Cauchy。全图求和，允许加 $`\eta^{-1}\sum_v J_v^2`$，此和只取上述中性邻居。于是每条相应辐条的有效权从 1 提到 $`1+1/(M_v+\eta)`$。

* $`L\ge4`$ 时，取 $`x=0,y=(1,0,0)`$。横向邻居最多与对面同位置的邻居相连。两个轴向外邻居仅在周期 4 时彼此相连。所以 $`M_v\le6`$。再对端点的五条辐条作 Cauchy，每端可分出的系数趋于 $`(1+1/6)/5=7/30`$。
* $`L=3`$ 时两端有一个共同的轴向邻居。它的两条辐条权仍取 1。每个横向邻居多一条同侧的反向横边，故 $`M_v\le7`$。每端可分出的系数趋于 $`1/(1+4\cdot7/8)=2/9`$。

因此对任意 $`a\lt(\alpha-1)/2`$，可选有限的 $`b\ge0`$，使

```math
R=B-a(J_x^2+J_y^2)+b\sum_{v\ {\rm neutral\ neighbors}}J_v^2
\tag{4}
```

具有严格正定的二阶主符号。具体地，先选足够小的 $`\eta`$ 使所得端点系数大于 $`a`$，再仅用略小于 1 的比例的动能做上述估计，保留其余比例保证椭圆性。带正号的中性项在有关表示上恒为零。

### 热核为何可以比较

(4) 是紧流形上的实、对称、均匀椭圆算符，势有界。各旋转场对 Haar 测度无散，二阶部分为散度型，热核非负。这一步须在分出严格少于极限系数时使用。$`R`$ 与所有顶点变换对易。对任意一组顶点变换 $`g`$，$`\operatorname{Tr}(U_{\rm rest}(g)e^{-TR})\ge0`$，因为它是热核在变换图上的积分。

把物理投影写成规范群平均。已固定的边只留下表示 $`V_{n/2}\otimes V_{n/2}^*`$，因此

```math
\operatorname{Tr}e^{-T D_n}=e^{-T(1+2a)c_n}
 \int dg\,\chi_{n/2}(g_x)\overline{\chi_{n/2}(g_y)}
 \operatorname{Tr}(U_{\rm rest}(g)e^{-TR}).
```

以 $`(n+1)^2`$ 上界字符乘积，剩下的积分正是 $`\operatorname{Tr}e^{-T D_0}`$。对标量不等式令 $`a\uparrow(\alpha-1)/2`$。再令 $`T\to\infty`$ 并用 $`\min D_0\ge E_0(G)`$，即证 (3)。此处没有假定带荷本征值的重数。

## 3. 从压缩热迹到 Gibbs 态的电自旋概率

令 $`\rho=e^{-TG}/Z`$。对正交投影 $`A`$，置 $`Z_A=\operatorname{Tr}_{\mathrm{Ran} A} e^{-T AGA}`$，$`p=\operatorname{Tr}A\rho`$。在物理空间，对这里出现的投影有

```math
\frac{Z_A}{Z}\ge
p\exp\!\left(\frac{T}{p}
 \operatorname{Re}\operatorname{Tr}\rho\, A G (1-A)\right).
\tag{5}
```

取 $`G`$ 的归一本征基 $`\psi_i`$。向量 $`A\psi_i`$ 在像空间给出恒等分解。在每个非零向量上对指数函数使用谱 Jensen 不等式，注意

```math
\langle A\psi_i,G A\psi_i\rangle
 =E_i\|A\psi_i\|^2-\operatorname{Re}
 \langle A\psi_i,G(1-A)\psi_i\rangle .
```

再按 $`e^{-TE_i}\|A\psi_i\|^2/(pZ)`$ 作一次 Jensen 即得。投影与动能对易，跨块项有界，有限体积的各正时长热迹有限。零向量没有贡献。

记 $`x_n^2=\operatorname{Tr}\rho A_n`$。四面之和在固定其余边后是单位三球面上的线性函数，系数模至多 4。沿指定坐标乘法的相邻球谐块范数至多 $`1/2`$。确实，按垂直方向角次数 $`l`$，径向基为 $`(1-z^2)^{l/2}C_{n-l}^{l+1}(z)`$。Gegenbauer 三项递推及自伴性给升阶系数平方 $`(n-l+1)(n+l+2)/(4(n+1)(n+2))\le1/4`$。故

```math
\|A_n G A_{n+1}\|\le2r\le2 .
```

由 (3)、$`Z_{A_0}\le Z`$、(5) 和 Hilbert–Schmidt Cauchy 不等式，取对数并除以 $`T x_n`$ 得

```math
g_n(x_n)x_n\le2(x_{n-1}+x_{n+1}),\quad
g_n(u)=\alpha c_n+\frac2T\log\frac{u}{n+1}.
\tag{6}
```

零分量按连续延拓。各 $`x_n`$ 是全模型的概率平方根。把压缩迹本身当成该概率会漏掉离开这个自旋后再返回的路径。

## 4. 有限行如何约束无穷尾

[候选列](thermal.csv)给 $`y_1,\ldots,y_{10}\in(0,1]`$。以后取 $`y_{n+1}=10y_n/((n+1)(n+3))`$。验证

```math
\sum_{n=1}^3 y_n^2\ge1,\qquad
g_n(y_n)y_n\ge2(y_{n-1}+y_{n+1})\quad(n\ge2),
\qquad g_n(y_n)\ge4\quad(n\ge4).
\tag{7}
```

则 $`x_n\le y_n`$ 对所有 $`n\ge3`$ 成立。若 $`x_j=c y_j`$ 且 $`j\ge3,c\gt1`$，则在 $`n\gt j`$ 上 $`x_n-cy_n`$ 不可能取正最大值。否则 (6) 左边严格大于 $`c g_n(y_n)y_n+4(x_n-cy_n)`$，与 (7) 矛盾。两列均趋零，故 $`x_{j+1}\le c y_{j+1}`$。再由 (6)、(7) 和 $`g_j`$ 严格递增，$`x_{j-1}/y_{j-1}\gt c`$。逐级向下用同一不等式至 1，前三项平方和超过 1，矛盾。

对 $`T\ge4`$，在第 10 级另查 $`g_{10}(y_{10})\ge25`$。则 $`g_n(y_n)\ge n(n+2)/5+1`$ 对 $`n\ge10`$ 递推成立。相邻两级的对数损失为 $`(2/T)\log((n+2)(n+3)/10)\le\log(n+3)\le(n+3)/4`$，小于 $`(\alpha/4-1/5)(2n+3)`$。而从 11 起 (7) 所需的比值为 $`n(n+2)/5+20/((n+1)(n+3))`$。这证明了全尾条件。相同列在更长时间仍有效。

## 5. 同时截断所有边

按某个固定次序将 $`1-P`$ 分成互相正交的事件 $`Q_e`$，$`e`$ 为第一条超限边。$`PGQ_e`$ 在 $`e`$ 上只能从 $`K`$ 到 $`K-1`$，其范数至多 2。分别以这两级的概率平方根控制两端，得

```math
\operatorname{Tr}\rho(1-P)\le N\sum_{n\ge K} y_n^2,\qquad
|\operatorname{Tr}\rho\,P G(1-P)|\le 2N y_{K-1}y_K .
```

以 $`A=P`$ 用 (5) 和 $`e^u\ge1+u`$，对 $`K\ge4`$ 即得

```math
0\le1-Z^{[K]}/Z\le
N\left(\sum_{n\ge K}y_n^2+2T y_{K-1}y_K\right).
\tag{8}
```

从 11 级往后相邻比值至多 $`1/14`$。代入 $`T=6,\alpha=22/15`$ 的一列就是 (1)。[逐行输出](thermal.txt)还列出其他盒长和未通过的档位。$`L=T=6,K=7`$ 的预算不足以用同一个 $`49/50`$ 门槛。

[搜索](thermal.py)用浮点定位候选。[第一套核验](thermal_audit.py)只用整数和分数，以指数函数的正项部分和核实 (7)，独立枚举周期 3 至 12 的邻接。[第二套核验](spin_check.py)对同一批输入将对数缩至 $`[1,2]`$ 上，用反双曲正切展开及正的几何余项另查。两套核验都没有读入目标模型的物理热迹。
