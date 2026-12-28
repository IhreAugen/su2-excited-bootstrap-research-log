# 把高一阶的磁能矩阵元用于余项

[结果与复算](README.md) · [二阶矩热迹](TRACE.md) · [逐轨道比较](../profiles/ROWS.md) · [固定斜率的谱弦界](../kinetic/README.md) · [主检验](polarized.py) · [另一种多项式检验](alternative.py)

固定 $`A=(2,3,3)`$，$`h`$ 为自由电能，$`q=4h`$。在零中心通量的物理空间中，$`Q`$ 投影掉 Haar 常数，且 $`h|_Q\ge3`$。设 $`F=h-rW+b`$，目标是证明 $`F\succeq0`$。它给出全空间的压力上界，因为有限盒正真空唯一且中心中性。

## 1　一个双边比较

写 $`K[x]=\langle x,Kx\rangle`$。设在 $`Q`$ 空间上有两个正对角算符 $`S,D`$，满足
```math
0\preceq J=QFQ-S\preceq D,\qquad
L=S-\beta D\succ0,\qquad \alpha=\frac{\beta}{1+\beta},\quad\beta\gt0 .
\tag{1}
```
这里 $`L`$ 有严格正下界。取常数分量为 1 的 $`v`$、任意 $`u=Qu`$。记 $`z=QFv`$。若
```math
F[v]+\alpha J[u]-\beta D[u]
\ge\left\|L^{-1/2}(z+\beta D u)\right\|^2,
\tag{2}
```
则 $`F\succeq0`$。

**证明。** 任一常数分量非零的向量可先缩放到 $`v+x,\ Qx=x`$。由
```math
J[x]+\beta J[x-u]-\alpha J[u]=(1+\beta)J[x-\alpha u]\ge0
```
可知 $`J[x]\ge\alpha J[u]-\beta D[x-u]`$。代回得
```math
F[v+x]\ge F[v]+\alpha J[u]-\beta D[u]
+L[x]+2\operatorname{Re}\langle x,z+\beta D u\rangle .
```
配方得 (2) 的结论。常数分量为零时直接用 (1)。各式在公共动能二次型域成立，本次 $`u,v`$ 均为有限 Peter–Weyl 和。标量等式在 $`J=D=1,\ x=\alpha u`$ 取等，故在这个比较中不能单独增大 $`\alpha`$。

[原七阶分布](../tiers/README.md)已经知道 $`\langle\psi_7,W\psi_7\rangle`$，其中需要十五阶真空压力。若在 $`v`$ 中加入 $`\psi_7`$，则算右端还需要第八阶波函数的分层自内积。式 (2) 可把 $`\psi_7`$ 放进 $`u`$，只要求 $`F[u]`$ 和对角算符作用于 $`u`$ 的矩。这样可以在八阶计算完成之前使用该磁能矩阵元。早先的[弦界](../kinetic/README.md)也利用过一个辅助向量，这里直接对两个非比例的电能乘子配方。

## 2　具体选取上下界

置
```math
a=0.7015,\quad c=4.46,\quad C=4.54,\quad
\lambda=207/200,\quad B_*=54\cdot0.0901013,\quad \beta=3/50.
```
令 $`N=(a/\lambda)(h+B_*)`$。用同一个 $`S`$ 覆盖 $`0\le r\le a`$，
```math
S(q)=\begin{cases}
[\beta(h+Ca^2+N)+0.08+0.07(q-12)/24]/(1+\beta),&12\le q\le36,\\ h+ca^2-N-1/2,&37\le q\le62,\\ h+ca^2-N,&q\ge63 .
\end{cases}
\tag{3}
```
在 $`Q`$ 上用[整数权重](pairs.gz)证明
```math
Q(h-aW+ca^2)Q\succeq S .
\tag{4}
```
具体做法是取 $`P=h+ca^2-S`$，在低标号轨道上乘以 $`0\le f_i=y_i/x_i\le1`$，在其余空间取 $`f=1`$。减去 $`f(N-aW)f\succeq0`$ 后，高高非对角项消失。所有与低标号相连的高标号均在 $`37\le q\le62`$，对角为 $`1/2`$。在范围外对角为零，低高块也为零，所以不用求它的逆。

最后这个范围也能手核。一次方格作用改变四条不同边上的 $`n_i=2j_i`$ 各一单位，所以
```math
q'\le q+4+2\sum_{i=1}^4(n_i+1),\qquad
\sum_i(n_i+1)\le\sqrt{4(q+4)} .
```
若 $`q\le36,\ q'\ge63`$，就须 $`q\in\{35,36\}`$ 且这四项和为 12。四边已耗去至少 32。若其他边全空，每个角上的两条非零表示必须相同，四边均为 2，矛盾。否则只能有一条额外的基本边，耗去 3。此时四个平方的和只能为 36 或 37，其奇偶性迫使取 36。四边仍均为 2，单独的额外基本边在端点违反中心奇偶。由此也能排除 $`q'\ge63`$。

[轨道行检验](supporting.py)按[逐行比较式](../profiles/ROWS.md)消去有接触的高标号。[原图检验](expanded.py)由反向重数重建每个高标号的权重，向上取整后检验未消去的整个矩阵。低空间共 4603 行，与余项有非零接触的高行 120215 个。两种检验分别见[消元记录](supporting.txt)和[原图记录](expanded.txt)。

由 (3) 有 $`h-ca^2\ge S`$。所以用
```math
h-rW+cr^2=\frac ra(h-aW+ca^2)
+(1-r/a)(h-cra)
```
得到整个 $`[0,a]`$ 上的下界。设 $`cr^2\le b\le Cr^2`$。由[允许有符号面耦合的压力界](../cube2/SIGNED.md)有 $`-r W\preceq N`$。于是 (1) 的上界可以取
```math
D=h+Ca^2+N-S.
```
$`D,L`$ 的正性在各仿射段端点及末段斜率检验，$`\inf L\ge0.08`$。不需要在一张奇周期格上实现使所有方格反号的换元。

## 3　与波方程的接合

令 $`p_j`$ 是 $`A`$ 上总负真空能的形式系数，取常数分量为 1 的波函数展开，$`\psi_0=1`$，$`\psi_i\perp1`$ 对 $`i\gt0`$ 成立。[波方程递推](../slab/README.md)给
```math
W\psi_j=h\psi_{j+1}+\sum_{i=0}^{j-1}p_{j+1-i}\psi_i .
```
用 $`R\le a`$ 表示要证明的耦合上限，$`w`$ 为[表内的 loss](table.csv)。取
```math
b=\sum_{j=0}^{14}p_jr^j+w r^{14}(16-15r^2/R^2),\quad
v_i=r^i-V_i r^{8-(i\bmod2)},\quad
u_i=U_i r^{8-(i\bmod2)} .
```
$`v`$ 用 0 至 6 列，$`u`$ 用 1 至 7 列。置 $`v_7=0`$，则
```math
z=\sum_{i=1}^7\left[(v_i-rv_{i-1})h+bv_i-r\sum_{j=i+1}^6p_{j+1-i}v_j\right]\psi_i .
```
因此 (2) 的每个对角权只需[电层逐项内积](../tiers/moments.txt)作指数还原后的矩阵。$`J[u]`$ 中的磁能用完整七阶矩阵。

在 $`B=(3,3,3)`$ 上取 $`d_i=r^i-D_i r^{8+(i\bmod2)}`$，$`i=0,\ldots,7`$。这里 $`D_i`$ 是[程序的 LONG 常数](polarized.py)，与算符 $`D`$ 分开。按[立方盒变分矩阵](../fullgram/README.md)计算 $`n=\|d\|^2,\ w_B=\langle d,(rW-h)d\rangle`$。检验
```math
n\gt0,\qquad w_B+(\epsilon-3b/2)n\ge0 .
```
从而 $`3 B_A/2-B_B\le\epsilon`$。主检验去掉显式零因子，分别对 $`b-cr^2,\ Cr^2-b`$ 去掉二次，对 (2) 的差去掉十四次，另对 $`w_B`$ 去掉二次。逐项核对低阶系数为零，再对全区间取 Bernstein 系数的最小值。第二程序逐电层重新形成 (2)，按区间递归平移多项式，累加全部负系数检查符号。两者都把多项式当有限试探对象，不用假设微扰级数在给定耦合处收敛。
