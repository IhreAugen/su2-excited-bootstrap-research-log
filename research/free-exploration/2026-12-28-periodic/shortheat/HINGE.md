# 把二周期盒的 24 个单方格一起估计

[辅助盒的电通量谱](SMALLBOX.md) · [共享输出](COHERENCE.md) · [正极因子](VERTEX.md) · [原短盒的热迹比较](ROTORS.md) · [复算](hinge/replay.py)

在 $`r=1`$，取 $`C=(2,2,2)`$ 和全部无外荷物理态。令 $`G_\sigma=h-W_\sigma`$，$`W_\sigma=\sum_p \sigma_p W_p`$，$`W_p=\operatorname{Tr} U_p/2`$，$`\sigma_p=\pm1`$。对任意固定磁号，中性电通量中 $`G_\sigma+2`$ 扣去基态后，按重数自 1 起有

```math
\lambda_1\ge 1.26862,\qquad
\lambda_{42}\ge 1.47031,\qquad
\lambda_{54}\ge 1.47427.
```

无磁缝时由 $`B_C=-E_0\ge2.0050344`$ 得到中性激发能隙至少 $`1.2736544`$。单负电通量的下界仍较低，故全空间的 $`0.9099744`$ 未改变。以下说明怎样只去掉一个方向，同时在余下 23 个方格方向保留乘积的相对号。

## 1　常数应留在检验空间

用归一化 Haar 测度，24 个 $`e_p=2W_p`$ 是不同的单位电标号，各自只有一种收缩。设

```math
\phi=W_\sigma 1=\tfrac12\sum_p\sigma_p e_p,\qquad
(G_\sigma+2)1=2\cdot1-\phi .
```

在 $`\phi^\perp`$ 上常数与其余向量的交叉项为零。因 $`2\gt 1.26862`$，只需在 $`\{1,\phi\}^\perp`$ 内证明该下界，然后把常数放回。这样余维恰为 1，不能把去掉两个方向的结论直接当作第一激发界。

同理，[旧证书](SMALLBOX.md)在删去 $`q\le 12`$ 或 $`q\le 16`$ 后给出上面的后两个常数。两种截断都含 $`\phi`$ 所在的 $`q=12`$ 层，把常数放回后，余维分别为 $`42`$ 和 $`42+12=54`$。极小极大原理限制的是低于门槛的**全部**本征值个数，其中已含一个中性基态。热迹的两个有限段因此只计 41 项和 12 项。

## 2　两个输入在同一输出上相加

按[二周期盒的行估计](SMALLBOX.md)取 $`M=10^9`$、$`q=4h`$、$`P=h+2-m`$、$`L=(h+24\cdot0.50792)/1.9`$。从 $`P-W_\sigma`$ 提出 $`F(L-W_\sigma)F\succeq0`$，其中 $`F_i=y_i/x_i`$。写 $`\psi_i=x_i u_i`$，轨道权重满足 $`x_i\gt 0`$ 和 $`0\le y_i\le x_i`$。高端 $`q\gt 60`$ 全取 $`F_i=1`$，仍使用原来的高行和型闭包证明。所有单方格属于同一无号轨道 $`P_1`$，故正交条件为

```math
b_p=\sigma_p u_p,\qquad \sum_p b_p=0 .
```

取 $`p\ne r`$。恒等式 $`W_r e_p=W_p e_r`$ 对投到每一个输出标号 $`k`$ 后仍成立。若两面共有 $`d`$ 条边，取其中 $`j`$ 条升至 2，其余共边降至零，则

```math
q_k=24-6d+8j,\qquad
t_{prk}^2=\|\Pi_k W_r e_p\|^2=\frac{3^j}{4^{1+d}}.
```

[逐角推导](COHERENCE.md)同样适用，二周期盒的两条共边也不相邻。这里 $`0\le j\le d\le2`$，输出虽可回到 $`q=12`$，却没有一个是单方格。对角乘积 $`p=r`$ 只接到已排除的常数及 $`q=32`$ 的自旋一方格，后者保持原系数。

令 $`z=\Pi_k W_r e_p/t_{prk}`$，则 $`zz^*`$ 是该跃迁在输出端的归一化正极因子。定义

```math
w_{prk}=\lceil M t_{prk}\rceil(x_{P_1}x_k-y_{P_1}y_k),\qquad
D_{pr}=\sum_k w_{prk},\qquad D_{pp}=0.
```

两个输入共享整体号 $`\sigma_p\sigma_r`$，在乘以 $`M`$ 的型中，其交叉项的模不超过

```math
2 w_{prk} |b_p+b_r|\,|\langle z,u_k\rangle|
\le w_{prk}\left(2\rho |\langle z,u_k\rangle|^2+
  \frac{|b_p+b_r|^2}{2\rho}\right).
```

每条所选跃迁恰好进入一对。276 对产生 888 个有向乘积，仅有 426 个不同的输出标号。同一输出可出现多次，上式逐对相加，未要求不同对给出的向量正交。

## 3　只在零和子空间检验，并同步改动极因子

矩阵 $`D`$ 的行和为同一个正整数 $`a`$。展开上式的输入项得到 $`b^*(aI+D)b/(2\rho)`$。要在两端都只收原系数的 $`\rho`$ 倍，充分条件为

```math
\left.((2\rho^2-1)a I-D)\right|_{\mathbf1^\perp}\succeq0 .
```

[第一路](hinge/bound.py)在 $`e_i-e_{24}`$ 组成的基上作合同，清分母后检查 $`\det(tI+H)`$ 的全部系数。实对称保证只要系数全正，就没有非正特征值。[第二路](hinge/reconstruct.py)从四角的最高权收缩重建每个升降选择和范数，改验加上 $`a\mathbf1\mathbf1^*`$ 后的 24 个顺序主子式。两路均通过 $`\rho=181/250`$。沿用这些权重改取 $`0.722`$ 时有两个非正系数，未通过严格正定检查。

输出端要付的是 $`\rho`$ 乘以**原来的极因子**。按轨道把标量扣款 $`K_{ik}`$ 换成 $`\lceil\rho K_{ik}\rceil`$，相应的每个正极因子节省项把整数范数权 $`w_e`$ 换为 $`\lfloor\rho w_e\rfloor`$。因为组内节省矩阵为半正定，两处舍入都使证书更保守。10 个输出轨道共改动 20 个有向标量项和 6 条角矩阵记录。未改的行、分组平均及高标号回代沿用原证书。

[主检查](hinge/primary.txt)共 38,242 个低行、538,769 个高行位置、39,829 个角矩阵组及 2,621,629 个矩阵项。仅标量有 33,180 个非正行。加入角矩阵后最小低行余量除以 $`10^9 x_i^2`$ 为 $`0.000032787798`$。[复核](hinge/alternate.txt)验证 356,776 个严格正主元，另有一个组无需收益。两路共享六个原始文件和整数见证，分别构造配对矩阵，沿用原来的两套局域核验程序。

## 4　代回原短盒

只替换[两次空间伸长](ROTORS.md)中的中性谱表，保持 $`A=(2,3,3)`$ 的真空基准、九条绕行速率和其余谱界。[两路热迹计算](hinge/thermal.py)在三种磁缝中取最坏上界，向上取整如下。

| 时间 | 完整激发迹 | 短向正通量激发迹 |
|---:|---:|---:|
| 5 | 2.261907 | 2.102668 |
| 5.5 | 0.989452 | 0.908396 |
| 6 | 0.491577 | 0.444361 |

在 $`u=7.547`$ 和 $`7.281`$ 分别起算，完整、正通量上界在 $`12.595`$ 和 $`14.728`$ 分别低于 $`0.020`$ 和 $`0.003`$。固定这些起点，各自的前一格仍超标，时间步为 $`0.001`$。[整数时间和邻格](hinge/thermal.txt)也以对偶分配复查。这些是充分时间。取 $`u=9.46,9.70,9.98`$ 的正通量上界，分别得到

```math
B_{A,0}\lt 4.483841438,\qquad B_{A,1}\lt 4.481649598,\qquad B_{A,2}\lt 4.479916520.
```

原跨边界递推未动。时间 5 至 6 处的两项热迹以及压力差仍未达到所需联合条件。

## 5　复算

从本目录执行。附加 `--thermal` 可单独检查热迹。完整复算默认重建二周期几何，也可用 `--reuse` 指向[原几何复算](smallbox/replay.py)保留的目录，逐个核对[六项摘要](smallbox/raw.sha256)，重新分桶及核对两路证书。

```sh
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO hinge/replay.py
```

[浮点搜索记录](hinge/search.txt)及[失败和修正](hinge/failed.txt)与验证分开。要另行提案，给 `RAW` 指定已保留的几何目录，其余三个环境变量指向尚未创建的目录。搜索和提案用 NumPy、SciPy，检查用 python-flint。

```sh
python3 -BOS smallbox/flux_buckets.py "$RAW" "$BASE"
python3 -B hinge/square.py "$RAW" "$BASE" "$WORK" 724
python3 -BO hinge/bound.py propose "$RAW" "$BASE" "$WORK" "$CASE"
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO hinge/bound.py check "$RAW" "$BASE" "$WORK" "$CASE"
uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO hinge/reconstruct.py "$RAW" "$BASE" "$WORK" "$CASE"
```
