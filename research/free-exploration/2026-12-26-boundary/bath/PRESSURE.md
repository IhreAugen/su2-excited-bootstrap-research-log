# 树和的数值证书

[树和定义](README.md) · [收缩](RESPONSE.md) · [候选](single.json) · [残差复算](pressure.py) · [分数输出](pressure.txt) · [独立矩阵核验](rotor_check.txt)

在 $`r=1`$，

```math
0.084333306032\le P_{\rm tree}(1)\le0.084349226440.
```

该区间是[规定树图的解析和](README.md)的界。完整压力另有[独立变分区间](../pressure/README.md)。本页的区间不约束两个端点各自的真空能误差。

## 1. 用单频率试探核夹住不动点

在[单边谱引理](GAP.md)给出的核类上，令 $`\theta=1`$，定义

```math
\Phi(J)=\Lambda(J)-\tfrac34\int_0^\infty J(u)^{4/3}\,du.
```

真解 $`J_*=G_*^3`$ 处一阶变分为零，值为 $`P_{\rm tree}(1)`$。对任意试探核到真解的线段，记 $`\delta J=J_*-J`$，则

```math
\Phi''[\delta J,\delta J]\le
-(1/3-T_0)\int_0^\infty e^{2mu}(\delta J(u))^2\,du.
\tag{1}
```

负项来自 $`J^{-2/3}\ge e^{2mu}`$。正项为[单边的零频率响应](RESPONSE.md)，可用该页的 $`T`$。以下把它收紧为 $`T_0=197657/1341522`$。积分微分合法，例如 $`J\ge e^{-3au}`$，$`|\delta J|\le2e^{-3mu}`$。因此有上下界

```math
\Phi(J)\le P_{\rm tree}(1)
\le \Phi(J)+\frac{\|e^{-mu}(G_J-J^{1/3})\|_2^2}{2(1/3-T_0)}.
\tag{2}
```

下界从真解反向积分得到，上界在试探点用 (1) 作二次放大后配方。

### 零频率只需单侧估计

在滞后 $`t\in[0,u]`$，有两个交错的同长区间。写 $`s=u-t`$，$`F_{ij}=X_i e^{-tD}X_j\Omega`$。按时间次序，未中心化的矩为 $`\sum_{ij}\langle F_{ij},e^{-sD}F_{ji}\rangle`$。交换指标是等距对合，在基态与其正交补上分别给上界。总模平方 $`G(2t)`$，基态分量模平方 $`G(t)^2/4`$，故

```math
R(u,u;t)\le e^{-2mt}(\tfrac14+\tfrac34 e^{-Ms})-e^{-2a(t+s)}.
```

这里只需要零频率，所以不用先对时间被积函数取绝对值。不交区间沿用[原来的估计](RESPONSE.md)。对角积分得

```math
T_0=2\left[
\frac{1/(8m)+(3/4)/(2m+M)}{4m}
-\frac1{(2m+2a)^2}
+\frac{1/(4m)-1/(3m+a)}M
\right].
```

## 2. 只需要一个谐振子的四个分量

取 $`c=29/40,\ J=e^{-3cu}`$。这来自[候选程序](propose.py)在 $`[0.65,0.75]`$ 以 $`0.005`$ 间距的扫描，按二次余量选择。此时 $`\Phi=-E_0-3/(16c)`$。用 Bargmann 多项式表示四个振子，产生与湮灭分别是乘 $`z_i`$ 与 $`\partial_{z_i}`$。转子坐标为 $`x`$。设 $`t=x\cdot z,\ s=z\cdot z-t^2,\ y=z-tx`$。

标量试探向量用 $`t^k s^j`$，奇向量用 $`x t^k s^j`$ 与 $`y t^k s^j`$，都只取振子次数至 12。前两种模平方为 $`k!(2j+1)!`$，第三种再乘 $`2j+3`$，由取 $`x=(1,0,0,0)`$ 展开单项式直接算出。相应基底正交，包括向量两类之间 $`x\cdot y=0`$。无需假定试探向量张成任何完整的对称空间。

写 $`L=\partial_t-2t\partial_s`$ 表示固定 $`z\cdot z`$ 的导数。转子动能为

```math
\begin{aligned}
h f&=(3t Lf-s L^2 f)/4,\\ h(x f)&=x(h f+3f/4)-y L f/2,\\ h(y f)&=x(-3tf/2+s L f/2)+y(h f+(f+t L f)/2).
\end{aligned}
```

自由振子以次数乘 $`3c`$，耦合在两类中均为 $`-t-\partial_t`$，这里保持 $`s`$ 不变。[装配](rotor.py)保留作用后所有次数，包含 13 次。另由[大圆微分](rotor_check.py)直接取三条球面测地线各自的二阶导数，固定 $`z=(T,W,0,0)`$，在 $`14\times14`$ 整数网格比较总次数至 13 的全部向量多项式，27440 次比较一致。协变性、实变量上的旋转及多项式延拓保证此检查足够。模平方也由三变量多项式的完全展开独立核验。

## 3. 残差包括全部高态

取[候选](single.json)的实偶向量 $`f`$ 与能量 $`E`$。令 $`\epsilon=\|(H-E)f\|/\|f\|`$ 取向上舍入。按[第二偶能级界](GAP.md)，$`E+\epsilon\lt M-1/3`$，故 $`|E-E_0|\le\epsilon`$，选取基态整体符号后

```math
\|\Omega-f\|\le |\|f\|^2-1|+\frac{2\epsilon}{M-1/3-E}=d_f.
```

这是将归一试探向量的高能投影范数用谱距离控制，再加上归一化损失。这里 $`\epsilon\lt1.281\cdot10^{-9}`$。

写 $`w=x f`$，从候选取若干奇向量 $`v_i`$ 和有理率 $`\lambda_i\ge m`$，近似传播为 $`\sum_i v_i e^{-\lambda_i u}`$。不需要这些向量是本征向量或彼此正交。由 Duhamel 恒等式及奇隙，

```math
\begin{aligned}
\left|G_J(u)-\sum_i\langle w,v_i\rangle e^{-\lambda_i u}\right|
&\le (c_0+c_1 u)e^{-m u},\\ c_0&=3d_f+2\left\|w-\sum_i v_i\right\|,\\ c_1&=2\sum_i\left(\|(H-E-\lambda_i)v_i\|+\epsilon\|v_i\|\right).
\end{aligned}
```

先在两个端点将 $`x\Omega`$ 换成 $`w`$，因 $`\|w\|\lt2`$ 代价至多 $`3 d_f`$。随后传播的初值误差和逐个向量的残差分别给其余两项。对有限指数和减 $`e^{-cu}`$ 后的加权平方积分逐项用有理数计算，另加包络的加权二范数。由[结果](pressure.txt)，(2) 的分子开根号至多 0.002433370988。以 $`T_0`$ 代入即得页首区间。

```bash
python3 -BOS pressure.py
python3 -BOS rotor_check.py
# 可选，用 NumPy 重建候选，另存以保留原始有理数
python3 -BO propose.py /tmp/su2-tree.json --rate 29/40 --cut 12
python3 -BOS pressure.py /tmp/su2-tree.json
```

精确验算只读取候选的整数和十进制有理数。不同线性代数库可能给不同的候选向量，证书判断始终由完整残差给出。
