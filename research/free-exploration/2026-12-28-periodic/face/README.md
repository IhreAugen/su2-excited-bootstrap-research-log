# 边长四的试探压力可以算到多准

[相邻盒判据](../entropy/README.md) · [逐层积分和误差界](LAYERS.md) · [有理试探系数](trial.json) · [结果表](bounds.txt)

取原均匀 SU(2) 空间周期格，$`L=4,\ r=1,\ N=3L^3=192`$。在无外荷物理空间中记
```math
G=h-\sum_p W_p,\qquad h=-\tfrac14\sum_e\Delta_{S^3,e},
\qquad W_p=\tfrac12\operatorname{Tr}U_p,\qquad
P_L=-E_0(G)/N .
```
对下面给出的面乘积试探态 $`\Psi`$，有
```math
P_4\ \ge\ p_\Psi=-\frac{\langle\Psi,G\Psi\rangle}{192\|\Psi\|^2},
\qquad
0.08204727185505 \ \le\ p_\Psi\ \le\ 0.08204763364184 .
\tag{1}
```
右端只上界这个试探态的负能量。区间宽度乘以 648 小于 0.000235，低于[充分条件](../entropy/README.md)允许的总差额 0.00102245。要用这条路证明体积一致谱隙，还需控制试探态与真实基态的能量差、周期差和小盒热贡献。[相邻面修正](../hinges/README.md)进一步证明这个试探态本身有过大的能量损失。

## 1. 选取波函数

用 $`\chi_n=\chi_{n/2}`$ 简写二倍自旋为 $`n`$ 的特征标，$`x=\operatorname{Tr}U/2`$。按归一化 Haar 内积，$`\chi_n`$ 为中心函数正交归一基。一个面上的电算子 $`H`$ 包含四边，故 $`H\chi_n=n(n+2)\chi_n`$。乘 $`x`$ 在相邻指标间的矩阵元为 $`1/2`$。

在 $`0\le n\le8`$ 上对 $`H-x`$ 用逆向三项递推，取 $`a_0=1`$，用 $`a_1=2p`$ 定出近似本征参数，最后把系数舍入至分母 $`10^{22}`$。实际使用的波函数由[整数表](trial.json)定义，
```math
\phi=\sum_{n=0}^8 a_n\chi_n,\qquad k=\phi^2/\!\int\phi^2,\qquad
\Psi=\prod_p\phi(W_p).
```
试探态规范不变。[计算](local.py)检验 $`\phi\ge a_0-\sum_{n\ge1}(n+1)|a_n|\gt0`$。将 $`p=a_1/2`$ 代回，连同 $`n=9`$ 的遗漏行一起计入，逐点有
```math
\begin{aligned}
\left|x-H\phi/\phi-p\right|&\le\epsilon\le4.01\times 10^{-13},\\ 0.0819418233757022&\lt p\lt0.0819418233757023.
\end{aligned}
```
分子按 $`|\chi_n|\le n+1`$ 逐项界定。这个验证直接用全空间算子作用于给定的多项式，不要求二分已经找出精确根。

## 2. 面间相关怎样进入能量

对实函数令 $`\Gamma(g)=\tfrac14\sum_e|\nabla_e g|^2`$。经典平均 $`\mathbb E`$ 使用归一化密度 $`\Psi^2\propto\prod k`$。分部积分给出
```math
\frac{\langle\Psi,h\Psi\rangle}{\|\Psi\|^2}
=\mathbb E\Gamma(\log\Psi)
=\tfrac12\mathbb E h\log\Psi.
```
因此动能中的面间混合项可以通过单个面的边缘分布精确计入。由 $`H e^g/e^g=Hg-\Gamma(g)`$（在这一面上）和所有面等价，
```math
p_\Psi=\mathbb E\left[x-\tfrac12 H\log\phi\right]
=\mathbb E[x-H\phi/\phi]+\tfrac14\mathbb E[Hk/k].
\tag{2}
```
最后一项在独立面 Haar 权 $`k`$ 下等于零。按[三维周期格的层传递](LAYERS.md)计入关联后，该项落在 $`[0.00010544847975,0.00010581026574]`$，其宽度决定了 (1) 的精度。

## 3. 复算和反向测试

在本目录用 Python 3.10 以上运行，无第三方库。

```sh
python3 -BOS replay.py
```

- [递推与融合](local.py)先生成系数，再计算经典层的局部平均。[环枚举](masks.py)用方格边界和两条绕行线生成 $`2^{17}`$ 个偶子图，同时用顶点符号和交叉检验。
- [余项计算](bounds.py)以整数动态规划逐边累加标签权重和电能矩，最后用分数作迹估计。向上开方用整数平方根再增一。
- [独立复算](independent.py)从试探系数重新出发，用 $`s=\operatorname{Tr}U`$ 的普通多项式和 $`\int s^{2j}=\binom{2j}j/(j+1)`$ 算矩。此式可由平凡表示在基本表示偶数次张量积中的重数或球面一维积分得到。它用 $`(s^2-4)\partial_s^2+3s\partial_s`$ 计算电残差，用逐行自旋和、直接闭路枚举和总矩减低阶多项式重算层数据及两项尾矩。最后的迹不等式只在主程序中组装一次。
- [重放入口](replay.py)在临时目录生成试探输入，精确比较两套算法，核对存档，并依次破坏四个系数验证拒绝路径。计算完整链路空间中这个有限多项式的期望，无需将原 Hamiltonian 投影到有限自旋。
