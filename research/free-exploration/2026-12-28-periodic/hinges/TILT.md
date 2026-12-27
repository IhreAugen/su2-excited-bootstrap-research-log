# 四个面条件下单边四元数的均值和协方差

[相邻面修正](README.md) · [多项式证书](tilt.py) · [独立区间核对](independent.py)

取[给定的单面波函数](../face/trial.json)，$`f=\log\phi`$。对任意四个单位向量 $`v_i\in\mathbb R^4`$，设球面上单位四元数 $`q`$ 的分布为
```math
d\pi(q)\propto\prod_{i=1}^4\phi(q\cdot v_i)^2\,dq,\qquad
m=\mathbb E_\pi q,\quad \Sigma=\operatorname{Cov}_\pi(q).
```
这里 $`dq`$ 是归一化 Haar 测度。令
```math
s=0.112,\qquad t=0.176,\qquad u=0.281.
```
我们将用到以下一致界，
```math
|m|\le0.59,\quad sI\le\Sigma\le uI,\qquad
\Sigma\ge tI-(t-s)ww^{\mathsf T}
\tag{1}
```
其中 $`w`$ 为某个单位向量。所有小数均表示给定的有理数。

## 1. 试探多项式的斜率

在 $`[-1,1]`$ 上
```math
\begin{aligned}
0.976\,e^{0.331 x}&\le\phi(x)\le0.990\,e^{0.331 x},\\ 0\le2 f'(x)&\le0.722,\qquad
|3 f'(x)-0.99|\sqrt{1-x^2}\le0.046.
\end{aligned}
\tag{2}
```
证明时对指数截到十阶，余项用 $`0.331^{11}/[11!(1-0.331/12)]`$。第二行乘以正的 $`\phi`$，末项平方。把所得六个多项式（含 $`\phi`$ 本身）分别限制到长度 $`1/8`$ 的 16 个区间。在单区间上将自变量缩放到 $`y\in[0,1]`$，设多项式是 $`\sum_{i=0}^D c_i y^i`$。其 Bernstein 系数为
```math
b_k=\sum_{i\le k}c_i\binom{k}i/\binom{D}i,\qquad 0\le k\le D.
```
基函数 $`\binom Dk y^k(1-y)^{D-k}`$ 非负且和为一。[逐项下界](estimate.txt)全部严格为正。另用 Horner 区间在 [1221 个子区间](independent.txt)独立验证，第二种计算从特征标的显式二项系数开始，不调用递推或 Bernstein 程序。

## 2. 线性场

令 $`\lambda w=0.662\sum_i v_i`$，则 $`0\le\lambda\le2.648`$。在 $`\lambda=0`$ 时可任取 $`w`$。以下先看倾斜的 Haar 分布 $`\pi_0\propto e^{\lambda w\cdot q}\,dq`$。其均值为 $`(Z'/Z) w`$，协方差的横向和纵向特征值分别为
```math
T(\lambda)=Z'/(\lambda Z),\qquad R(\lambda)=(\log Z)'',
\qquad Z=\sum_{i\ge0}\frac{\lambda^{2i}}{4^i i!(i+1)!}.
```
均值由微分得到，协方差是旋转对称对数配分函数关于场向量的 Hessian。级数用球面偶次矩展开，零场取连续极限。

这两个特征值都递减。对 $`T`$，分子 $`Z'/\lambda`$ 与 $`Z`$ 的同次系数比为 $`1/[2(i+2)]`$。对 $`R`$，先写
```math
Z^2=\sum_i c_i\lambda^{2i},\qquad
c_i=\frac{\binom{2i+2}{i+1}}{4^i i!(i+2)!}.
```
这是二项卷积。由 $`Z''+3Z'/\lambda=Z`$，
```math
Z^2R=2Z^2-(3/\lambda)(Z^2)'-\tfrac12(Z^2)'',\qquad
\frac{[\lambda^{2i}]\, (Z^2R)}{c_i}=\frac{3}{2(i+2)(i+3)} .
```
两处的系数比递减，按正的分母各项加权平均也递减，因对 $`\log\lambda`$ 求导后是系数比与 $`2i`$ 的协方差。零场上界均为 $`1/4`$。均值模长随场递增，因为其导数为 $`R`$。

只需在 $`2.648`$ 计算两项下界与均值上界。取前十六项，分母的尾部用最后一对项的比值作等比上界，上述两列对固定场的项比均递减。得到
```math
T(2.648)\gt0.1988,\quad R(2.648)\gt0.126,\quad Z'/Z\lt0.527.
```
独立核对用 $`R=1-3T-(Z'/Z)^2`$ 及第一列分母和导数的上下界。

## 3. 返回条件分布

由 (2)，$`C=(0.990/0.976)^8\lt1.121`$，故 $`C^{-1}\le d\pi/d\pi_0\le C`$。任一分量的方差可写成减去常数后平方平均的最小值，因此协方差矩阵也在这两个倍数之间。横向系数下界 $`0.1988/1.121\gt t`$，纵向下界 $`0.126/1.121\gt s`$，上界为 $`1.121/4\lt u`$。任意单位方向的均值差是密度比减一与中心化坐标的内积，模长不超过 $`(C-1)/2`$。这证明 (1)。

最后考虑只改变一个 $`v_i`$ 的外边变量 $`c`$，其余三向量保持不变。$`v_i`$ 是三步绕路的积，$`c`$ 到 $`v_i`$ 为球面等距。对 $`m`$ 求导，
```math
\partial_\alpha m=\operatorname{Cov}_\pi(q,\partial_\alpha 2f(q\cdot v_i)),\qquad
\sum_{\alpha=1}^3|\partial_\alpha m|^2\le u\,(0.722)^2 .
\tag{3}
```
对每个外边正交切向量，用协方差 Cauchy 不等式后求和，利用 $`|\nabla_c(q\cdot v_i)|\le1`$ 和 (2)。对一个选定的边，连接两端的四条绕路两两不共边，所以每个外边至多影响一个 $`v_i`$。
