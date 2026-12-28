# 用磁能二阶矩控制高电能层的热迹

[结果与复算](README.md) · [自由谱](../shear/COUNT.md) · [低标号比较](supporting.py) · [有理热尾](damping.py) · [区间热尾](alternative.py) · [反例](controls.py)

在短盒 $`A=(2,3,3)`$ 的完整物理空间上令 $`h`$ 为电能、$`q=4h`$、$`W=\sum_p W_p,\ W_p=\tfrac12\operatorname{Tr}U_p`$。本页的时间 $`t`$ 是实际虚时间，$`B_A=-\min(h-rW)`$。记
```math
c_0=4.469,\qquad \lambda=207/200,\qquad B_*=54\cdot0.0901013,\qquad
\nu_q(r)=q/4+c_0r^2-\frac r\lambda(q/4+B_*).
```
由[七阶试探和短周期比较](../lever/README.md)，$`B_A\ge c_0r^2`$，$`h+B_*-\lambda W\succeq0`$。下文取 $`1/2\le R\le0.7015,\ 0\le r\le R,\ t\ge8`$。用 $`d_q`$ 记自由物理谱在电能 $`q/4`$ 的重数。

## 1　去掉前面有限多个本征值

将 $`G+B_A`$ 的特征值从第零个开始排成 $`0=\mu_0\lt\mu_1\le\cdots`$。令 $`N=\sum_{q\le34}d_q`$，$`P`$ 投影到 $`q\ge35`$，则
```math
\sum_{i\ge N} e^{-t\mu_i}\le
\operatorname{Tr}_{P}\exp[-tP(h+c_0r^2-rW)P].
\tag{1}
```
极小极大原理给出压缩的第 $`i`$ 个特征值至多为原算符的第 $`i+N`$ 个，降低常数移位只会继续减小压缩特征值。这里没有假设压缩与磁能对易。

比较基准 $`\nu_q(r)`$ 很低，但一个电基矢要接近这个能量，必须让磁项几乎用尽整个算子界。第二矩能限制这种成分的权重。具体地，定义
```math
\eta_q=\frac{\lambda^2(54+3\lfloor q/3\rfloor)}
{4(q/4+B_*)^2}+\frac1{10^5}.
```
则 (1) 的右边至多为
```math
\sum_{q=35}^{60} d_q\eta_q e^{-t\nu_q(R)}
+\sum_{q\ge61} d_q e^{-t\nu_q(R)} .
\tag{2}
```

## 2　证明二阶矩因子

先取有限压缩 $`P_M=\mathbf1_{35\le 4h\le M}`$。在其像空间令 $`K=P_M(h+B_*-\lambda W)P_M\succeq0`$。由[有限矩阵的 Golden–Thompson 不等式](https://arxiv.org/abs/1408.2008)，
```math
\operatorname{Tr}\exp[-tP_M(h+c_0r^2-rW)P_M]
\le\sum_{\varphi} e^{-t\nu_q(r)}
\langle\varphi,e^{-tr K/\lambda}\varphi\rangle .
\tag{3}
```
右端选正交归一的逐边表示标号基。此处需要的是整个迹。对单个矩阵元套用同样的不等式一般会错，见下文反例。

每条边 $`e`$ 的标号为 $`n_e=2j_e`$。中心变换 $`U_e\mapsto-U_e`$ 在该基矢上只产生 $`(-1)^{n_e}`$。故 $`\langle W_p\rangle_\varphi=0`$。不同方格的四边集合不同，因此 $`\langle W_pW_{p'}\rangle_\varphi=0`$ 对 $`p\ne p'`$ 成立。短周期方向的两条边独立是这一步的必要几何约定。

若方格上某条边标号为零，基矢与这个变量无关。对它作 Haar 积分，特征标正交给出 $`\langle W_p^2\rangle_\varphi=1/4`$。其余方格只用 $`W_p^2\le1`$。每条边属于四个方格，每个全占据的方格需要四条占据边。由 $`q=\sum n_e(n_e+2)`$，全占据的方格数至多 $`\lfloor q/3\rfloor`$。令 $`d=q/4+B_*`$，则
```math
\langle K\rangle_\varphi=d,\qquad
\|(K-d)\varphi\|^2=\lambda^2\|P_M W\varphi\|^2
\le \frac{\lambda^2}4(54+3\lfloor q/3\rfloor).
\tag{4}
```

对 $`u,y\ge0,\ d\gt0`$ 有
```math
e^{-uy}\le(1-y/d)^2+e^{2-ud/2}.
\tag{5}
```
若 $`ud\le4`$，第二项已足够。若 $`ud\gt4`$，在 $`y\ge d/2`$ 仍可用第二项，在其余部分用 $`2\log(1-y/d)\ge-4y/d`$。对 $`K`$ 的谱用 (5)，取 $`u=tr/\lambda`$。第一项由 (4) 控制。$`q\ge35`$ 时 $`2c_0 R\lt d/\lambda`$，故 $`\nu_q(r)\ge\nu_q(R)`$。另有
```math
\nu_q(r)+rd/(2\lambda)-\nu_q(R)
\ge Rd/(2\lambda)-c_0R^2\ge2 .
```
最后一步只需在 $`q=35`$ 检验关于 $`R`$ 的凹二次式的两个端点。这样 (5) 的第二项合并到 (3) 后，提取 $`e^{-t\nu_q(R)}`$ 的系数至多为 $`e^{2-2t}\lt10^{-5}`$。对 $`q\ge61`$ 只用 $`e^{-uK}\preceq I`$。

有限电能和是压缩动能的型核，势有界。故每个固定序号的压缩特征值由上降到极限特征值。把未出现的指数权重补零即可对和用单调收敛。右边由下面的热尾控制。由此得到 (2)，全过程没有对截断模型调用空间反射正性。

**逐项比较的反例。** 取
```math
S=\operatorname{diag}(0,6),\qquad
K=\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
```
$`S+K`$ 的小本征值为 $`4-\sqrt{10}\lt1`$，相应投影的第二个对角元为 $`(1-3/\sqrt{10})/2\gt1/40`$。所以 $`(e^{-S-K})_{22}\gt1/120`$，而 $`(e^{-S}e^{-K})_{22}\le e^{-6}\lt1/120`$。这也是不能直接拿单个电层去比较相互作用热权重的原因。

## 3　接上低谱和无穷尾

对 $`1\le i\lt N`$ 依次使用下表的压缩下界。第一列是被去掉的最大自由标号 $`q`$，第二列是该下界用于多少个相继的谱序号。压缩用的是自由空间，估计作用在真实谱序号上。

| 去到 $`q`$ | 使用重数 | $`R=0.70`$ 处的下界 |
| ---: | ---: | ---: |
| 0 | 9 | 0.937 |
| 6 | 138 | 1.100 |
| 12 | 2043 | 1.590 |
| 18 | 42195 | 1.740 |
| 26 | 117976 | 1.860 |
| 27 | 2317344 | 1.880 |

新加的 18、26 两个分界在 $`r=0.70`$ 用[全通量轨道比较](supporting.txt)。其他节点沿用[原来去到 12 的下界](../lever/targets.csv)，因为进一步压缩会增加最小值。对任意两个相邻节点 $`a,b`$，以端点下界连线减去 $`c_0(r-a)(b-r)`$，然后只在 $`[a,b]\cap[0,R]`$ 取最小值。其他四行沿用原节点和相同的插值法。

第二个和按[非回退路计数](../shear/COUNT.md)处理。逐占据数扣去 $`q\le60`$ 的精确维数，余下的低占据依奇偶压到 61、62，至少 21 个槽的部分按 $`q\ge3\sum n_e`$ 求和。计算前要求 $`\exp[-3t(1-R/\lambda)/4]\le1/7`$。

把表内有限项、(2) 及高层的显式包围相加，得到 $`e^{-t B_A}Z_A(t)-1\le U_A(t)`$。在 $`R=0.70,\ t=12`$，原上界是 0.003422992137，新上界是 0.001256740281，两者都向上取整。[对照表](damping.txt)同时列出其他输入。
