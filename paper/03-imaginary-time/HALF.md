# 沿空间接缝平移半个时间周期

[周期热迹主稿](PERIODIC.md) · [小盒的算子界](ENERGY.md) · [单步算例](half_step.py) · [单步余量](half_step.txt) · [完整证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/README.md)

**定理 4。** 对[主稿](PERIODIC.md)中的三维均匀 SU(2) Hamiltonian $`G=h-rW`$，固定格距，连续时间，无外荷并保留所有中心通量。下表每行适用于整个 $`0\le r\le R`$ 和每个 $`L\ge3`$。周期真空的物理 GNS 表示有同一下界。

| $`R`$ | $`m_L\ge`$ | $`R`$ | $`m_L\ge`$ |
| ---: | ---: | ---: | ---: |
| 0.50 | $`3680/8799`$ | 0.67 | $`100/1287`$ |
| 0.60 | $`2460/9721`$ | 0.68 | $`200/3981`$ |
| 0.65 | $`1410/10933`$ | 0.69 | $`117/12268`$ |
| 0.66 | $`1100/11127`$ | 0.69154 | $`2/1765`$ |

伸长空间方向时，已知第一个长度比的幂和，可以控制第二次伸长的代价。定理 3 容许整个次权重集中在一个向量上。实际上，在较低温度下，平移半圈会迫使奇、偶时间频率各占相当一部分，奇频率还须成对。下面从两种切分推出这一约束，给出无需整体凸性的优化，并单独算出第一次伸长的真空能差。

## 1　同一格子上的两个迹

固定两条横向边，沿第三条空间轴考虑整数长度 $`2\le a\lt h\lt b`$。在本节中 $`h`$ 指长度。取
```math
p=h/a\le2,\quad q=b/h,\quad
F_i(t)=\log Z_i(tT),\qquad H_i(t)=F_i(t)-tT B_i ,
```
其中 $`B_i`$ 为负真空能，$`T`$ 为基准时间。已知
```math
pF_a(t)-F_h(t)\le C,\qquad H_h(t/2)\le U .
\tag{1}
```
要估计 $`K'=qF_h(t)-F_b(t)`$。

取 $`4\mid N`$，时间片宽 $`tT/N`$。由[主稿第 2 节](PERIODIC.md)的构造，空间传递 $`K`$ 为实的非负自伴算符，核处处正，与层内的单片时间平移 $`R`$ 对易。令
```math
J=\operatorname{Tr}R^{N/2}K^a,\qquad
Y=Z_{2a}^{(N/2)}(tT/2).
```
上标指片数。扭转的周期格满足
```math
\langle(a,N/2),(0,N)\rangle_{\mathbb Z}
=\langle(2a,0),(a,N/2)\rangle_{\mathbb Z}.
```
两组生成向量互为整数线性组合，各链路、时间热核、空间磁权与 Haar 投影逐个相同。长度为 2 时仍有两条独立的平行边。沿右边的时间方向切开，设 $`A`$ 是长度 $`2a`$ 盒的单步时间传递，$`V`$ 沿该空间轴平移 $`a`$。电热核和 Gauss 投影两侧各乘半步磁权，故 $`A\succeq0`$，且与 $`V`$ 对易。于是
```math
J=\operatorname{Tr}VA^{N/2},\quad Y=\operatorname{Tr}A^{N/2},\quad
\operatorname{Tr}A^N=\operatorname{Tr}K^{2a}.
```
以 $`y_\pm`$ 记对合 $`V`$ 两个子空间的半周期迹。直接的积分为正，分组后的和的平方大于等于平方和，故
```math
0\lt J\le Y,\qquad J^2+Y^2=2(y_+^2+y_-^2)\ge2\operatorname{Tr}K^{2a}.
\tag{2}
```

## 2　奇频率所带的质量

最大特征值 $`k_0`$ 单重，严格正的相应特征向量在平移下不变。把其余特征值按重数列出，设
```math
x_i=(k_i/k_0)^a,\quad M=\sum_{i\ge1}x_i,\quad Z=\sum_{i\ge1}x_i^p,\quad
y=\sum_{R^{N/2}=-1}x_i .
```
选择共同本征向量，按 $`R`$ 的特征值 $`e^{2\pi i l/N}`$ 分组。奇 $`l`$ 正好给负号。实结构把 $`l`$ 送到 $`N-l`$，保持 $`k_i`$。自共轭的两个频率 $`0,N/2`$ 都是偶数，故 $`y`$ 由等权对组成。

在切分上，暂用实际的空间缺陷和实际的半时间缺陷分别代替 $`C,2U`$。由于 $`2a\ge h`$，
```math
1+M\le e^{C/p}(1+Z)^{1/p},\qquad
Y/k_0^a\le e^{2U/p}(1+Z)^{1/p},\qquad
J/k_0^a=1+M-2y .
\tag{3}
```
第二式由 $`Y\le[Z_h^{(N/2)}(tT/2)]^{2/p}`$ 得到。极限中的时间缺陷为 $`2H_h(t/2)-H_h(t)\le2U`$。下述严格条件可先将上界微增，在足够细的切分上使用，最后取极限。只需热迹的收敛。

写 $`\ell(v)=\log(1+e^{-v})`$。若 $`C\lt p\ell(w)-\ell(pw)`$，$`w\gt0`$，则归一化的首权重大于一半。否则归一化幂和至多为 $`2^{1-p}`$。把其余概率合成一项会增大幂和，由二点函数的单调性得 $`M\le e^{-w}`$。可以从 $`Z\le z=e^{-pw}`$ 开始递推。

给定 $`z`$，设
```math
m=e^{C/p}(1+z)^{1/p}-1,\quad E=e^{2U/p}(1+z)^{1/p}.
```
给两组各加 $`(m-M)/2`$ 的质量，保持差不变。由 (2) 和 (3)，补足后的奇组总量落在
```math
l=\max(0,(1+m-E)/2),\qquad
d=\min(m,(1+m-\sqrt{(2-E^2)_+})/2)
\tag{4}
```
这两个端点之间。定义 $`P_s(v)=(m-v)^s+2(v/2)^s`$。对 $`s\gt1`$，这个函数是凸的。分别集中两组权重，奇组集中在一对，于是可用
```math
z\gets\min\{z,\max(P_p(l),P_p(d))\}.
\tag{5}
```
任意有限次更新后重算 (4)，每步都是单独有效的上界。

## 3　只比较两项就能确定极值

令 $`\eta=p(q-1)`$，并记
```math
c_\eta=\begin{cases}2^{-\eta}&0\lt\eta\le1,\\ (1+\eta)^{-1}&\eta\ge1.\end{cases}
```
**引理。** 若
```math
(pq-1)(1+m^p)c_\eta m^\eta\lt p-1,
\tag{6}
```
则下一次伸长的代价满足
```math
K'\le\max_{v\in\{l,d\}}\{q\log(1+P_p(v))-\log(1+P_{pq}(v))\}.
\tag{7}
```
[原参数证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/SHIFT.md)核验更强的 Hessian 条件 $`p-1-m^p\gt(pq-1)(1+m^p)^2m^\eta`$，故也满足 (6)。

**证明。** 在切分上对次权重直接计算
```math
f=q\log(1+\sum x_i^p)-\log(1+\sum x_i^{pq}).
```
其坐标导数除以 $`pq`$ 为
```math
\phi(u)=\frac{u^{p-1}}{1+\sum x_i^p}
-\frac{u^{pq-1}}{1+\sum x_i^{pq}} .
```
对 $`0\le v\lt u,\ u+v\le m`$，有
```math
\frac{u^{pq-1}-v^{pq-1}}{u^{p-1}-v^{p-1}}
=\frac{pq-1}{p-1}\frac{\int_v^u x^{p-2}x^\eta\,dx}{\int_v^u x^{p-2}\,dx}
\le\frac{pq-1}{p-1}c_\eta m^\eta .
```
权 $`x^{p-2}`$ 递减，故加权平均至多为均匀平均。这可把 $`(x^{p-2}-y^{p-2})(x^\eta-y^\eta)\le0`$ 在方形上积分得到。若 $`\eta\le1`$，用凹性取中点。若 $`\eta\ge1`$，固定中点，向外等量移动两端会增大凸函数的均匀平均，最大区间为 $`[0,u+v]`$。

由 (6) 得 $`\phi(u)\gt\phi(v)`$，特别地取 $`v=0`$ 得坐标增加时 $`f`$ 不减。把小项的质量移给较大项，$`f`$ 增加。奇组按对做同样的转移，导数比较中的两项各取所在那一对的单项质量。因此可以先集中，再补足两组。无限序列先截取有限个偶项和完整的奇对，集中后连续取极限。余下只需考虑三项 $`(m-v,v/2,v/2)`$。沿这条线，导数为 $`pq[\phi(v/2)-\phi(m-v)]`$，在 $`2m/3`$ 左侧非正，右侧非负。这就证明了 (7)。

**小代价极限。** 固定 $`p,q`$，当 $`C\downarrow0`$ 且 $`U=o(C)`$ 时，可取 $`e^{-w}=2C/p`$。初始 $`z=O(C^p)`$，故 $`m\sim C/p`$，$`E=1+o(C)`$，$`l,d\sim m/2`$。于是
```math
K'\le q(C/p)^p\big(2^{-p}+2^{1-2p}+o(1)\big).
```
旧二点极值的首项为 $`q(C/p)^p`$。$`p=3/2`$ 时，新系数与它之比为 $`(1+\sqrt2)/4`$。这一比值来自一个偶项和一对奇项，对一般 $`U`$ 仍须代入 (4)。

## 4　第一次伸长可以单独核算

用 $`A=(2,3,3),\ B=(3,3,3),\ D=(4,3,3)`$，令 $`s=0.01505,\ x=4.1888`$。假设
```math
H_B(t)\le\ell(tx)\quad(t\ge1),\qquad
\tfrac32 F_A(t)-tT B_B\le ts\quad(t\ge2).
\tag{8}
```
取 $`t=2.7,\ p=3/2,\ q=4/3`$，在 (1) 中用 $`C=ts,\ U=\ell(tx/2)`$。二点检验可取 $`e^{-w}=1/32`$。经三次 (4) 和 (5)，最后一次同时用 (7)，有
```math
K'\lt0.004066,\qquad
tq\ell(x)+K'\lt t\ell(3.82)-\ell(3.82t).
```
这就控制了 $`tF_D(1)-F_D(t)`$，因为 $`F_D(1)\le qF_B(1)`$。再作一次时间方向的二点检验，
```math
H_D(t)\le\ell(3.82t),\qquad
T(qB_B-B_D)\le\frac{K'+H_D(t)}{t}\lt0.001518 .
```
若只看第一条空间缺陷，单一的次权重 $`(7/40)^2`$ 已满足该预算，下一次代价却超过 $`0.006188`$。这个对照只考察幂和放宽后的约束。

[短程序](half_step.py)用整数二分包围根式，对正指数的前 81 项求和，以几何级数控制尾项，对 $`\log(1+x)`$ 取交错级数的两项或三项。结果见[逐步记录](half_step.txt)。本算例特意只保留两位小数的时间系数，整条路径另行选取每次的时间。

## 5　原模型的输入及其传播

先用[定理 3](ENERGY.md)的两条二次型检验，得到 $`3B_A/2-B_B\le\epsilon`$。对 $`A`$ 的自由电能 $`4h_{\rm el}\le60`$ 精确数出各层 Gauss 不变态，余下按总占据数奇偶与非回退路生成函数上估。具体分层、两个独立的收缩次序与高层的极小极大比较见[自由谱计数](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/COUNT.md)。写 $`e^{H_A(t)}-1\le U_A(tT)`$，有
```math
H_B(t)\le\tfrac32F_A(t)-tT B_B\le D(tT),
\qquad D(v)=v\epsilon+\tfrac32 U_A(v).
```
例如 $`R=0.69154`$ 时，取 $`\epsilon=0.001218039,\ T=12.355,\ u=11.75`$。[最宽区间一行](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/model.txt)实际检验的是 $`D(u)\lt\ell(x_*u/T)`$ 及 $`D(2T)\lt 2s`$，其中 $`x_*\gt4.1888`$ 为[参数表](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/paths.json)末行的初始指数。前者以激发权重的幂和降温，后者以 $`F_A(t)/t`$ 单调，给出 (8)。

其余空间步骤按[主稿第 4 节](PERIODIC.md)累加已知真空能差和空间缺陷。若用到 (7)，就先在不晚于 $`t/2`$ 的时刻上界当前盒的激发迹。每次都在新盒的真空能差进入后续步骤以前，先作第 4 节所示的时间检验。最宽区间共 63 次伸长，85 个空间比较，先覆盖边长 3 到 3005，再从 3006 起用四方向加倍窗口。所得 $`Tm_L\ge7/500`$ 即给表中末行。相同窗口给[周期态的局部收敛](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/limit/README.md)，[谱测度传递](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/limit/GNS.md)保留下界。

### 核验及适用范围

在本目录运行

```sh
python3 -BOS half_step.py | diff -u half_step.txt -
```

其余行与全体积的证书取自[主线固定版本](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/README.md)。在该版本的 `research/free-exploration/2026-12-28-periodic/shear` 运行

```sh
python3 -BOS replay.py
python3 -BO replay.py --census --design --vectors
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --alternate --upstream
```

[反向的必要条件](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/835f9219da0f98987282c987843cc102d6269752/research/free-exploration/2026-12-28-periodic/shear/CEILING.md)说明了试探空间的作用。若沿用这 28 条路径和由短盒导出的早时刻条件，任取立方盒七阶试探系数，在 $`0.8025\le r\le1`$ 都无法通过。直接给定立方盒真实早时刻热迹时，这个排除区间缩为 $`0.84\le r\le1`$。均匀 $`r=1`$ 的体积一致谱隙仍待证明。
