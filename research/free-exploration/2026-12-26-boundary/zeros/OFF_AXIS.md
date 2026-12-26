# 一个可证伪的猜测，低温零点能否全部留在虚轴

[热迹定义](README.md) · [所用分数](../bulk/energy.csv) · [独立验算](../bulk/halves.txt) · [程序](off_axis.py) · [输出](off_axis.txt)

**不能。** 对每个 $`L\ge13`$，记 $`n_\beta(q,R)`$ 为无外荷物理热迹 $`Z_\beta(z)`$ 落在

```math
|z|\le R,\qquad |\operatorname{Re}z|\gt q|\operatorname{Im}z|
```

内的零点数，计重数。则有以下严格下界，$`N=3L^3`$。

| $`q`$ | $`R`$ | $`\liminf_{\beta\to\infty} n_\beta(q,R)/(\beta N)`$ 大于 |
| --- | ---: | ---: |
| $`1/8`$ | 15 | $`2.59\times10^{-10}`$ |
| $`1/6`$ | 17 | $`1.44\times10^{-10}`$ |
| $`9/50`$ | 22 | $`4.98\times10^{-11}`$ |
| $`23/125`$ | 35 | $`9.8\times10^{-12}`$ |

这些外半径都比 1 大很多。这是一条对**角度**的限制，不说明离正实点 1 很近就有零点。也没有把时空离散作用的零点拿来替代 Hamiltonian 热迹。

## 1. 从热迹到幂和

对任意固定 $`\beta\gt0`$，未作复合的热迹是整函数。在物理空间作时间排序展开，或用热核对末端规范平均，

```math
\log |Z_\beta(z)/Z_\beta(0)|\le \beta N|\operatorname{Re}z|.
```

具体地，实势自由路径用正的热核，末端积分时先把终态相对初态作一次独立 Haar 规范变换再积分初态。复指数取模后只剩实部，$`|V|\le N`$。对半径 $`e t`$ 的圆用 Jensen 公式，半径 $`t`$ 内每根权重至少 1。故把每个零点赋质量 $`1/(2\beta N)`$ 后，总质量 $`\nu_\beta(|z|\le t)\le e t/\pi\le t`$。

记 $`p_n=[z^n]P_L(z)`$。在[起始圆盘](SEED.md)的每个紧子盘，真空代数单重且与其余谱有实部间隔，故热迹在充分大 $`\beta`$ 时无零点，$`\log Z_\beta/(\beta N)`$ 的各正阶系数趋向 $`p_n`$。这里使用[迹范数尾界](JENSEN.md)和真空分支的局部解析性。对 $`k\ge1`$，

```math
A_k=(-1)^{k-1}k p_{2k}
=\lim_{\beta\to\infty}\int \operatorname{Re}(-1/z^2)^k\,d\nu_\beta(z).
\tag{1}
```

积分指先取幂再取实部。为说明系数公式，固定时间，在无边界零点的半径 $`D`$ 圆盘除去所有内根的 Blaschke 因子。剩余对数的实部有调和延拓，边界对数模减中心原值后正部均值至多 $`\beta ND`$，负部均值由 Jensen 也至多此值。所以该解析对数的 $`n`$ 次系数为 $`O(\beta N D^{1-n})`$。每一内根 $`\xi`$ 的因子贡献 $`-(\xi^{-n}-(\bar\xi/D^2)^n)/n`$，其中第二部分的总量也为 $`O(\beta N D^{1-n})`$。送 $`D\to\infty`$，$`n\ge2`$ 的和绝对收敛，得 (1)。同样由计数界，

```math
\int_{|z|\gt R}|z|^{-2k}\,d\nu_\beta(z)
\le \int_R^\infty 2k\,t^{-2k-1}\,t\,dt=\frac{2k}{2k-1}R^{1-2k}.
\tag{2}
```

## 2. 矩阵的负主子式

若全部在虚轴，$`u=-1/z^2`$ 为正实数，便应有 $`A_2 A_4-A_3^2\ge0`$。实际精确值为

```math
A_2 A_4-A_3^2=
-\frac{7472950888270942597317863}{24525403821318889895810826240000}.
```

这一步只用第四、六、八阶。分数来自两种[真空算法](../bulk/ALGEBRA.md)，独立于任何零点拟合。

## 3. 偏离角度与数量

在 $`|\operatorname{Re}z|\le q|\operatorname{Im}z|`$ 内，写 $`u=x e^{it}`$，有 $`|t|\le t_0=2\arctan q`$。表内参数均满足 $`t_0\lt\pi/8`$。定义

```math
\eta=1+\frac{\sin^2 t_0}{\cos(2t_0)\cos(4t_0)},\quad
b=\frac{A_3}{\eta A_2},\quad d=\eta b^2,\qquad
F(u)=u^4-2bu^3+du^2 .
```

因 $`\cos^2(3t)=\cos(2t)\cos(4t)+\sin^2 t`$，在该扇区有 $`\cos^2(3t)\le\eta\cos(2t)\cos(4t)`$。故 $`\operatorname{Re}F(u)/x^2`$ 作为 $`x`$ 的二次式处处非负。而 (1) 给出其未除 $`x^2`$ 时的积分极限为 $`-\delta=A_4-2bA_3+dA_2\lt0`$。在扇区外、半径大于 $`R`$ 的负贡献按 (2) 至多

```math
D_R=\frac87 R^{-7}+\frac{12b}{5}R^{-5}+\frac{4d}{3}R^{-3}.
```

对剩余根用 $`|z|\ge a`$，先固定 $`a\lt3/16`$ 送 $`\beta\to\infty`$，再送 $`a\uparrow3/16`$。得到

```math
\liminf_\beta\frac{n_\beta(q,R)}{\beta N}\ge
\frac{2(\delta-D_R)}
{a^{-8}+2ba^{-6}+da^{-4}}\bigg|_{a=3/16}.
```

因 $`\cos t_0=(1-q^2)/(1+q^2)`$，全表可直接用分数检查。
