# 不要求正负部等重的全物理隙下界

[热平均](README.md) · [单球耗散](SPHERE.md) · [压力证书](../pressure/README.md) · [先前的全格比较](../../2026-12-26-gap/TIME.md)

在 $`L^3`$ 三维周期格，$`L\ge6`$，令 $`N=3L^3`$ 同时为边数和面数。用完整电表示，$`h=-\Delta/4`$，$`V=\sum_p W_p`$，$`W_p=\tfrac12\operatorname{Tr}U_p`$。记

```math
G_r=h-rV,\quad P(r)=-E_0(G_r)/N,\quad K=G_r+NP(r).
```

记 $`m=m_L`$ 为无外荷物理空间去掉真空后的谱底。下表每一行都给出

```math
T_+m\,e^{2T_+m}\ge Y,\qquad
m\ge \frac{Y}{T_+}e^{-2Y},\qquad Y=e^{-D L^3}.
\tag{1}
```

| 范围 | $`T_+`$ | $`D`$ | 额外输入 |
| --- | ---: | ---: | --- |
| 任意 $`r\gt0`$ | 1.426 | $`4.78 r`$ | $`V\le N`$ |
| 任意 $`r\gt0`$ | $`1.612/\sqrt r`$ | $`11.42\sqrt r`$ | $`V\le N`$ |
| $`r=1`$ | 2.012 | **1.605** | $`P(1.45)\le0.28704`$ |

特别地，$`r=1`$ 时，[旧的全格估计](../../2026-12-26-gap/TIME.md)指数为 $`25.2 L^3`$。这里包括中性激发，因而与[单通量的面积界](ACTION.md)适用范围不同。所有行仍有体积损失。对于已证体积一致正隙的 $`0\le r\le2/9`$，应直接使用[漂移界](../../2026-12-26-gap/DRIFT.md)。

## 1. 不同符号的质量可以任意不均衡

有限格空间紧，基态由正热核唯一确定，处处为正且规范不变。取归一实物理本征函数 $`K\psi=m\psi`$。写

```math
\psi=\alpha u_+-\beta u_-,\qquad
u_\pm=\frac{(\pm\psi)_+}{\|(\pm\psi)_+\|_2},\qquad
\alpha^2+\beta^2=1 .
```

与正基态正交，故 $`\alpha,\beta`$ 都非零。对正负部作弱测试，局部梯度在对方支撑上几乎处处为零，故 $`\langle u_\pm,K u_\pm\rangle=m`$。令 $`v=\beta u_++\alpha u_-`$，它与 $`\psi`$ 正交。取 $`G_\pm=e^{-TK}u_\pm`$，则

```math
\begin{aligned}
\int G_+G_-
 &=\alpha\beta\big(\langle v,e^{-2TK}v\rangle-e^{-2Tm}\big)\\  &\le\alpha\beta(1-e^{-2Tm})\le Tm .
\end{aligned}
\tag{2}
```

这是本页的谱输入。它不使用某个对称变换把正负部互换，也不需要知道低能带有多少态。

## 2. 同时加热所有边

分别从 $`u=u_\pm`$ 出发，写 $`X=\langle u,hu\rangle/N`$，$`w=\langle u,Vu\rangle/N`$。则

```math
r w=X+P(r)-m/N .
\tag{3}
```

令 $`p_s=e^{s\Delta/4}u^2`$，$`x_s=k(p_s)/N`$，$`k(p)=\langle\sqrt p,h\sqrt p\rangle`$。取[单球式 (3)](SPHERE.md)的 $`a,C`$，用 $`\gamma=263/179`$，$`A=\gamma a`$。这里所有边都在扩散，故有

```math
x_s\le\frac{zX}{1+C(1-z)X},\qquad
z=e^{-As},\qquad
\frac1N\int p_s V=e^{-3s}w .
\tag{4}
```

后式中的 3 来自四条不同边各有 $`3/4`$。前式由 Riccati 不等式积分，$`x_0=X`$。先对光滑正初值证明，正负部的极限同[基本证明第 4.3 节](BASE.md)。具体地，取 $`\sqrt{\psi^2+\epsilon^2}\pm\psi`$ 各自归一，先应用 (4) 和下述传播比较，再令 $`\epsilon\downarrow0`$。能量在一阶 Sobolev 收敛下连续，终点密度对所有归一初值恒为一。只在取极限后对正负部使用 (3)。

令 $`b\gt0`$，$`\theta=Abt/2`$，取

```math
z=\cos^2\theta,\qquad
\dot s=b\tan\theta,\qquad
T=\frac{\pi}{Ab}.
```

两支使用同一 $`T`$。取 $`F(t)=\int p_{s(t)}\log(e^{-tK}u/\sqrt{p_{s(t)}})`$。由[基本式 (15)](BASE.md)在全部边上配方，

```math
F'(t)/N\ge-P(r)+r e^{-3s} w-(1+\dot s^2)x_s .
```

对 $`0\le\theta\le\pi/2`$ 的均匀角度记平均为横线，定义

```math
\begin{aligned}
H&=\overline{\cos^{2\nu}\theta},\qquad \nu=3/A,\\ M_b(X)&=\overline{\frac{X(\cos^2\theta+b^2\sin^2\theta)}
                         {1+CX\sin^2\theta}}
=\frac{u_0-1+b^2(1-1/u_0)}{C},\qquad u_0=\sqrt{1+CX}.
\end{aligned}
```

最后一式用 $`\tan\theta`$ 换元可得 $`\overline{1/(1+CX\sin^2\theta)}=1/u_0`$，再拆分分子即可。由 (4) 有 $`(1+\dot s^2)x_s\le X\max(1,b^2)`$，所以速度虽在终点发散，积分仍有限。代入 (4)，积分到 $`s\to\infty`$，两支末端都是 Haar 密度一，故

```math
\frac1{NT}\int\log(e^{-TK}u)
\ge-P(r)+H r w-M_b(X).
\tag{5}
```

## 3. 对不同的初始动能取同一个上界

若有不依赖于正负部的常数 $`d`$ 使

```math
P(r)-H r w+M_b(X)\le m/N+d ,
\tag{6}
```

则对两支的 (5) 相加，由 Jensen 及 (2)，

```math
\log(Tm)\ge \log\int G_+G_- \ge -2Tm-2NTd .
```

取 $`T_+\ge T`$，$`D\ge6Td`$，即得 (1) 的第一式。第二式按 $`T_+m\ge Y`$ 与否分开即得。

**前两行。** 由 (3)，(6) 左侧等于 $`m/N+(1-H)rw+M_b(X)-X`$。若 $`b=1`$，直接从角平均可见 $`M_b(X)\le X`$。一般 $`b`$ 下，$`u_0\ge1`$，$`u_0-1\le CX`$，所以 $`M_b(X)-X\le b^2/C`$。取 $`w\le1`$ 后分别用

```math
d=(1-H)r,\quad b=1,\quad l=1,
```

及

```math
d=(1-H)r+b^2/C,\quad b=1.062\sqrt r,\quad l=1/2,\quad h_0=0.338.
```

这里 $`h_0`$ 是[单球多项式](SPHERE.md)中的参数 $`h`$。$`l=1`$ 时 $`h_0`$ 不起作用。

**第三行。** 取 $`r=1`$。用同一支 $`u`$ 试探耦合 $`t=29/20`$ 的原格算子，记 $`Q=0.28704`$。由[压力上界](../pressure/README.md)有 $`X-tw\ge-Q`$，故

```math
P(1)-H w+M_b(X)
\le m/N+(1-H)Q/t +M_b(X)-\sigma X,\qquad
\sigma=1-(1-H)/t .
```

取 $`l=0.92`$，$`h_0=1.64`$，$`b=0.728`$。仅在这一步用压力，$`G_1`$ 的动力学一直保持不变。令

```math
f(u)=u-1+b^2(1-1/u)-\sigma(u^2-1).
```

对 $`u\ge1`$ 有 $`f''\le-2\sigma`$。因此 $`C(M_b(X)-\sigma X)=f(u_0)\le f(v)+f'(v)^2/(4\sigma)`$，其中 $`v=1.147`$。除以 $`C`$，再加 $`(1-H)Q/t`$ 即得可用的 $`d`$。

## 4. 取整与独立核对

三组参数均有 $`1\le\nu\le2`$。令 $`c_0=1`$，

```math
c_j=c_{j-1}\frac{j-1-\nu}{j}\frac{2j-1}{2j}.
```

这是 $`(1-\sin^2\theta)^\nu`$ 的二项式展开逐项取平均。$`j\ge2`$ 时各项非负，在端点用连续极限，或对非负尾项单调收敛。故 $`H\ge\sum_{j=0}^{120}c_j`$。用小一些的 $`H`$ 会同时增大 $`(1-H)Q/t`$ 和 $`M_b(X)-\sigma X`$，可以先替换再取上确界。[有理复核](full.py)还向下取到十位小数，并以 Machin 公式从上界定 $`\pi`$。第三行实际得到 $`T\le2.0116986297,\ 6Td\le1.6040672526`$，详见[分数结果](full.txt)。

压力输入先用[原程序](../pressure/verify.py)逐字节复跑。再用[另一套装配](comparison.py)从球面 Laplace 递推和一阶梯度内积重建矩阵，独立解完整 Gram 方程组，最后对 $`4`$ 倍尾隙乘 Schur 补的整数化矩阵做 Bareiss 消元。[154 个顺序主子式均为正](comparison.txt)。两路共用星比较的解析归约与截断，矩阵生成和线性代数分别核对。
