# 把内部时间先积掉

[主结论](README.md) · [上一节的积分定义](../defect/README.md) · [两套局部展开](../defect/CERTIFICATE.md)

## 1. 三个时间差上的核

按[局部展开](../defect/chambers.py)的约定，$`C,D`$ 在每种事件次序中都是相邻时间差上的有理指数和。给两个测试区间乘上密度平方根，使长度 Hilbert 空间的测度变成 $`du`$。现在对测试区间的四个端点固定位置，积掉其余端点。依时序记相邻三个时间差为 $`a,b,c\gt0`$。每个外部次序的共轭核是
```math
B(a,b,c)=\sum W_{\alpha_1,\alpha_2,\alpha_3}
h_{\alpha_1}(a)h_{\alpha_2}(b)h_{\alpha_3}(c),
\qquad h_{(r,j)}(x)=e^{-rx/4}x^j/j!.
```
具体地，把原指数向量每个分量加上 $`6(i_k+j_k)`$，系数乘 $`1/4`$。四个外端点之前及之后的间隙各给 $`4/r`$。两个相邻外端点之间则在固定和下积分，恰为卷积。对这一组速率，作部分分式
```math
\prod_\ell(s+r_\ell/4)^{-1}=\sum_{r,j} w_{r,j}(s+r/4)^{-j-1}.
```
取逆变换就是 $`\sum w_{r,j}h_{(r,j)}`$。即使多个速率相同，式中的阶乘仍由卷积唯一确定。三个间隙相乘，按外次序及指数三元组累计，得到 $`W`$。

下表记测试区间长度为 $`u,v`$，中心差为 $`x=x_J-x_I`$。另三种次序由交换 $`I,J`$ 得到。每行从三个间隙到 $`(u,v,x)`$ 的绝对行列式均为 1。

| 先到后 | $`u`$ | $`v`$ | $`2x`$ | $`C`$ 项数 | $`D`$ 项数 |
| --- | --- | --- | --- | ---: | ---: |
| IIJJ | $`a`$ | $`c`$ | $`a+2b+c`$ | 9 | 73 |
| IJIJ | $`a+b`$ | $`b+c`$ | $`a+c`$ | 34 | 202 |
| IJJI | $`a+b+c`$ | $`b`$ | $`a-c`$ | 31 | 203 |

## 2. 先平方再定界

零频的绝对项上界把局部收缩中的正负项全部拆开，对标记插入太宽。这里先完成上述有符号求和。对每个 $`u,v`$，令 $`\widetilde B(u,v,x)`$ 表示上表给出的共轭核。Cauchy–Schwarz 给任一实频率
```math
\left|\int e^{-i\omega x}\widetilde B\,dx\right|^2
\le 2\int e^{|x|}|\widetilde B|^2\,dx .
```
再积 $`u,v`$，即得到算子 Hilbert–Schmidt 范数的平方界。上表中 $`|x|`$ 可用 $`(a+c)/2`$ 加上仅第一种次序才有的 $`b`$ 控制。于是平方积分化为三个单变量积分相乘
```math
\int_0^\infty h_{(r,j)}h_{(s,k)}e^{d x}\,dx
=\binom{j+k}{j}\left(\frac{4}{r+s-4d}\right)^{1+j+k}.
```
[`gaps.py`](gaps.py) 对每行计算**包括交叉项**的有理二次型，再乘 4，分别来自交换区间及 Cauchy–Schwarz。得到
```math
\|D_\omega\|\le 4.77\cdot10^{-6},\qquad
\|C_\omega\|\le 1.30\cdot10^{-4}.
```

## 3. 正夹心及平方迹

记 $`G_\omega=K_\omega M_g K_\omega`$。实频率核逐点取模后不超过零频核，故
```math
6\|G_\omega\|\le 6\operatorname{Tr}G_0
=\frac{988306526339}{335666267796787200}\lt 2.945\cdot10^{-6}.
```
计算在原长度测度 $`d\mu=e^{-3u}du/4`$ 下进行。令 $`(d_i,c_i)=(3/2,9/16),(7/2,3/16)`$，$`k_i=3-d_i`$。取 $`m=\min(u,v), l=|u-v|`$，则
```math
\begin{aligned}
K_0(m,m+l)&=\sum_i c_i e^{k_i m}\int_0^m t(t+l)e^{-k_i t}\,dt,\\ g(u)&=\sum_i\frac{c_i}{36d_i^2}(e^{-d_i u}-1+d_i u).
\end{aligned}
```
故所需迹为 $`K_0(m,m+l)^2(g(m)+g(m+l))`$ 对 $`e^{-6m-3l}\,dm\,dl/16`$ 的积分。[`gram.py`](gram.py) 只使用非负整次幂的指数积分。

令 $`z=\omega^2`$，$`H(z)=\operatorname{Tr}K_\omega^2`$。从主文的 Gram 公式交换两个因子，得到在 $`s,t\ge0`$ 上、相对 Lebesgue 测度的同非零谱核
```math
\frac{\sqrt{f''(s)f''(t)}e^{-3\max(s,t)}}{6(9+z)}
\left(\cos\frac{\omega l}{2}+\frac{3}{\omega}\sin\frac{\omega l}{2}\right),\qquad l=|s-t|.
```
这一步只需对 $`u\ge\max(s,t)`$ 积掉两个正弦的乘积。平方后先积 $`\min(s,t)`$ 再积 $`l`$，利用 $`f''(s)=\sum_i c_i e^{k_i s}`$，得
```math
H(z)=\frac1{18(9+z)^2}
\sum_{i,j}\frac{c_i c_j}{d_i+d_j}
\frac1{2p_i}\left(1+\frac{(p_i+3)^2}{p_i^2+z}\right),
\qquad p_i=3+d_i .
```
在 $`z\ge0`$ 上，$`(9+z)^2H(z)`$ 递减。这给出积分尾部的单调上界，毋须假设单个本征态上的有符号修正随频率单调。
