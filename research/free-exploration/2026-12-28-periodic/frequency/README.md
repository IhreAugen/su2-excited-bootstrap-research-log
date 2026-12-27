# 所有周期的第二绕行系数都有负号

[两个系数的推导](../defect/TRANSFER.md) · [三间隙核与范数](NORMS.md) · [主谱与频率证书](SPECTRUM.md) · [复算及失败记录](REPLAY.md)

三维立方周期格，连续时间，完整无外荷 SU(2) 物理空间。仍取 $`G=h-r\sum_p \tfrac12\operatorname{Tr}U_p`$，$`P_L=-E_0(G_L)/(3L^3)`$。以下提取原点处的 Taylor 系数，保留原均匀耦合。设
```math
b_L=[r^{2L}]\,(P_L-P_{2L}),\quad d_L=[r^{2L+2}]\,(P_L-P_{2L}),
\qquad R_L=-\frac{d_L}{L b_L}.
```

**定理。** 对所有 $`L\ge3`$，$`b_L\gt0`$ 且 $`d_L\lt0`$。令 $`R_\infty=-\eta`$，其中 $`\eta`$ 由[原先的主态公式](../defect/README.md)给出。则
```math
0.042953669900\le R_\infty\le0.042953670490,\quad
0\lt R_3\lt R_\infty .
```
对所有 $`L\ge4`$，
```math
\frac{0.0004}{L}\lt R_L-R_\infty\lt\frac{0.006}{L},
\qquad
0.0038\lt\lim_{L\to\infty} L(R_L-R_\infty)\lt0.0040 .
\tag{1}
```

也就是说，多一对磁插入给出的相对系数 $`d_L/b_L`$ 包含负的线性项和一个趋于负常数的修正。最短周期 3 在极限的另一侧。这个结论不要求 $`R_L`$ 单调，实际上 $`R_5\gt R_4`$。固定 $`r=1`$ 时的压力差还包含更高阶，式 (1) 没有给出它们的和。

## 1. 转为带符号的谱平均

用[插入核](../defect/README.md)的记号。写 $`K=K_\omega,\ D=D_\omega,\ C=C_\omega`$ 及 $`G_\omega=K M_g K`$，这里的 $`G_\omega`$ 表示近邻插入。令
```math
J_\omega=D+6G_\omega+\tfrac12(KC+CK),\qquad z=\omega^2 .
```
由两个绕行系数的迹公式和偶性，对 $`L\ge3`$
```math
R_L=-\frac{\int_0^\infty\operatorname{Tr}(K^{L-2}J_\omega)\,d\omega}
{\int_0^\infty\operatorname{Tr}(K^L)\,d\omega}.
\tag{2}
```
分母严格为正。零频最高特征值记为 $`\beta`$。由[范数估计](NORMS.md)及[零频证书](../defect/limit.txt)，对所有实频率
```math
\|J_\omega+R_\infty K^2\|
\le 4.77\cdot10^{-6}+2.945\cdot10^{-6}
+\beta(1.30\cdot10^{-4})+0.043\beta^2
\lt0.26\beta^2 .
```

在 $`0\le\omega\le4`$ 上取最高特征值 $`\lambda(z)`$ 和其投影 $`\Pi(z)`$。定义
```math
\rho(z)=-\frac{\operatorname{Tr}(\Pi(z)J_\omega)}{\lambda(z)^2},
\qquad \rho(0)=R_\infty.
```
下一步使用三组[逐点不等式](SPECTRUM.md)，均已独立于周期 $`L`$ 验证
```math
\begin{aligned}
(1-0.131z)_+&\le\lambda(z)/\beta\le(1+0.129z)^{-1},\\ \operatorname{Tr}(K^2)-\lambda(z)^2&\le(0.18\beta)^2,\\ 0.0008z-0.00018z^2&\le\rho(z)-\rho(0)\le0.00106z .
\end{aligned}
\tag{3}
```
这里 $`0\le z\le16`$。第三行允许较高频率处振幅差为负。

## 2. 两种余量

对 $`n\ge2`$，由 $`\ell^n`$ 范数不超过 $`\ell^2`$ 范数，区间内除最高本征值外的归一化 $`n`$ 次幂迹积分至多 $`4(0.18)^n`$。区间外由[平方迹](NORMS.md)且 $`\sqrt{H(16)}\lt0.304\beta`$ 得
```math
\frac{\sqrt{H(\omega^2)}}{\beta}
\le 0.304\,\frac{25}{9+\omega^2}
\le 0.304\left(\frac{\omega}{4}\right)^{-32/25}
\quad(\omega\ge4).
```
最后一步是权重 $`9/25,16/25`$ 的算术几何平均。故除去区间内的主态后，总的归一化幂迹余量不超过
```math
T_n=4(0.18)^n+\frac{4(0.304)^n}{32n/25-1}.
```
特别地，在 (2) 的分子中减去 $`R_\infty`$ 倍分母后，以 $`\beta^L`$ 归一化，余量的绝对值至多 $`0.26 T_{L-2}`$。

## 3. 同一组积分覆盖无穷多个周期

设
```math
m_j=\int_0^\infty \omega^{2j}(1-0.131\omega^2)_+^L\,d\omega,\qquad
u_j=\int_0^\infty \omega^{2j}(1+0.129\omega^2)^{-L}\,d\omega .
```
只用 $`m_0,m_1,u_0,u_1,u_2`$，此处 $`L\ge9`$。下界的支撑落在 $`[0,4]`$ 内，上界向无穷延伸。对 (3) 第三行的正负两项分别用本征值下界和上界，得到
```math
\frac{L(0.0008m_1-0.00018u_2-0.26T_{L-2})}{u_0+T_L}
\le L(R_L-R_\infty)
\le \frac{L(0.00106u_1+0.26T_{L-2})}{m_0}.
\tag{4}
```
左侧分子为正，下面同时验证这一点和随 $`L`$ 的比较。

Beta 积分或分部积分给出 $`L`$ 加一时 $`m_j,u_j`$ 各自的倍率
```math
\frac{L+1}{L+j+3/2},\qquad \frac{L-j-1/2}{L}.
```
又 $`T_{n+1}/T_n\le0.304`$。因此 $`Lm_1/u_0`$ 递增，$`u_2/m_1,T_{L-2}/m_1,T_L/u_0`$ 递减。左侧一旦为正就递增。右侧的 $`Lu_1/m_0`$ 的倍率为 $`1-9/(4L^2)`$，$`LT_{L-2}/m_0`$ 亦递减。

在 $`L=9`$，从 $`L=1`$ 的 $`m_0=2/(3\sqrt{0.131})`$、$`u_0=\pi/(2\sqrt{0.129})`$ 递推，用 $`\pi\lt22/7`$、平方根的整数外包和
```math
m_1=\frac{m_0}{0.131(2L+3)},\qquad
u_1=\frac{u_0}{0.129(2L-3)},\qquad
u_2=\frac{3u_1}{0.129(2L-5)}
```
得 (4) 左侧大于 $`0.00049547`$，右侧小于 $`0.00583590`$。[有理核验](envelope.txt)还用两组[首项](../belt.txt)及[下一项](../defect/joins.txt)的分数验证 $`L=3,\ldots,8`$ 的结论。至此 (1) 的双侧不等式成立。

## 4. 首个有限周长修正

在零频附近 $`\lambda(z)=\beta(1-\sigma z+O(z^2))`$。由 (3) 可在分母用 $`s=\sqrt L\,\omega`$，在分子同时乘 $`L(\rho(z)-\rho(0))`$。区间内 $`(1+0.129z)^{-L}\le\exp[-0.129 s^2/(1+16\cdot0.129)]`$，增添的因子至多常数乘 $`s^2`$。两种余量指数小。支配收敛给出
```math
\lim_{L\to\infty} L(R_L-R_\infty)
=\rho'(0)\frac{\int_0^\infty s^2e^{-\sigma s^2}\,ds}
{\int_0^\infty e^{-\sigma s^2}\,ds}
=\frac{\rho'(0)}{2\sigma}.
```
[导数区间](certificate.txt)与[原曲率区间](../defect/limit.txt)给出 (1) 的最后一个结论。
