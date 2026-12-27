# 多一对磁插入怎样改变最短绕行

[周期压力表](../periods/README.md) · [首个绕行项](../BELT.md) · [空间传递的推导](TRANSFER.md) · [积分及误差证明](CERTIFICATE.md) · [分数区间](limit.txt)

原三维周期格上 $`G=h-r\sum_p\frac12\operatorname{Tr}U_p`$。设 $`P_L=-E_0(G_L)/(3L^3)`$，定义两个随周期移动的 Taylor 系数
```math
b_L=[r^{2L}]\,(P_L-P_{2L}),\qquad
d_L=[r^{2L+2}]\,(P_L-P_{2L}).
```

**定理。** 在上述归一化下，存在 $`\beta,\sigma\gt0`$ 及 $`\eta\lt0`$，使得
```math
\begin{aligned}
b_L&=\frac{\beta^L}{\sqrt{\pi\sigma}\,L^{3/2}}\left(1+O(L^{-1})\right),\\ d_L&=\frac{\eta\,\beta^L}{\sqrt{\pi\sigma L}}\left(1+O(L^{-1})\right),\\ \lim_{L\to\infty}\frac{d_L}{L b_L}&=\eta .
\end{aligned}
\tag{1}
```

| 量 | 下界 | 上界 |
| --- | ---: | ---: |
| $`\beta`$ | 0.00628734371264639596 | 0.00628734371264639597 |
| $`\sigma`$ | 0.130823471629 | 0.130823471631 |
| $`\eta`$ | −0.042953670490 | −0.042953669900 |

**解释。** 直带多一对插入，沿环可以选择 $`L`$ 个位置。三个局部机制的总效果为负。同面四次项造成的降低大于侧面带来的增加。特别地，对每个固定 $`r\ne0`$，第二项相对第一项的绝对值随 $`L`$ 线性增长。因此不能把首项本身当成随体积一致的相对近似。式 (1) 不控制全和的符号变化，亦不能直接用 $`\beta(1+\eta r^2)`$ 代替完整转移率。

## 1. 把三个局部量接回直带

在一条自由平稳 Haar 链路上，对区间 $`I`$ 记
```math
Z_I=e^{3|I|/4}\tfrac12\operatorname{Tr}(U_{\rm end}U_{\rm start}^{-1}),
\qquad Y_I=Z_I-1 .
```
写 $`I`$ 的中心为 $`x`$，长度为 $`u`$。区间积分测度为 $`d\rho(I)=dx\,d\mu(u)`$，$`d\mu=e^{-3u}du/4`$。设
```math
T(I,J)=\mathbb E(Y_IY_J)=f(|I\cap J|),\qquad
f(l)=\tfrac14 e^{3l/2}+\tfrac34e^{-l/2}-1 .
```
定义 $`g(u)=\int T(I,H)d\rho(H)`$，$`M_g`$ 是乘以 $`g`$ 的算子。两个非平凡的局部积分如下。

**横向面。** 经过同一条入口链路的两张横向面使链路增量的协方差响应为
```math
C(I,J)=2\int \mathbb E(Y_IY_JY_H)d\rho(H).
```

**同一张纵向面。** 取四条独立链路 $`U,A,V,B`$，写 $`W(t)=\frac12\operatorname{Tr}(U A V^{-1}B^{-1})(t)`$。对 $`t_1\lt t_2\lt t_3\lt t_4`$ 的每种完全配对，记所得两个区间为 $`H,H'`$，令
```math
A_I(H,H')=T(I,H)+T(I,H').
```
定义
```math
\begin{aligned}
D(I,J)&=\int_{t_1\lt t_2\lt t_3\lt t_4}
\Bigg[\mathbb E\left(Y_I(U)Y_J(V)\prod_{i=1}^4 W(t_i)\right)\\ &\hspace{9mm}-\sum_{\rm pairings}
\frac{e^{-3(|H|+|H'|)}}{16} A_I(H,H')A_J(H,H')
\Bigg]d^4t .
\end{aligned}
\tag{2}
```
方括号须先作差，单独对各项作全时间积分会出现真空平移体积。

取中心差的 Fourier 变换，在 $`L^2(d\mu)`$ 上记 $`K_\omega=\widehat T_\omega`$，其余核也用下标 $`\omega`$。这个 $`K_\omega`$ 和[直带证明](../BELT.md)的算子相同，常数 $`1/4`$ 已放入测度。对所有 $`L\ge3`$，有
```math
\begin{aligned}
b_L&=\frac{2}{L}\int_{\mathbb R}\operatorname{Tr}K_\omega^L\,\frac{d\omega}{2\pi},\\ d_L&=2\int_{\mathbb R}\operatorname{Tr}\Big[
 K_\omega^{L-2}D_\omega+
 6 K_\omega^L M_g+
 K_\omega^{L-1}C_\omega\Big]\frac{d\omega}{2\pi}.
\end{aligned}
\tag{3}
```
含 $`M_g`$ 的迹按 $`K_\omega M_g K_\omega`$ 夹心定义。三项分别是同面积次、六个纵向近邻和两个横向邻面。详细的[传递算符证明](TRANSFER.md)解释为何只需这三项，尤其为何不漏边长 3 的三角路径。有限格全压力的低阶表没有作为 (3) 的输入。

## 2. 积分集中在零频

[局部证书](CERTIFICATE.md)给出 $`C_\omega,D_\omega`$ 的一致算子范数界和零频附近的解析性。由[直带的 Gram 表示](../BELT.md)，$`K_\omega`$ 正且
```math
K_\omega(u,v)=\int_0^{\min(u,v)} f''(z)
\Phi_\omega(u-z)\Phi_\omega(v-z)\,dz,\quad
\Phi_\omega(a)=\frac{2\sin(\omega a/2)}{\omega},
```
其中零频处取极限。迹为 $`1/(14(9+\omega^2))`$。零频核在正长度上严格正，故最大本征值 $`\beta`$ 简单，有正的单位本征向量 $`v_0`$。对 $`\omega\ne0`$ 有 $`|\Phi_\omega(a)|\lt a`$ 对所有 $`a\gt0`$，取最大本征向量的模作比较得 $`\|K_\omega\|\lt\beta`$。核连续加上迹在无穷处趋零，给任意固定零频邻域外的严格一致间隔。

在零频附近，Gram 的两个因子及其导数均为 Hilbert–Schmidt，复频率在足够窄的条带中也成立。故最大本征值与秩一投影 $`\Pi_\omega`$ 为偶解析函数。令
```math
\begin{aligned}
R(u,v)&=\frac1{24}\int_0^{\min(u,v)} f''(z)
[(u-z)^3(v-z)+(u-z)(v-z)^3]\,dz,\\ \sigma&=\langle v_0,Rv_0\rangle/\beta.
\end{aligned}
```
由 $`K_\omega=K_0-\omega^2R+O(\omega^4)`$，最大本征值为 $`\beta_\omega=\beta(1-\sigma\omega^2+O(\omega^4))`$。正被积函数给 $`\sigma\gt0`$。

在小邻域中略去次本征值，在其外略去所有谱，给 (3) 两个积分造成的误差均为 $`O((\beta-\epsilon)^L)`$，其中 $`\epsilon\gt0`$ 可固定。确实，对每个余谱的幂只保留一次迹，其他幂用严格较小的算子范数，迹可积，三个插入算子一致有界。主谱项的第二个积分在提出 $`2\beta_\omega^L`$ 后剩一个偶解析函数，其零频值为
```math
\eta=
\frac{\langle v_0,D_0v_0\rangle}{\beta^2}
+6\langle v_0,M_gv_0\rangle
+\frac{\langle v_0,C_0v_0\rangle}{\beta}.
\tag{4}
```
中间式也可写成有界夹心除以 $`\beta^2`$。代换 $`s=\sqrt L\,\omega`$。缩小邻域后，$`\log(\beta_\omega/\beta)\le-\sigma\omega^2/2`$。指数项与 $`e^{-\sigma s^2}`$ 的差由 $`O(s^4/L)e^{-\sigma s^2/2}`$ 控制，振幅的变化为 $`O(s^2/L)`$。故首个积分中 $`\int\operatorname{Tr}K_\omega^L d\omega/(2\pi)`$ 等于 $`\beta^L(1+O(L^{-1}))/(2\sqrt{\pi\sigma L})`$。代入 (4) 及[严格负号](CERTIFICATE.md)即得 (1)。

## 3. 与独立有限格结果核对

[端点法](joins.py)只用 (2) 的局部展开，另生成普通链的所有时间次序。两个测试区间间若再接 $`m`$ 个中间区间，共 $`m+1`$ 条接触。每区间有一次开启、一次关闭，必须与每个相邻区间重叠。相邻双方刚同时开启时分配 $`f`$ 中的三种指数，任一端关闭时删去该斜率。叠加区间密度与局部衰减，对相邻时间隙逐个取速率倒数，最后一个端点后不再积分。取 $`m=L-3`$ 处理 $`D`$，取 $`m=L-2`$ 处理 $`C`$ 及 $`6T(I,J)g(u)`$。终点交换用于后者时，连接两端的整条普通链对称，所以积分不变。

[分项分数](joins.txt)中 $`L=3,4,5,6`$ 的总和与[完整周期差](../periods/pressure.csv)的八、十、十二、十四阶逐分数一致。边长 7、8 分别只求十六、十八阶的该系数，不表示全部十八阶压力已知。大体积结论本身只给充分大周期的负号。[后续实频率证明](../frequency/README.md)补齐中间所有周期，另给出首个有限周长修正的符号。

复现用本目录 `python3 -BOS replay.py`，重算两套局部展开、谱界及最短两例。加 `--full` 重新做全部有限周期的时间积分。
