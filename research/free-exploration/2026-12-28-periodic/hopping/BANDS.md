# 两个横向方向怎样改变压力差的指数率

[主结论](README.md) · [分段恒等式](CUT.md) · [解析余项](CLUSTER.md) · [固定超额阶](CROSSOVER.md)

设 $`t=r^2`$，$`q=(q_1,q_2)`$ 为横向动量，$`K_\omega`$ 是[普通重叠核](../defect/README.md)，$`\lambda(\omega^2)`$ 是其零频附近的简单最高特征值，$`\lambda(0)=\beta`$。长度空间张量两个横向边方向，在 $`t=0`$ 时主特征值恰有两份。

## 1. 从迹级数到两个根

在 $`s=0`$ 附近，
```math
\mathcal H(s)=s\partial_s\sum_{k\ge2}\frac{\operatorname{Tr}Y(s)^k}{k}
=\operatorname{Tr}\!\left[Y(s)(I-Y(s))^{-1}sY'(s)\right].
\tag{1}
```
$`Y,Y'`$ 均为 Hilbert–Schmidt，且[频率积分有界](CLUSTER.md)。用右端延拓后，$`[s^L]\mathcal H`$ 对应的压力项还要除以 $`L`$。在原点附近的小圆周上，$`s`$ 的 Cauchy 积分与动量、频率积分可交换。

选择充分小的 $`a\gt0`$。$`|\omega|\le a`$ 时零耦合的两个根都在 $`s=1/\lambda(\omega^2)`$，其余谱远离。可取固定 $`R_1\gt1/\beta`$，使这两个根严格位于 $`|s|\lt R_1`$，其他谱的倒数严格在外，并有一致的间隔。$`|\omega|\ge a`$ 时，
$`\sup \|K_\omega\|\lt\beta`$，由[正核的严格比较](../defect/README.md)及迹在无穷处趋零得到。另取 $`R_2\gt1/\beta`$ 使此区间中 $`R_2\|K_\omega\|`$ 一致小于一。两段允许不同半径。

[解析界](CLUSTER.md)保证小复 $`t`$ 下 $`Y(s)`$ 对 $`s K_\omega\otimes I_2`$ 的扰动在两个固定圆盘上均为 $`O(t)`$。第二段直接在 $`R_2`$ 上估计系数，积分后为 $`O(R_2^{-L})`$。第一段把
$`M=I-Y`$ 按零耦合主空间及正交补分块。补空间块 $`D`$ 在整个 $`R_1`$ 圆盘内可逆。写 $`E=M_{11}-M_{12}D^{-1}M_{21}`$，则
```math
E=(1-s\lambda)I_2+O(t).
```
由行列式的辐角原理，在第一段圆盘内有两个根，计重数，均在原根的 $`O(|t|)`$ 邻域内。后一界可直接对非零核向量使用上式。对小实 $`t\ge0`$，实 $`s`$ 的 $`Y`$ 为自伴，因为开段层反转、时间反转和交换两个端点保留相应协方差，并且次数筛选也保留对称性。实 $`s`$ 沿根附近增加时 $`\partial_s E=-\lambda I_2+O(t)`$ 严格负定，故两根皆为实正数。

记两根的倒数为 $`p_1,p_2`$。下面核算它们在 (1) 中的权重。分块逆有恒等式
```math
M^{-1}=
\begin{pmatrix} I\\ -D^{-1}M_{21}\end{pmatrix}
 E^{-1}\begin{pmatrix}I&-M_{12}D^{-1}\end{pmatrix}
+\begin{pmatrix}0&0\\0&D^{-1}\end{pmatrix}.
```
第一项为有限秩。因 $`Y M^{-1}=M^{-1}-I`$，从 (1) 去掉该有限秩部分后，余下的算子乘 $`sY'`$ 仍为解析迹类。这里用 $`D^{-1}-I`$ 是 Hilbert–Schmidt。有限秩项循环移位后给 $`-s\operatorname{tr}(E^{-1}E')=-s\partial_s\log\det E`$。因此即使重根也只按重数贡献。移到外圆周，得到
```math
[s^L]\mathcal H=p_1^L+p_2^L+O(R_1^{-L})\qquad (|\omega|\le a).
```
外圆周逆算子一致有界，故余项可积。与[全格余项](CLUSTER.md)合并，存在 $`c\lt\beta`$，对小复 $`r`$ 一致有
```math
\frac{\Delta_L(r)}{r^{2L}}
=\frac1L\int_{-a}^{a}\left\langle p_1^L+p_2^L\right\rangle_q\,\frac{d\omega}{2\pi}
+O(c^L).
\tag{2}
```
原点按可去奇点处理。单个根在碰撞处无须对参数解析，幂和是解析函数。

## 2. 两个方向的分裂

在 $`E`$ 中，补空间的两次耦合是 $`O(t^2)`$。写 $`d,g,c_0`$ 为 $`D_\omega, G_\omega, C_\omega`$ 在长度主态上的期望。由[段核展开](CUT.md)，一阶矩阵是
```math
E=(1-s\lambda)I_2-t\left\{
s(c_0 I_2+\lambda^2 F(q))+s^2((d+6g)I_2+\lambda^3 V(q))\right\}+O(t^2).
```
用边中点的 Fourier 坐标。$`V`$ 的对角元是沿该边正反一步的两项，$`F`$ 的对角元是垂直平移一步的两项。每条垂直邻边既共顶点又共方格，因而
```math
V(q)+F(q)=
\begin{pmatrix}
2(\cos q_1+\cos q_2)&8\cos(q_1/2)\cos(q_2/2)\\ 8\cos(q_1/2)\cos(q_2/2)&2(\cos q_1+\cos q_2)
\end{pmatrix}.
```
记其两个特征值为 $`a_\pm(q)`$，即对角元加、减非对角元。解出两个倒根，按可交换的标号写为
```math
p_\pm=\lambda\big(1+t[-\rho(\omega^2)+\lambda a_\pm(q)]+O(t^2)\big).
\tag{3}
```
其中 $`-\rho=d/\lambda^2+6g/\lambda^2+c_0/\lambda`$，所以 $`-\rho(0)=\eta`$。在根处以 $`s=1/\lambda+O(t)`$ 代入上式的一阶矩阵，只改动 $`O(t^2)`$。该矩阵是实对称矩阵乘复标量，故为正规矩阵。若两个一阶候选根的间距超过常数乘 $`|t|^2`$，各自取半径足以支配余项的圆，用连续变形保留各一个根。若间距更小，两根都在同一 $`O(|t|^2)`$ 邻域，仍有 (3) 的一致估计。

## 3. 唯一最大值与固定耦合的渐近式

上支 $`a_+`$ 在横向动量环面上只于 $`q=0`$ 取最大值 12，且
```math
a_+(q)=12-2(q_1^2+q_2^2)+O(|q|^4),\qquad \max a_-\lt12 .
```
在 $`|\omega|,|q|`$ 足够小时，两支的一阶值分离。将 $`p=\lambda(1+t y)`$ 代回 $`E(1/p)`$，先除去公共 $`t`$ 再取行列式，由解析隐函数定理可知 $`y_+`$ 在 $`(\omega,q,t)=(0,0,0)`$ 附近联合解析。零耦合的简单长度投影在该邻域可用解析基表示，故上述 Schur 块也可解析选择。两轴独立反射、轴交换及时间反转不改变上支。于是对小正 $`t`$
```math
\log\frac{p_+(\omega,q,t)}{p_+(0,0,t)}
=-\sigma_t\omega^2-\gamma_t(q_1^2+q_2^2)
+O(\omega^4+t|q|^4+t\omega^2|q|^2),
```
$`\sigma_t=\sigma+O(t)`$，$`\gamma_t=2\beta t+O(t^2)`$。在 $`t=0`$ 时完全无横向依赖，故余项中含动量者均可提取 $`t`$。这给出局部唯一非退化最大值。对于其余 $`q`$ 和下支，一阶项在紧集上有严格损失，(3) 与同频率的 $`q=0`$ 上支比较即可。远离零频则有零耦合的严格谱损失。因此这个最大值是全局唯一的。取
```math
b(t)=p_+(0,0,t)=\beta\left[1+(\eta+12\beta)t+O(t^2)\right].
```
由[精确区间](returns.txt)，$`0.032494454061\le\eta+12\beta\le0.032494454652`$。这个正号来自横向动量为零的全部换边。

固定足够小的 $`r\gt0`$。对 (2) 的三维积分作 Laplace 展开，先以邻域外的严格损失去尾，再令 $`(\omega,q)=L^{-1/2}v`$。二次型正定且无三次项，余项给相对 $`O_r(1/L)`$。三次一维 Gaussian 积分均使用 $`d v/(2\pi)`$。因此
```math
\boxed{\displaystyle
\Delta_L(r)=
\frac{[r^2b(r^2)]^L}{8\pi^{3/2}\gamma_{r^2}\sqrt{\sigma_{r^2}}\,L^{5/2}}
\left(1+O_r(L^{-1})\right).}
```
每点迹在 (2) 已将两个方向相加。此处只剩一支，不能再乘二。横向曲率随 $`r`$ 归零，故这个固定耦合渐近式的误差常数没有宣称在 $`r=0`$ 邻域一致。
