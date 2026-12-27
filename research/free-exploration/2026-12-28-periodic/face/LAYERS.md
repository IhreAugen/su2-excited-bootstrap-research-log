# 从一张二维环面控制三维试探压力

[试探态和能量恒等式](README.md) · [计算](bounds.py) · [独立的有限和](independent.py)

## 1. 正的层传递

用简写 $`\chi_n=\chi_{n/2}`$，$`d_n=n+1`$，置
```math
k=\sum b_n\chi_n,\qquad t_n=b_n/d_n,\qquad t=t_1 .
```
由[给定的有理数](trial.json)和特征标乘法逐项核验
```math
t_0=1,\quad 0\le t_n\le t^n,\quad n(n+2)t_n\le3nt^n,
\quad 0\lt t\lt1/6.
\tag{1}
```
$`n\gt16`$ 时 $`t_n=0`$。单层有 $`A=16`$ 个面和 $`2A`$ 条边。设 $`m`$ 为层边的乘积 Haar 测度，$`w(U)=\prod_{p\ {\rm in\ layer}}k(U_p)`$，$`z=w/\int w\,dm`$，$`d\nu=z\,dm`$。

将第三方向的链路积分，得到 $`L^2(\nu)`$ 上的算子
```math
T(U,V)=\int \prod_{e=(i,j)}k\!\left(U_e(g_i V_e g_j^{-1})^{-1}\right)\prod_i dg_i
=\sum_\sigma t_\sigma P_\sigma(U,V).
```
这里 $`\sigma=(n_e)_e`$，$`t_\sigma=\prod_e t_{n_e}`$。$`P_\sigma`$ 是按 **Haar** 内积取的指定自旋规范不变空间的投影核。每条边的卷积给定 $`t_{n_e}`$，顶点积分再给 Gauss 正交投影。移到 $`\nu`$ 内积后每个核仍半正定，因为二次型等于将 $`zf`$ 代入 Haar 二次型。不同核在这个新内积下通常不再正交。

令 $`P=|1\rangle\langle1|`$ 是 $`\nu`$ 下的常数投影，$`R=T-P`$。把一个跨层面的 $`k`$ 换成 $`Hk`$ 再对各面求和，给出
```math
D=\sum_\sigma E_\sigma t_\sigma P_\sigma,\qquad E_\sigma=\sum_e n_e(n_e+2).
```
总经典积分为 $`(\int w\,dm)^4\operatorname{Tr}T^4`$。一层共有 $`2A`$ 个跨层面，立方对称性使其逐面平均等于任意一个面的平均。由[式 (2)](README.md)，
```math
\left|p_\Psi-p-\frac{\operatorname{Tr}(T^3D)}{8A\operatorname{Tr}T^4}\right|\le\epsilon.
\tag{2}
```
下文所有算子均为有限秩，迹的循环性不涉及极限交换。

## 2. 前两层自旋和二维积分

记 $`s=\sum_e n_e`$。四价顶点要求奇标号边组成偶子图，非平凡支撑没有叶。由于格子二分，$`s`$ 为偶数。全偶而非空时，支撑至少包含一个四环，故 $`s\ge8`$。奇边子图至多六条边时，除空图外只能是简单四环或六环。四环上单独把一条边从 1 改成 3，端点无法耦合为单态。单独新增一条标号 2 的边需要一条四环的弦，二分简单图中不存在。因此 $`s=4,6`$ 只有标号 1 的简单环，对应的投影由该环的基本特征标生成，Haar 范数为一。

按[直接计数](masks.txt)，长 4、6 的环分别有 24、128 个。其中绕数模二为零的各有 16、32 个，即一个方格和两个共边方格的边界。确实，非零偶绕行至少长 8，提升到平面后长六的简单格路只能围住两个方格。其余的环均可在一条双格切线上作中心变号，保持层面权不变并使环平均为零。

对二维环面，若各面权为 $`k_p=\sum_n b_{p,n}\chi_n`$，则
```math
\int \prod_p k_p(U_p)\,dm=\sum_n\prod_p (b_{p,n}/d_n).
```
相邻面反向使用同一条边，Schur 正交性使标号相同，每条边给 $`d_n^{-1}`$，每个顶点给 $`d_n`$，再用环面欧拉关系。记均匀权时右侧为 $`Z_2(k)`$。于是
```math
B=\int z^2\,dm=Z_2(k^2)/Z_2(k)^2.
```
将一张面的权换成 $`k\chi_1^2`$ 得到归一化平均 $`g_d`$，两张不同面的权各换成 $`k\chi_1`$ 得 $`g_o`$。将一面或共边两面融合为面积 $`m_0=1,2`$ 的盘，盘权的系数是 $`d_n t_n^{m_0}`$。再乘 $`\chi_1`$ 给盘边界的基本特征标平均 $`\mu_{m_0}`$。这些运算见 [local.py](local.py)。

写 $`\langle F\rangle=\langle1,F1\rangle_\nu`$，$`R_4`$ 表示 $`s=4`$ 部分。Haar 空间中 $`z`$ 的正交分解给出
```math
u_4=16\mu_1^2,\quad u_6=32\mu_2^2,\quad u_8=B-1-u_4-u_6,\quad a_i=t^i u_i .
```
$`u_8`$ 包括所有其余阶。由 (1)，$`E_\sigma t_\sigma\le3s t^s`$。设 $`a=a_4+a_6,\ d=12a_4+18a_6`$，得到
```math
a\le\langle R\rangle\le a+a_8,\qquad
d\le\langle D\rangle\le d+24a_8,\qquad
b_4=\|R_4 1\|^2=a_4t^4(g_d+15g_o).
\tag{3}
```

单用 $`D\ge12R`$ 和 Hölder 即有一个较短的下界。由 $`\operatorname{Tr}(T^3P)\le(\operatorname{Tr}T^4)^{3/4}`$ 及 $`(\operatorname{Tr}T^4)^{1/4}\ge1+a`$，可将 (2) 的迹修正下界取为 $`12a/[8A(1+a)]`$，从而 $`p_\Psi\gt0.0820471487`$。

## 3. 其余扇区的平方和

对于任意实系数 $`c_\sigma`$，置 $`K=\sum c_\sigma P_\sigma`$。由 $`2z(U)z(V)\le z(U)^2+z(V)^2`$，再对其中一端作 Haar 积分，用投影正交性得
```math
\|K\|_{\rm HS(\nu)}^2\le B\sup_U\sum_\sigma c_\sigma^2 P_\sigma(U,U).
```
简单环的对角核至多 4。一般地，下式保留了顶点单态维数而省去每一个矩阵元的计算，
```math
P_\sigma(U,U)\le\prod_e d_{n_e}\prod_v \dim\operatorname{Inv}_v
\le\prod_e d_{n_e}^{3/2}.
```
第一步把每边的投影核写成维数乘特征标，展开成端点指标。顶点 Haar 投影的张量积与边上传输的幺正算子相乘后取迹，其绝对值不超过投影秩。第二步在每个四价顶点两两耦合。任取一个入射表象，它与另一个表象耦合的通道数至多为其维数，且无重数。四个维数的最小值不超过几何平均数，每条边出现于两端。

定义 $`H_i`$ 为所有 $`s\ge8`$ 且满足顶点奇偶规则的标号的和，权为
```math
E_\sigma^i\prod_e b_{n_e}^2/\sqrt{d_{n_e}},\qquad i=0,2.
```
这给出 $`R,D`$ 高阶对角和的上界。给定奇边集合后，每条边的权只按奇偶区分。固定奇边数即可合并，按 $`\min(s,8)`$ 和 $`E_\sigma`$ 的零、一、二次矩逐边更新。[主计算](bounds.py)中各权向上取整。独立方法用全部乘积的零、二次矩扣掉 $`s\lt8`$ 的占据数和，两个有理上界[完全一致](independent.txt)。

取 $`v_4=4\cdot24t^8,\ v_6=4\cdot128t^{12}`$。令 $`h,k_*,g,j`$ 分别是 $`R,D,R-R_4,D-12R_4`$ 的 Hilbert–Schmidt 范数上界，可取下列各式的平方根并向上舍入，
```math
B(H_0+v_6+v_4),\quad B(H_2+18^2v_6+12^2v_4),\quad
B(H_0+v_6),\quad B(H_2+18^2v_6).
```

## 4. 不对易的混合项

用 $`0\le K^2\le\|K\|K`$ 于两个余项，取上界
```math
x_4=\sqrt{b_4},\quad y=\sqrt{g(a_6+a_8)},\quad z_0=\sqrt{j(18a_6+24a_8)},\quad
x_*=x_4+y,\quad d_*=12x_4+z_0.
```
$`x_*,d_*`$ 控制 $`\|R1\|,\|D1\|`$，并且
$`|\langle D1,R1\rangle-12b_4|\le12x_4y+z_0 x_*`$。
写 $`a'=\langle R\rangle,d'=\langle D\rangle`$，直接展开
```math
\begin{aligned}
\operatorname{Tr}T^4
&=1+4a'+4\|R1\|^2+2(a')^2+4\langle R^3\rangle+\operatorname{Tr}R^4,\\ \operatorname{Tr}(T^3D)
&=d'(1+a')+2\operatorname{Re}\langle D1,R1\rangle
+2\operatorname{Re}\langle D1,R^2 1\rangle+\langle R1,DR1\rangle+\operatorname{Tr}(DR^3).
\end{aligned}
```
第一行下界用 $`(1+a)^4`$，末两项上界用 $`4hx_*^2+h^4`$。第二行最后三项依次落在 $`[-2d_*hx_*,2d_*hx_*]`$、$`[0,k_*x_*^2]`$、$`[0,k_*h^3]`$。最后一项的下界用正算子乘积的迹非负，上界用 Schatten 范数。代入 (3) 和 (2) 即得[两侧区间](bounds.txt)。
