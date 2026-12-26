# 三转子消息的尾界和二次型证书

[主证明及记号](README.md) · [区间映射](message.py) · [Haar 矩](moments.py) · [能量预算](energy.py) · [输出](energy.txt)

这里给出主证明 (4) 的全部常数。计算中保留分数，平方根取有理上界。以下中间小数仅帮助定位误差量级。

## 1. 未来消息不依赖有限阶截断的正确性

取 $`s=z\cdot x,\ t=z\cdot y,\ w=x\cdot y`$，时间在本节另记作 $`\tau`$，用**原始**时间单位，从终点向前计。忽略纯时间标量，未来消息满足

```math
\partial_\tau\Phi=\tfrac14\sum_{i=z,x,y}a_i
(\Delta_i\Phi+|\nabla_i\Phi|^2)+r(\tau)(s+t),\quad\Phi(0)=0,
\qquad (a_z,a_x,a_y)=(1,3,3).
```

写 $`p_m=s^i t^j w^k`$，$`m=(i,j,k)\ne0`$，$`n=i+j+k`$，$`(d_z,d_x,d_y)=(i+j,i+k,j+k)`$。自由部分的对角是

```math
-E_m=-\tfrac14\sum_a a_a d_a(d_a+2).
```

此式求和中的 $`a`$ 是转子标号，$`a_a`$ 是其速度。余下线性项由一对内积因子在共同转子上收缩，按有序对计。比如 $`s\,t`$ 在 $`z`$ 上收缩得到 $`w`$，$`s\,s`$ 在 $`z`$ 或 $`x`$ 上收缩得到 1。对梯度平方项，在两个单项式中各取一因子，同样收缩，再减去未收缩的原积。所有收缩都乘相应速度除以 4。这直接来自球面梯度投影 $`I-qq^{\mathsf T}`$。

将 $`-E_m`$ 移到左端，右端按时间卷积 $`e^{-E_m\tau}`$，得系数映射 $`T`$。定义

```math
R=9/8,\qquad
\|c\|_*=\sum_{m\ne0}E_m R^n\sup_\tau |c_m(\tau)|.
```

在 [454 个区间](coefficients.json) 内让各系数任意随时间变化，其他系数置零，记这个闭凸集为 $`K`$。每个区间包含零。区间乘法后，各分量的时间卷积夹在零与右端上下界除以 $`E_m`$ 所张的区间内。逐项裁剪到原区间，所有越界部分的加权和由 [message.py](message.py) 直接核验：

```math
\sup_{c\in K}\operatorname{dist}_*(Tc,K)
\le 2.052791\cdot10^{-6},\qquad
\rho_*=18475111/10^{12}.
```

对距离 $`K`$ 至多 $`\rho_*`$ 的函数，设 $`M_a=\sum R^n d_a\sup |c_m|`$。区间外贡献至多 $`\rho_*/3`$，因为每个非零指标有 $`d_a/E_m\le1/3`$。证明该比值时若 $`d_a=1`$ 用 $`E_m\ge3`$；若 $`a=z`$ 且 $`d_z\ge2`$，有 $`d_x+d_y\ge d_z`$，两项快动能至少为 $`9d_z/4`$，另加慢动能即可；快变量直接用自身及另一端的动能，见下面的核对。

对固定输入单项式，线性降次至多花费 $`\sum_a a_a d_a(d_a-1)/(4R)`$。非线性导数的两种次序至多花费 $`(1+1/R)\sum_a a_a d_a M_a/2`$。这里已经用时间卷积抵消目标能量权，并除以输入的 $`R^n`$。相对 $`\sum_a a_a d_a`$ 的加权平均是三种基本内积贡献的凸组合，故

```math
c_*=\max\{(M_z+3M_x)/4,(M_z+3M_y)/4,(M_x+M_y)/2\}
\le0.582826,
```

```math
(1+1/R)c_*/2\le3/(4R).
```

两项相加不超过 $`E_m/R`$。于是 Lipschitz 常数至多 $`8/9`$，且上面的越界量加 $`8\rho_*/9`$ 仍不超过 $`\rho_*`$。在任意有限时段的加权连续函数空间应用压缩映射。系数级数及其空间二阶导数绝对一致收敛，时间方程由积分式和同一绝对界恢复。补回纯时间标量再取指数得到正的热方程解，由唯一性就是未来权重。

严格地说，对快变量 $`d_x=1`$ 的情形，若另一端是慢变量，能量至少 $`(9+3)/4=3`$，若是快变量则更大。若 $`d_x\ge2`$，只看本身已有 $`3d_x(d_x+2)/4\ge3d_x`$。$`d_y`$ 同理。

**试算记录。** [trial.py](trial.py) 的无符号试算只给有限阶趋势。第一版有符号候选把源固定在 1，在允许准备段源为 0 的检验中失败。现用 [propose.py](propose.py) 让源在整个区间变化；正式验证从头计算区间像，也允许两次因子收缩后的所有新次数。独立的 [audit.py](audit.py) 用 Laplace 乘积公式重算 2924 个区间。

## 2. 隐藏梯度块

由交换对称和逐项裁剪可写

```math
\Phi=\alpha(s+t)+P,\qquad |\alpha|\le a=0.340435190661299 .
```

下文 $`a`$ 仅表示这个上界。余项包括整个半径球及盒内其余单项式。对一个单项式取 Hessian 块算子范数，可用 $`d_i d_j`$ 作界。对角项的球面第二导数中同一因子只贡献一个单位，异因子各贡献一个。于是 $`P`$ 的函数界、$`H_{zz},H_{zx},H_{xx},H_{xy}`$ 的界分别记为 $`p,h_{zz},h_{zx},h_{xx},h_{xy}`$，约为

```math
0.06452,\quad0.24027,\quad0.12635,\quad0.12582,\quad0.04364 .
```

半径球的函数代价为 $`\rho_*/3`$，每个二阶代价至多 $`4\rho_*`$，因 $`d_i d_j\le4 E_m`$。后面需要的 $`d_z(d_x+d_y)`$ 也不超过 $`4E_m`$，用 $`2d_z(d_x+d_y)\le2d_z^2+d_x^2+d_y^2`$ 即可。

固定 $`y`$，先去掉 $`x`$ 的过去消息中乘子 $`w_x`$。余下密度正比于 $`e^{b_x\cdot x+\Phi}`$。把切向量场 $`V_x`$ 乘密度平方根，在 Haar 空间上配方。型 $`|\nabla_x V_x|^2/2-H_{xx}\Phi(V_x,V_x)`$ 的积分成为协变导数平方的一半加势

```math
(\tfrac14\alpha z-\tfrac34 b_x)\cdot x\,I+
(\tfrac14\Delta_x P)I-H_{xx}P+
\tfrac18|\nabla_x(b_x\cdot x+\Phi)|^2 I .
```

对中间两项，每个单项式的负部代价至多 $`(d_x+3d_x(d_x-1))/4`$ 倍系数模。异因子两端单位梯度经投影后，沿测试方向 $`v`$ 的算子为 $`I/4-vv^{\mathsf T}`$，模至多 $`3/4`$。对盒内的 $`c s^2`$ 用精确式 $`c(I/2-2\nabla s\otimes\nabla s)`$，其负部由 $`\max(-c_{\min}/2,3c_{\max}/2)`$ 控制。合计 $`L\lt0.035994`$。

对第一项和协变导数，结论是下界 $`e=2/5`$。最低子空间为 $`P_x u`$（固定环境向量 $`u`$），协变导数平方的一半在其上为 $`1/2`$，由 $`\nabla(P_x u)=-(x\cdot u)I`$ 再微分可得。与此空间正交的切向场作为四分量环境向量场，其 Haar 均值为零；环境导数平方等于协变导数平方加场模平方。故奇分量至少为 $`(3-1)/2=1`$，偶补空间至少为 $`(8-1)/2=7/2`$。线性势只连奇偶块，模至多 $`w=(a+3b)/4`$。最低空间到奇块的模至多 $`w\sqrt{5/18}`$，由

```math
\frac{\int x_1^2(1-x_2^2)}{\int(1-x_2^2)}=\frac5{18}
```

得到，平行方向的比值更低。两次 Schur 补只需检查

```math
r_0=1-e-w^2/(7/2-e)\gt0,\qquad
(1/2-e)r_0\ge5w^2/18 .
```

放回 $`w_x\in[1-\delta,1+\delta]`$，原型乘 $`1-\delta`$，变动部分的导数平方非负，势的负部至多再损失 $`2\delta(a+h_{xx})`$。另一侧同理。舍去非负混合快导数平方，扣除快变量之间的交叉 Hessian，得到主文 (4) 第一式的

```math
d_0=1+\frac{(1-\delta)(e-L)-2\delta(a+h_{xx})}{1+\delta}-h_{xy}.
```

## 3. 把剩余的向量不等式降到平均值与方差

取乘积参考律 $`\mu`$，两球上的线性指数向量分别是 $`\alpha z+b_x,\alpha z+b_y`$，模都不超过 $`B=a+b`$。实际密度相对它还乘 $`w_x w_y e^P`$，最大最小比至多

```math
S=D e^{2p},\qquad \lambda_q\ge 3/S,\qquad
O=2a+h_{zz}+2(a+h_{zx})^2/d\ge\|\mathcal B\|_\infty .
```

Poincaré 估计由[线性倾斜谱隙](../innovations/TILT.md)、乘积方差张量化和密度比较得到。把主文 (4) 第二式中 $`A`$ 分为 $`q`$ 均值与波动。对波动块可保留

```math
G=9/S+1-\eta-O\gt 6.22 .
```

对均值块取单位方向 $`v\in T_z S^3`$，与波动的耦合至多为 $`\operatorname{sd}_q(\mathcal Bv)`$ 乘波动模。向量标准差取相对最优常向量的均方根。只需验证

```math
\mathbb E_\mu\langle v,\mathcal Bv\rangle+
\beta\,\operatorname{sd}_\mu(\mathcal Bv)+
S\,\operatorname{sd}_\mu(\mathcal Bv)^2/G
\le 1-\eta,\qquad
\beta\ge\operatorname{sd}_\mu(dq/d\mu).
\tag{1}
```

这是对均值误差用 Cauchy–Schwarz、对方差用 $`dq/d\mu\le S`$ 后的 Schur 补。

## 4. 各项怎样积分

令 $`h=v\cdot x,\ g=v\cdot y`$，记 $`M v=(P_x v,P_y v)`$，$`N=H_{fz}P`$，则

```math
\mathcal B=-\alpha(s+t)I+H_{zz}P+
d^{-1}(\alpha M+N)^*(\alpha M+N).
```

将删去 $`P,N`$ 后的项记为 $`\mathcal B_0`$。令 $`Z`$ 为主文第 2 节的配分函数，定义

```math
t_*=\frac{1/4+B^2/48}{Z(B)} .
```

对任意单位方向坐标，指数测度下二阶矩至少为 $`t_*`$。若指数向量模为 $`u`$，分子保留 0 次与 2 次便至少为 $`1/4+u^2/48`$，分母至多为 $`1+(Z(B)-1)u^2/B^2`$，此分式在 $`u^2`$ 上不增。又 $`\mathbb E_\mu s^2h^2\ge 1/(24 Z(B))`$。由主文的方向均值和方差界、两个球独立可得

```math
\begin{aligned}
\mathbb E_\mu\langle v,\mathcal B_0 v\rangle
&\le U=a(b-a)/2+2a^2(1-t_*)/d,\\ \operatorname{sd}_\mu(\mathcal B_0 v)&\le
W=a/\sqrt2+\frac{a^2}d\sqrt{2(1/4+b^2/16-t_*^2-1/(24Z(B)))} .
\end{aligned}
```

第一式中 $`-\alpha\mathbb E_\mu(s+t)\le|\alpha|(b-|\alpha|)/2`$，加入二次项后整个上界随 $`|\alpha|`$ 递增。第二式用 $`M^*M v=2v-hP_zx-gP_zy`$ 和 $`|\mathbb E_\mu(hP_zx)|\ge t_*`$；方向 $`v`$ 垂直于 $`z`$，所以 $`|\mathbb E_\mu h|\le b/4`$。

### 余项的 Haar 范数

写 $`H_0,M_0,P_0`$ 分别为逐个单项式上界的和，使用盒中系数绝对值的较大端点乘以下列对应的 Haar 均方根，

```math
|H_{zz}p_m v|,\qquad
|H_{fz}p_m v|,\qquad
|p_m-\mathbb E_{\rm Haar}p_m| .
```

总次数 1 至 6 用[导数程序](moments.py)精确积分，7 至 12 可直接用 $`d_z^2,d_z\sqrt{d_x^2+d_y^2},1`$。半径球用 $`4\rho_*,4\rho_*,\rho_*/3`$。各个平方都在独立反号 $`x\mapsto-x,y\mapsto-y`$ 下不变，故乘积倾斜后均方根至多放大 $`C=\cosh B`$。记 $`H=C H_0,\ M_1=C M_0`$。密度扰动标准差可取

```math
\beta=S\left(C P_0+\frac{\sqrt{2e^B}\delta}{3(1-\delta)}\right).
```

确实，乘子取对数后为 $`P+\log w_x+\log w_y`$。后两项独立，各自用对数在区间上的 Lipschitz 常数、主文第 2 节的 Haar 误差和单球密度上界即可。回到指数用导数上界除以归一化下界，得到因子 $`S`$。

### 余项的一阶平均

两个量需要分别按反号奇偶性积分，

```math
H_P\ge|\mathbb E_\mu H_{zz}P(v,v)|,\qquad
J_P\ge|\mathbb E_\mu\langle Mv,Nv\rangle|.
```

第二项对两球的内积分开作界。设待积标量单项式导数为 $`F`$，Haar 均值和二阶矩为 $`m_1,m_2`$。每球的倾斜密度奇部模至多 $`o`$，偶部去均值后模至多 $`e_0`$，其中

```math
o^2=(Z(2B)-1)/2,\qquad e_0^2=(Z(2B)+3)/2-2Z(B).
```

两式由直接积分 $`\sinh^2`$ 与 $`(\cosh-1)^2`$ 得到，归一化分母至少为 1。若两球均为偶，均值模至多

```math
|m_1|+\sqrt{m_2-m_1^2}\,e_0\sqrt{2+e_0^2}.
```

这里两种单球波动与双球波动互相正交。若有奇分量，直接用 $`\sqrt{m_2}`$ 乘两个密度分量的模上界，奇取 $`o`$、偶取 $`1+e_0`$。对 $`H_{zz}p_m(v,v)`$ 的奇偶是 $`(d_x,d_y)`$ 模 2，Haar 均值总为零。对第二项，在做快导数的那一球翻转一次奇偶。超过 6 次的平均直接用 $`d_z^2,d_z(d_x+d_y)`$，半径球各用 $`4\rho_*`$。

积分过程可以直接重建。固定 $`z=e_1,v=e_2`$，将 $`S_m=h\partial_s p_m+g\partial_t p_m`$ 对两个快变量求梯度得 $`H_{fz}p_m v`$。慢二阶导数向量为

```math
-(s\partial_s p_m+t\partial_t p_m)v+
(\partial_s S_m)P_zx+(\partial_t S_m)P_zy .
```

矩程序只需 $`s,t,w,h,g`$ 的多项式，展开 $`w=x\cdot y`$ 后用两份球面偶矩。[独立程序](audit.py)按八个实坐标直接投影微分，逐次降低偶矩，并核对 83 组结果。

### 代回

在 Haar 下，$`H_{fz}p_m`$ 的 Hilbert–Schmidt 范数的均方根等于作用在固定单位 $`v`$ 上的均方根乘 $`\sqrt3`$，由保持 $`z`$ 不变的旋转群得。这一平方也对两球分别为偶。因此

```math
\begin{aligned}
\mathbb E_\mu\langle v,\mathcal B v\rangle
&\le U+H_P+2aJ_P/d+M_1^2/d,\\ \operatorname{sd}_\mu(\mathcal B v)
&\le W+H+\sqrt2\,\big((1+\sqrt3)a+h_{zx}\big)M_1/d .
\end{aligned}
```

后式对 $`M^*Nv`$ 用 $`\|M\|\le\sqrt2`$，对 $`N^*Mv`$ 用 Hilbert–Schmidt 界，对 $`N^*Nv`$ 用 $`\|N\|\le\sqrt2 h_{zx}`$。程序上界分别约为 0.194310 和 0.452682。式 (1) 的密度偏移和方差代价分别约为 0.022956 和 0.040837，相加后仍比 0.26 小 0.00189 以上。

所有指数上界由截到 15 阶再加两倍首个舍弃项得到，$`Z`$ 用十项并按同样方式控制尾项。在所用区间，舍弃后相邻项比均不超过一半。平方根由整数平方根向上取整。判定通过只用分数。
