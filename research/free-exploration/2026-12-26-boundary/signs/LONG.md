# 长时间重抽后仍能辨认共同符号，需要什么结构

[索引](README.md) · [有限表复核](scan_long.py) · [判别饱和的分块反例](AMPLIFY.md)

接续[异常方向](MODES.md)，沿用三维均匀 $`r=1`$ 周期格、连续虚时间、完整表示、无外荷。以下区分物理虚时间与辅助重抽时间。证明在有限格上作估计，最后考察常数是否一致。

**结论。** 对一层的 $`n=L^2`$ 个法向变量，分别取独立钟重抽到 $`\tau=L`$，或作 $`L`$ 轮随机正反扫描。一轮指独立均匀随机排列扫遍各站，再按相反顺序扫回。令 $`q_L`$ 表示给定原观测和重抽结果的正负无序对后，共同符号的平均后验方差。

* 若 $`q_L\to0`$，可以沿子列区分两类情形。一类是出现依赖真实外部的实奇函数 $`f_Y`$，满足 $`|f_Y|\le1`$，平均平方趋于 1，平均单站条件方差之和为 $`o(1/L)`$。另一类是去掉共同符号以后，初始观测与 $`u_0=\lceil L/2\rceil`$ 时的无序对的互信息沿该子列趋于无穷。这个推论针对半程，不要求终点互信息也发散。第 6 节给出后一种情形所需的概率质量和信息增长速度。若半程无序对的相对密度 $`m_{u_0}`$ 一致可积，第一种结构和 $`q_L\to0`$ 等价。
* 无条件的比较包括第 3 节的两种重抽时间尺度、第 4 节的无序对信息损失界，以及第 5 节的时间延长估计。最后一项允许无序对一直保留相当多的中性信息。它只要求有足够概率质量不集中在极高的相对密度上。
* 第 7、8 节把判据化成给定 $`Y`$ 后的有限矩阵问题。一个静态的半正定规划同时检验所有低能奇函数，另一个量只看无序对。静态一项若有一致正下界，就已能给出单通量与中性隙的比较。对 $`q_L`$ 本身还需处理无序对信息。
* 第 9 节证明，存在真实概率为正的外部邻域，在这些外部下两种方式的条件标签方差到 $`L`$ 时都至多为 $`C e^{-cL}`$，平均已经覆盖所有无序对。证明利用冻结层的时空反射正性。再用真实真空的规范转动证明，这类按固定磁化方向选出的外部概率至多为 $`C e^{-cL^2}`$。

目前未能证明真实外部平均通过上述判据。条件层中出现的慢奇函数未必能拼成低能物理态。

## 1. 条件层、符号和三种概率

设 $`L\ge6`$，$`G=-\frac14\sum_e\Delta_{S^3,e}-\sum_p\operatorname{Tr}U_p/2`$，$`\Omega`$ 为正归一真空，$`\mu=\Omega^2dU`$。均匀选一张 $`x`$ 法向层，给定层外的完整双向历史 $`Y`$。条件层的群路径写作 $`X_i(t)`$，$`t`$ 是物理虚时间，当前行 $`S=X(0)`$ 的条件律为 $`\pi=\pi_Y`$。由[条件层分解](../membrane/SIGN.md)第 2 节，这是保留前后消息的真实条件律，$`\pi`$ 在 $`w\mapsto-w`$ 下不变。写

```math
K_i f=\mathbb E_\pi[f\mid S_{-i}],\qquad
\mathscr L=\sum_i(I-K_i),\qquad
D(f)=\langle f,\mathscr L f\rangle_\pi
=\sum_i\mathbb E_\pi\operatorname{Var}_\pi(f\mid S_{-i}).
\tag{1}
```

对向量函数沿正交坐标求和。$`K_i`$ 是重抽第 $`i`$ 站的正交投影。给定其他当前值的单站密度比至多 $`K=e^{64/3}`$，所以 $`D(f)\le\kappa\mathcal E_A^\pi(f)`$，其中 $`\kappa=4K/3`$，$`\mathcal E_A^\pi(f)=\frac14\int\sum_i|\nabla_i f|^2d\pi`$。所用单站估计见[单边对数导数](../compression/README.md)第 2 节。

### 1.1 初始观测

在 $`[-H,H]`$ 上，对每条横向键 $`ij`$ 取 $`Z_{ij}(t)=X_i(t)+R_{ij}(t)X_j(t)`$，其中 $`R_{ij}`$ 由 $`Y`$ 给定，触层半迹是 $`X_i\cdot R_{ij}X_j`$。用强度 1 的高斯记录 $`O=Z+B`$，$`B`$ 为独立的标准柱状高斯噪声。记 $`\rho_Y`$ 为记录边缘。取整数 $`H=\lceil5 e^{27}\log L\rceil`$，由[全强度观测](../signs/ENDPOINT.md)第 1 至 3 节，在固定 $`Y`$ 时有

```math
\mathbb E\operatorname{Var}(f(S)\mid O,Y)
\le D(f)+\eta\operatorname{Var}_\pi f,\qquad
\eta=2n\exp(-e^{-27}H)\le2L^{-3}.
\tag{2}
```

这里保留该证明式 (2) 的单站方差和，尚未用连续动能比较。固定记录及层的两个端点后，层内磁权被高斯似然抵消，各站独立。条件方差张量化后放掉额外信息，留下 (1)。端点残差由同一证明式 (7) 给出。本文只有从慢奇函数返回 $`q_L`$ 的方向用到 (2)。

### 1.2 两种辅助过程

给定 $`Y,S`$ 后，所有重抽的随机数独立于物理路径和记录。初值 $`W_0=S`$，边缘一直为 $`\pi`$。

1. 独立钟的转移为 $`P_u=e^{-u\mathscr L}`$，$`u\ge0`$。每站速率 1。
2. 取均匀随机排列 $`i_1,\ldots,i_n`$，令 $`R=K_{i_n}\cdots K_{i_1}`$。一轮正反扫描在测试函数上的转移是 $`P=\mathbb E_{\rm perm} R^*R`$。各轮独立取排列，$`P_u=P^u`$，$`u`$ 为非负整数。符号判别器看不到排列。这里 $`R`$ 与磁面矩阵分开使用。

两者都自伴、半正定并与整层反号对易。下文 $`P=P_1`$。只在固定 $`Y`$ 后使用这两个辅助过程，不把 $`u`$ 当作虚时间。

### 1.3 有向记录、无序对与乘积参照

给定 $`Y`$，在 $`\rho_Y(do)\pi_Y(dw)`$ 下写实际 $`(O,W_u)`$ 的密度为 $`a_u(o,w)`$。有限窗高斯平移保证 $`a_0`$ 存在，由可逆性 $`a_u=P_u a_0`$，算符作用于 $`w`$。写

```math
a_u^-(o,w)=a_u(o,-w),\qquad
m_u=\tfrac12(a_u+a_u^-),\qquad d_u=\tfrac12(a_u-a_u^-).
```

下文 $`\mathbb E_*`$ 表示先用上述乘积参照积分，再平均层与真实 $`Y`$。特别地 $`\mathbb E_*a_u=1`$。$`m_u`$ 是给出 $`[W_u]=\{W_u,-W_u\}`$ 时的相对密度，亦即实际 $`(O,[W_u])`$ 相对给定 $`Y`$ 后两边独立的密度，拉回到有向变量上。

给定 $`Y,O,[W_u]`$，选 $`w`$ 为代表时，$`W_u=w`$ 的概率为 $`a_u/(2m_u)`$。平均符号方差、最优判错率和去掉共同符号后的互信息依次为

```math
q_u=\mathbb E_*\left(m_u-\frac{d_u^2}{m_u}\right),\qquad
e_u=\tfrac12\mathbb E_*\min(a_u,a_u^-),\qquad
I_u^{\rm ev}=\mathbb E_*[m_u\log m_u].
\tag{3}
```

零分母处置零。这里 $`q_u`$ 就是前稿的 $`\bar Q_u`$。有 $`2e_u\le q_u\le4e_u`$。最优规则 $`h_u(o,w)=\operatorname{sgn}d_u(o,w)`$ 对 $`w`$ 为奇，平局按无序对可测地补足为奇符号。以有向当前值输入，判错就是 $`h_u=-1`$。随着 $`u`$ 增大，$`q_u`$ 和 $`e_u`$ 均不减。可在 $`m`$ 和 $`d`$ 同时施加后续转移后分别用 $`d^2/m`$ 的凸性和 $`|d|`$ 的凸性验证。$`I_u^{\rm ev}`$ 不增。有限窗内初始有向互信息至多 $`\frac12\mathbb E\|Z\|^2\le8nH`$，由相对纯噪声的高斯熵减去记录边缘的相对熵得到。

## 2. 静态量和物理谱底

记 $`N=\lfloor L/2\rfloor`$，$`u_0=L-N`$。在实可分 Hilbert 空间取值的奇函数上定义

```math
\Gamma_N(Y)=\inf_{\substack{F(-w)=-F(w)\\ \|F(w)\|\le1}}
 \left\{1-\mathbb E_\pi\|F\|^2+N D(F)\right\},\qquad
\gamma=\mathbb E_Y\Gamma_N(Y).
\tag{4}
```

$`0\le\Gamma_N\le1`$。向量空间可固定为 $`\ell^2`$。先截到有限维，再用稠密的连续函数逼近、取奇部并投到单位球即可。因为 $`\mathscr L`$ 在每个有限格上有界，该下确界可用同一可数族逼近，故可测，也能逐外部选择任意精度的试探函数。取向量值是为了能同时处理所有观测记录，后文说明趋零时可回到标量。

**与物理谱底的关系。** 记 $`\lambda=m_{100,L}`$，$`\delta=m_{0,L}`$，均相对真空，中性去掉真空。有

```math
\boxed{\quad
\gamma\le\sqrt{\lambda/\delta}+\frac{\kappa N}{L}\lambda,\qquad
\lambda\ge\min\left\{\frac{\delta\gamma^2}{4},\frac{\gamma L}{2\kappa N}\right\}.
\quad}
\tag{5}
```

取归一实单通量最低态与真空的比值 $`f`$。其绝对值中性，故 $`1-\mu(|f|)^2\le\lambda/\delta`$。截断 $`g=\max(-1,\min(1,f))`$ 满足

```math
1-\mu(g^2)=\tfrac12\mu|1-f^2|\le\sqrt{1-\mu(|f|)^2}.
```

在每张平行层上，$`g`$ 都是当前行的奇函数，因两道平行缝的反号只差顶点中心规范变换。给定外部后把它代入 (4)。层平均后，(1) 给 $`\mathbb E_Y D(g)\le\kappa\lambda/L`$，因为 $`L`$ 张层互不交且截断不增加动能。即得 (5)。这一方向不需要任何观测。

还可将 (5) 加强为对 $`\gamma`$ 线性的下界。为避免在截断点附近只得到平方根误差，令 $`c=\mu(|f|)`$，取 $`t\gt 1`$，将 $`tc f`$ 截到 $`[-1,1]`$。对 $`x\ge0`$ 有

```math
(1-t^2 x^2)_+\le \frac{t^2}{t^2-1}(1-x)^2.
```

在 $`tx\le1`$ 时清分母之差是 $`(1-t^2x)^2`$。代入 $`x=c|f|`$，利用 $`\mu(1-c|f|)^2=1-c^2`$，而动能至多放大 $`t^2`$ 倍，得到

```math
\gamma\le \left(\frac{t^2}{(t^2-1)\delta}
                   +\frac{\kappa N t^2}{L}\right)\lambda .
```

取 $`t^2-1=\sqrt{L/(\delta\kappa N)}`$ 给出

```math
\boxed{\displaystyle
 \lambda\ge\frac{\gamma}
 {(\delta^{-1/2}+\sqrt{\kappa N/L})^2}.}
\tag{5a}
```

因此在已有中性隙下界时，只需对 (4) 的截断奇函数费用给出正下界。仅用后验判错的反向推断可能太强，见[独立分块反例](AMPLIFY.md)。

**从静态量到符号方差上界。** 对两种方式均有

```math
q_L\le 38\gamma+2\eta .
\tag{6}
```

给定 $`Y`$ 取 (4) 的任意候选。若 $`v`$ 为共同符号的后验方差，$`F(W_L)`$ 在给定无序对后只差这个符号。以 $`\mathbb E[F(S)\mid O,Y]`$ 作预测得

```math
\mathbb E[v\|F(W_L)\|^2\mid Y]\le
2\mathbb E[\|F(W_L)-F(S)\|^2\mid Y]+2D(F)+2\eta .
```

第一项等于 $`4\langle F,(I-P_L)F\rangle_\pi`$。独立钟时至多 $`4LD(F)`$，扫描时由下节至多 $`16LD(F)`$。再加 $`1-\mathbb E_\pi\|F\|^2`$ 即可控制 $`\mathbb E[v\mid Y]`$。对 $`L\ge6`$ 有 $`(16L+2)/N\le38`$，故 (6) 成立。它说明若 $`q_L`$ 有一致余量，(5) 即可应用。第 4、5 节关心的是反方向，何时 $`q_L`$ 很小也迫使 $`\gamma`$ 很小。

## 3. 随机正反扫描与独立钟的比较

全节固定 $`Y`$。记 $`M=\mathbb E_{\rm perm}R^*R`$，$`D_M(x)=\langle x,(I-M)x\rangle`$，以及

```math
D_*(x)=\left\langle x,\frac{\mathscr L}{I+\mathscr L}x\right\rangle
=\inf_y\{\|x-y\|^2+D(y)\}.
```

右端最优 $`y=(I+\mathscr L)^{-1}x`$。这里范数在 $`L^2(\pi)`$ 中。对任意有限族正交投影 $`K_i`$ 有

```math
\boxed{\quad
\tfrac19 D_*(x)\le D_M(x)\le 4D(x),\qquad D_M(x)\le5D_*(x).
\quad}
\tag{7}
```

尤其不要求单站条件律是近邻相互作用。对任意整数 $`b\ge1`$，

```math
\boxed{\quad
\tfrac1{20}(I-e^{-b\mathscr L})\preceq I-M^b
\preceq 8(I-e^{-b\mathscr L}).
\quad}
\tag{8}
```

### 3.1 随机插入一个站点的证明

记 $`J_i=I-K_i`$。各站独立抽排序数 $`T_i`$，均匀分布于 $`[0,1]`$，按递增顺序作用 $`K_i`$。$`x(t)`$ 为排序数不超过 $`t`$ 的投影作用后的向量，$`x(0)=x`$，$`x(1)=Rx`$。这里 $`t`$ 只是排序参数。处理第 $`i`$ 站时删掉 $`e_i=J_i x(T_i^-)`$。对每条排列路径，

```math
B=\sum_i\|e_i\|^2=\|x\|^2-\|x(1)\|^2,\qquad \mathbb E B=D_M(x).
```

由 $`B\le 2\langle x,x-x(1)\rangle=2\sum_i\langle J_i x,e_i\rangle\le2\sqrt{D(x)B}`$，得上界 $`4D(x)`$。又 $`D_M(x-y)\le\|x-y\|^2`$，故 $`D_M(x)^{1/2}\le\|x-y\|+2D(y)^{1/2}`$，优化即得另一上界。

下界要排除沿排列缓慢转到不同方向却几乎不损失范数的情形。把第 $`i`$ 站从整次排列中拿出，保留其他排序数，得到 $`x^{(-i)}(t)`$。它独立于 $`T_i`$，且 $`x^{(-i)}(T_i)=x(T_i^-)`$。因此

```math
\mathbb E\int_0^1\sum_i\|J_i x^{(-i)}(t)\|^2dt=\mathbb E B .
```

重新插入后，两个过程在 $`T_i`$ 处相差 $`e_i`$，之后每一步均为同一收缩。故 $`\|x(t)-x^{(-i)}(t)\|\le\mathbf1_{\{T_i\le t\}}\|e_i\|`$。用平方和不等式得

```math
\mathbb E\int_0^1 D(x(t))\,dt\le4\mathbb E B .
\tag{9}
```

还需控制 $`x(t)`$ 离初值多远。把误差与当前向量配对，有

```math
\begin{aligned}
|\langle x(t),x-x(t)\rangle|
 &=\left|\sum_{T_i\le t}\langle J_i x(t),e_i\rangle\right|
 \le\sqrt{D(x(t))B},\\ \|x-x(t)\|^2
&=\|x\|^2-\|x(t)\|^2-2\langle x(t),x-x(t)\rangle
 \le B+2\sqrt{D(x(t))B}.
\end{aligned}
```

平均后由 (9) 得至多 $`5\mathbb E B`$。在 $`D_*(x)`$ 的变分式中代入 $`y=x(t)`$ 并平均，得到 $`D_*(x)\le9\mathbb E B`$。不需要对各站的导数或相互影响逐个取绝对值。

### 3.2 迭代及适用范围

设 $`r_b(z)=bz/(1+bz)`$。对非负算符它保持序，因为 $`r_b(Z)=I-(I+bZ)^{-1}`$，正逆算符反序。对 $`0\le z\le1`$，$`r_b(z)\le1-(1-z)^b\le2r_b(z)`$，对 $`z\ge0`$ 同样有 $`r_b(z)\le1-e^{-bz}\le2r_b(z)`$。由 (7)，

```math
\begin{aligned}
I-M^b&\succeq r_b(I-M)
 \succeq\frac{b\mathscr L}{9I+(9+b)\mathscr L}
 \succeq\tfrac1{10}r_b(\mathscr L),\\ I-M^b&\preceq 2r_b(I-M)\preceq2r_b(4\mathscr L)
 \preceq 8r_b(\mathscr L).
\end{aligned}
```

分母比较用 $`9+b\le10b`$，这就证明 (8)。它比较平稳二次型。$`q_L`$ 中的后验归一化还依赖整个无序对密度，故不能直接把两种 $`q_L`$ 作同样比较。

后面统一写 $`D_P(x)=\langle x,(I-P)x\rangle`$，则

```math
D_*(x)\le c_P D_P(x),\qquad
c_P=1\ \text{独立钟},\qquad c_P=9\ \text{随机正反扫描}.
\tag{10}
```

独立钟情形用 $`(1+z)^{-1}\ge e^{-z}`$。对固定不随机的单向扫描，本节下界和后文的自伴时间延长论证不作断言。

## 4. 从无序对信息的损失提取奇函数

### 4.1 从记录的密度到有界向量

先允许把当前密度裁掉一部分。取 $`0\le b_0(o,w)\le a_{u_0}(o,w)`$，$`b_j=P^j b_0`$。$`b_j`$ 是次概率密度，记总损失 $`\beta=1-\mathbb E_* b_0`$，熵泛函 $`\mathcal H(b)=\mathbb E_* b\log b`$。对每个 $`Y`$，构造以记录为坐标的向量

```math
F_j(w)(o)=\frac{\sqrt{b_j(o,w)}-\sqrt{b_j(o,-w)}}{\sqrt2}
\quad\text{属于 }L^2(\rho_Y).
\tag{11}
```

因 $`b_j\le a_{u_0+j}`$ 且 $`W_{u_0+j}\sim\pi`$，对几乎处处的 $`w`$ 有 $`\int b_j(o,w)d\rho_Y(o)\le1`$。展开平方得到

```math
F_j(-w)=-F_j(w),\qquad
\|F_j(w)\|\le1,\qquad
1-\mathbb E_Y\mathbb E_\pi\|F_j\|^2
=\beta+\mathbb E_*\sqrt{b_j b_j^-}.
\tag{12}
```

若有一个判错集 $`g(o,w)\in\{0,1\}`$，满足 $`g(o,-w)=1-g(o,w)`$，写 $`\varepsilon_j=\mathbb E_* b_j g`$。在 $`g=1`$ 和 $`g=0`$ 两片分别用 Cauchy–Schwarz，得 $`\mathbb E_*\sqrt{b_j b_j^-}\le 2\sqrt{\varepsilon_j}`$。若不裁剪，直接对给定无序对的后验用 Jensen，得到更方便的 $`\mathbb E_*\sqrt{a_u a_u^-}\le\sqrt{q_u}`$。

### 4.2 一步熵损失支付重抽能量

对每个 $`j`$，

```math
\mathbb E_Y D_P(F_j)\le
2\big[\mathcal H(b_j)-\mathcal H(b_{j+1})\big].
\tag{13}
```

固定 $`Y,o`$，在 $`w\sim\pi,w'\sim P(w,\cdot)`$ 上，记 $`x=b_j(o,w')`$，$`y=b_{j+1}(o,w)`$。于是 $`y`$ 是给定 $`w`$ 后 $`x`$ 的条件平均。相应熵差等于 $`\mathbb E[x\log(x/y)-x+y]`$，至少是 $`\mathbb E(\sqrt x-\sqrt y)^2`$。标量不等式可化成 $`z\log z-z+1\ge0`$，取 $`z=\sqrt{x/y}`$，边界按极限。再改用 $`\sqrt x`$ 的最佳条件均方预测，下界为

```math
\|\sqrt{b_j}\|_2^2-\|P\sqrt{b_j}\|_2^2
\ge D_P(\sqrt{b_j}) .
```

最后一步用 $`0\preceq P\preceq I`$。对 (11) 的两个分量分别应用，反号不改二次型，得 (13)。只需熵有限，条件熵差可先按非负的相对熵形式积分。

把 $`F_j`$ 再换成 $`G_j=(I+\mathscr L)^{-1}F_j`$。由
$`(I+\mathscr L)^{-1}=\int_0^\infty e^{-s}e^{-s\mathscr L}ds`$，
这一步保持奇性和单位球约束。由标量谱比较，$`\|F_j\|_2^2-\|G_j\|_2^2\le2D_*(F_j)`$，$`D(G_j)\le D_*(F_j)`$。对任意正整数 $`M`$ 和满足 $`\mathbb E_*\sqrt{b_j b_j^-}\le z`$ 的全部 $`0\le j\lt M`$，把 $`G_j`$ 代入 (4)，对 $`j`$ 平均，得到

```math
\boxed{\quad
\gamma\le\beta+z+
 \frac{2c_P(N+2)}{M}\big[\mathcal H(b_0)-\mathcal H(b_M)\big].
\quad}
\tag{14}
```

这里平滑一次是为了把一步转移的有界二次型换成原来的单站方差和，不能把 $`I-e^{-\mathscr L}`$ 直接当成 $`\mathscr L`$。

### 4.3 第一条可验收的条件

先不裁剪，取 $`M=N`$。有向互信息分解为

```math
\mathcal H(a_u)=I_u^{\rm ev}+\log2-
\mathbb E_* \left[m_u h\left(\frac{a_u}{2m_u}\right)\right],
```

其中 $`h(p)=-p\log p-(1-p)\log(1-p)`$。由 $`h(p)\le2\sqrt{p(1-p)}`$，最后一项在 0 和 $`\sqrt{q_u}`$ 之间。该标量界可分别使用 $`\log(1+x)\le\sqrt x`$。用 $`q_{u_0+j}\le q_L`$，取 $`C_P=4c_P`$，有

```math
\boxed{\quad
\gamma\le (1+C_P)\sqrt{q_L}
      + C_P\big(I_{u_0}^{\rm ev}-I_L^{\rm ev}\big).
\quad}
\tag{15}
```

因此若 $`\gamma\ge d\gt 0`$，而后半程无序对信息的下降不超过 $`d/(2C_P)`$，就有 $`q_L\ge d^2/[4(1+C_P)^2]`$。此处允许 $`I_{u_0}^{\rm ev}`$ 和 $`I_L^{\rm ev}`$ 本身很大。若无序对信息一直显著下降，仅用这一段熵差还不够。下一节利用长时判别接近完美所带来的额外约束。

## 5. 时间延长和相对密度截断

### 5.1 固定同一个末端判别器

取 $`A\ge1`$，用无序对密度裁去高峰，

```math
b_0=a_{u_0}\min(1,A/m_{u_0}),\qquad
\beta_A=\mathbb E_*(m_{u_0}-A)_+ .
```

$`m=0`$ 时乘子取 1。裁去质量恰为 $`\beta_A`$，因乘子为偶。保留密度 $`0\le b_0\le 2A`$。固定在第 $`L`$ 步最优的判错集 $`g=\mathbf1_{\{h_L=-1\}}`$，不随着延长后的时间改变它。对独立钟的非负实数 $`v`$ 或扫描的非负整数 $`v`$，置

```math
\varepsilon(v)=\mathbb E_* b_0 P_v g,\qquad
\varepsilon(N)\le e_L\le q_L/2.
\tag{16}
```

先向前推回较早时刻。若 $`0\le v\le N`$，固定 $`Y,o`$，令 $`r=\min(b_0/(2A),P_v g)`$。由正核及半正定性，

```math
\langle b_0/(2A),P_Ng\rangle_\pi
\ge\langle r,P_{N-v} r\rangle_\pi
\ge(\mathbb E_\pi r)^2
\ge\langle b_0/(2A),P_v g\rangle_\pi^2 .
```

最后一步用两因子都在 $`[0,1]`$，它们的最小值至少为乘积。平均后得
$`\varepsilon(v)\le\sqrt{2A\varepsilon(N)}\le\sqrt{Aq_L}`$。这个推回对固定判别器成立，无需每个较早时刻另找判别器。

### 5.2 有界解析函数的延长

定义

```math
\chi=\begin{cases}
\sqrt{q_L},&\text{独立钟},\\[2pt]
\min(1,\sqrt{q_L}+4/N),&\text{随机正反扫描}.
\end{cases}
```

对任意整数 $`a\ge1`$ 和 $`0\le v\le aN`$，在相应允许的时间点上有

```math
\boxed{\quad \varepsilon(v)\le\sqrt A\,\chi^{1/(\pi a)} .\quad}
\tag{17}
```

指数中的 $`\pi`$ 是圆周率。证明用 $`\operatorname{Re}z\gt 0`$ 上的
$`F(z)=\mathbb E_*[b_0 P^z g]`$。对独立钟 $`P^z=e^{-z\mathscr L}`$，扫描用谱幂，零谱上置零。对每个固定 $`Y`$ 用谱定理再积分即可得到解析性，因 $`\|P^z\|\le1`$，且

```math
|F(z)|\le(\mathbb E_* b_0^2)^{1/2}(\mathbb E_*g^2)^{1/2}
\le\sqrt{2A}\sqrt{1/2}=\sqrt A.
```

独立钟时，正实段 $`(0,N]`$ 已有 $`|F|\le\sqrt A\,\chi`$。扫描时只在整数点上有概率解释。对实数 $`x\gt 0`$，由 $`\sup_{0\lt p\le1}p^x|\log p|=1/(ex)`$，有 $`|F'(x)|\le\sqrt A/(ex)`$。将 $`[N/2,N]`$ 中每个点与其右侧最近整数比较，得到 $`|F|\le\sqrt A\,\chi`$。在非整数点没有使用 $`P^x`$ 的保正性。

独立钟取 $`r_0=0`$，扫描取 $`r_0=N/2`$。在 $`\operatorname{Re}z\gt r_0`$ 中割掉实段 $`(r_0,N]`$。变换

```math
w=\sqrt{\left(\frac{z-r_0}{N-r_0}\right)^2-1}
```

取实部为正的支，将域映到右半平面，割线两岸对应虚轴 $`[-i,i]`$。实点 $`v\gt N`$ 看这段边界的调和测度为

```math
\frac2\pi\arctan\frac1{w(v)}
=\frac2\pi\arcsin\frac{N-r_0}{v-r_0}
\ge\frac1{\pi a}\qquad (N\lt v\le aN).
```

第一步也可直接积分右半平面的 Poisson 核。对 $`\log(|F|/\sqrt A)`$ 使用次调和上界，割线上至多 $`\log\chi`$，其余边界至多零。可先将对数由下截断，用有界次调和函数的 Poisson 上界，再令截断撤去。由此得 (17)，$`\chi=0`$ 可用极限。早于 $`N`$ 的实际时间点由前一小节已经满足同一上界。

**整数点误差还可进一步降低。** 若扫描的 $`q_L`$ 极小，以上 $`4/N`$ 只给出对数级的延长尺度。对 $`N\ge16`$，(17) 及其后续不等式中的扫描参数还可取

```math
\chi_{\rm int}=\min\left\{\chi,\,
\min_{1\le k\le\lfloor N/8\rfloor}
\left[16^k\sqrt{q_L}+(4k/N)^k\right]\right\}.
```

确实 $`x\in[N/2,N]`$ 时，在 $`[\lceil N/2\rceil,N]`$ 选离 $`x`$ 都不超过 $`k`$ 的 $`k`$ 个连续整数，用 $`F/\sqrt A`$ 在这些点的值作 Lagrange 插值。权的绝对值和至多 $`k^{k-1}2^{k-1}/(k-1)!\le16^k`$。实轴上 $`F`$ 为实，半径 $`N/4`$ 的复圆盘给出 $`k`$ 阶导数除以 $`k!`$ 的上界 $`(4/N)^k`$，故实插值余项至多 $`(4k/N)^k`$。这就改进了割线上的模上界。若 $`q_L=0`$ 取 $`k=\lfloor N/8\rfloor`$，若 $`0\lt q_L\lt 1`$ 可取 $`k`$ 约为 $`\min\{N/8,\log(1/q_L)/(4\log16)\}`$。因此 $`\chi_{\rm int}`$ 至多为 $`C\exp[-c\min\{N,\log(1/q_L)\}]`$，有界的小参数区间调大 $`C`$ 即可。这一步不对非整数轮的转移赋予概率意义。

### 5.3 只需控制无序对高峰的质量

在 (14) 中取 $`M=aN`$。自伴性给 $`\mathbb E_* b_j g=\varepsilon(j)`$，所以由 (12)、(17) 可取

```math
z=2A^{1/4}\chi^{1/(2\pi a)},\qquad
\mathcal H(b_0)-\mathcal H(b_M)\le\log(2A)+1/e .
\tag{18}
```

第二式只用了 $`b_0\le2A`$、总质量不超过 1 和 $`x\log x\ge-1/e`$。得到本稿的主要比较

```math
\boxed{\quad
\gamma\le \beta_A+2A^{1/4}\chi^{1/(2\pi a)}
       +\frac{C_P}{a}\big(\log(2A)+1/e\big),
\qquad C_P=4c_P.
\quad}
\tag{19}
```

增大 $`a`$ 可以降低熵差费用，但也减小 $`\chi`$ 的指数。这里延长的只是同一个辅助转移。原始物理判据和判别器始终在 $`u=L`$ 处取值。

## 6. 长时饱和所需的量化结构

### 6.1 两个可检查的阈值

设 $`0\lt d\le1`$ 且 $`\gamma\ge d`$。给 $`A\ge1`$，取

```math
a=\left\lceil\frac{4 C_P(\log(2A)+1/e)}d\right\rceil,\qquad
\chi_*=\left(\frac d{8 A^{1/4}}\right)^{2\pi a}.
```

若 $`\chi\le\chi_*`$，(19) 强制

```math
\boxed{\quad
\beta_A\ge d/2,\qquad
\Pr_{\rm actual}\{m_{u_0}\gt A\}\ge d/2,\qquad
I_{u_0}^{\rm ev}\ge(d/2)\log A-1/e .
\quad}
\tag{20}
```

第一项由后两项费用各不超过 $`d/4`$ 得到。第二项由实际无序对的密度是 $`m_{u_0}`$ 得到，第三项在此事件内用 $`\log m\ge\log A`$，其余用 $`m\log m\ge-1/e`$。

反过来，若 $`\gamma\ge d`$ 且某个固定 $`A`$ 使 $`\beta_A\lt d/2`$，则独立钟有 $`q_L\gt \chi_*^2`$，随机正反扫描有 $`q_L\ge(\chi_*-4/N)_+^2`$。对大 $`L`$ 给出一致正下界。阈值常数很小，作用是给出与体积无关的数学判据。

消去 $`A`$ 也有一个只含互信息的形式。设 $`B=I_{u_0}^{\rm ev}`$，取 $`\log A=4(B+1)/d`$。由 $`\beta_A\log A\le B+1/e`$ 得 $`\beta_A\lt d/2`$。此时 $`a\le C(B+1)/d^2`$，$`\log(8A^{1/4}/d)\le C'(B+1)/d`$。所以

```math
\gamma^3\log(1/\chi)\le C''(1+I_{u_0}^{\rm ev})^2 .
```

当 $`\gamma\gt 0`$ 时在上式推导中取 $`d=\gamma`$ 即可。故若 $`\gamma`$ 不降到零而 $`q_L\to0`$，在 $`\gamma`$ 保持正下界的子列上至少需要平方根对数级的信息增长。独立钟时下界为 $`c_d\sqrt{\log(1/q_L)}-1`$，扫描时用第 5.2 节的插值改进，得到 $`c_d\sqrt{\min\{N,\log(1/q_L)\}}-C_d`$。仅靠判别器本身能读出一比特，得不到这种增长。

### 6.2 何时等价于单个实奇函数

对正在使用的辅助过程，若

```math
\lim_{A\to\infty}\limsup_{L\to\infty}
 \mathbb E_*(m_{u_0}-A)_+=0 ,
\tag{21}
```

则 $`q_L\to0`$ 当且仅当 $`\gamma\to0`$。从前者到后者，在 (19) 固定 $`A,a`$ 先令 $`L`$ 增大，再令 $`a`$ 增大，最后令 $`A`$ 增大。逆向只用 (6)。条件 (21) 是无序对密度的一致可积性，允许互信息本身无界。若一种重抽满足 (21) 且其 $`q_L\to0`$，另一种的 $`q_L`$ 也趋零，因两种方式共用 $`\gamma`$ 且 (6) 不要求 (21)。

$`\gamma\to0`$ 又等价于存在依赖 $`Y`$ 的实奇函数 $`f_Y`$ 满足

```math
|f_Y|\le1,\qquad
\mathbb E_Y[1-\mathbb E_\pi f_Y^2]+L\mathbb E_Y D(f_Y)\longrightarrow0 .
\tag{22}
```

标量到向量直接包含。反向先取 (4) 内平均费用至多 $`v`$ 的有限维近优函数，允许维数随 $`Y`$ 变化。用独立标准正态向量 $`G_0`$ 和 $`0\lt s\lt 1`$，设
$`f(w)=\max(-1,\min(1,\langle G_0,F(w)\rangle/s))`$。当 $`\|F(w)\|\ge1/2`$ 时，正态密度界给 $`\mathbb E_{G_0}(1-f^2)\le C s`$。其余区域的平均质量至多 $`4v/3`$。对任意两点 $`w,w'`$，

```math
\mathbb E_{G_0}|f(w)-f(w')|^2\le s^{-2}\|F(w)-F(w')\|^2 .
```

在每站的条件独立双样本上使用，得到 $`\mathbb E_{G_0} D(f)\le s^{-2}D(F)`$。取 $`s=v^{1/3}`$，总费用至多 $`C' v^{1/3}`$，因 $`L/N`$ 有界。可以用一列独立标准正态的同一次实现供所有 $`Y`$ 取所需前缀，再按平均选一次实现，故 (22) 不需保留随机性。

(22) 给出可跨时复用的函数，所需初始记录已从函数的自变量中消去。对这类函数，$`L`$ 量级辅助时间内的均方改变趋零，且由 (2) 也几乎能从 $`O`$ 单独读出它。$`f_Y`$ 对 $`Y`$ 的依赖尚未受物理动能控制，不能把它视为全格低能波函数。

## 7. 给定外部后的静态有限判据

### 7.1 只保留单时刻中心符号的充分条件

固定 $`Y`$，再给定当前行各站的 $`\mathrm{SO}(3)`$ 像 $`r=(\{S_i,-S_i\})_i`$。条件于这些资料，取每站一个代表 $`x_i`$。若 $`\varphi=d\pi/dw`$ 为相对乘积 Haar 的密度，则剩下的符号 $`\sigma\in\{\pm1\}^n`$ 的权重为

```math
p(\sigma)=\frac{\varphi((\sigma_i x_i)_i)}
{\sum_{\sigma'}\varphi((\sigma'_i x_i)_i)} .
```

这是全翻不变的正权，无需假设只有近邻二体项。定义 $`\Gamma_N(p)`$ 为 (4) 换成这个有限空间和它自己的单站重抽后的值。则

```math
\Gamma_N(Y)\ge \mathbb E_{r\mid Y}\Gamma_N(p).
\tag{23}
```

确实，对任意原函数 $`F`$，逐 $`r`$ 限制后保留奇性和单位球约束。第一项费用平均不变，每个单站方差多给了该站的无序对，只会平均下降。最后对 $`F`$ 取下确界。这里给的是每站正负对，远多于 (3) 的整层一个无序对。若 (23) 右侧很小，尚不能据此认为左侧小。

### 7.2 可审核的矩阵和对偶证书

对任意有限成对字母表的 $`n`$ 站正权 $`p`$，只要求 $`p`$ 在所有站同时取反下不变。记 $`J`$ 为全反置换，$`V=\operatorname{diag}(p)`$，
$`B=V\sum_i(I-K_i^p)`$，其中 $`K_i^p`$ 按固定其余标签后归一化 $`p`$ 的方式构造。$`B`$ 为对称半正定矩阵。令 $`U`$ 的列为全反奇空间的一组欧氏正交基。则

```math
\begin{aligned}
\Gamma_N(p)
 &=1-\max_X \operatorname{tr}[(V-NB)X],\\  &\hspace{7mm}X\succeq0,\quad JX=-X,\quad X_{\sigma\sigma}\le1 .
\end{aligned}
\tag{24}
```

$`X`$ 是向量值试探函数的 Gram 矩阵，$`JX=-X`$ 等价于相反两点取相反向量。相应对偶为

```math
\boxed{\quad
\Gamma_N(p)=
\max_{\theta}\sum_\sigma p(\sigma)\theta_\sigma,\qquad
\theta_\sigma\le1,\quad \theta_{-\sigma}=\theta_\sigma,\quad
U^{\mathsf T}\!\left[NB-\operatorname{diag}(p\theta)\right]U\succeq0.
\quad}
\tag{25}
```

把 (24) 的对角上界乘子写成 $`p(\sigma)(1-\theta_\sigma)`$，对全反取平均即可。限制到奇空间后，取充分小的正数乘单位阵有严格可行点，故有限维强对偶成立。任一可行 $`\theta`$ 即给下界。可以只在某些概率质量不小的区域给正值，其余处允许零或负值。要求所有 $`\theta`$ 相同会丢掉这一灵活性。[最优权的非负性](WEIGHTS.md)表明，在最优点可以再加 $`\theta\ge0`$，不改变最优值。

### 7.3 既有上界又有下界的连续方向分格

以下取 $`\varphi`$ 在整个乘积空间上的正连续版本，其存在性也可由下方的对数 Lipschitz 界推出。若仅保留单站符号过强，可把每个三球分成有限个正 Haar 质量的胞元 $`C_z`$，直径至多 $`h`$，成对满足 $`C_{-z}=-C_z`$。每胞元取代表 $`x_z`$，使 $`x_{-z}=-x_z`$。例如先取成对的有限细网再作 Voronoi 分割，零测边界按反号配对处理。记胞元 Haar 质量 $`v_z`$，构造

```math
p_h(z_1,\ldots,z_n)\ \propto\,
 \varphi(x_{z_1},\ldots,x_{z_n})\prod_i v_{z_i},\qquad
\omega=2(32/3) n h .
```

由[单边消息](../compression/README.md)式 (2)，两侧消息各有单站对数 Lipschitz 常数 $`16/3`$。可以先从常端权开始，固定其他路径用该单站比较，再正积分并取双向极限。所以 $`\log\varphi`$ 的单站常数至多 $`32/3`$。在每个乘积胞元上把密度换为代表点值，再归一，所得连续分布记为 $`\widehat\pi`$。逐站替换后，$`d\pi/d\widehat\pi`$ 在 $`[e^{-\omega},e^\omega]`$，两种单站条件核相对彼此也满足该比值界，后者直接对未归一密度作一次单站归一化即可。

对 $`N\ge1`$，有

```math
\boxed{\quad e^{-\omega}\Gamma_N(p_h)
 \le\Gamma_N(Y)\le e^\omega\Gamma_N(p_h).\quad}
\tag{26}
```

第一步，$`1-\|F(w)\|^2`$ 非负，每项条件方差积分都是非负误差 $`\int\|F-G(w_{-i})\|^2`$ 对 $`G`$ 的下确界。因此把 $`\pi`$ 换成 $`\widehat\pi`$ 时，总费用只差上述乘性因子。

第二步，在 $`\widehat\pi`$ 下，给定所有胞元标签后，胞元内部坐标彼此独立，分别按胞元内 Haar 条件律分布。把 $`F`$ 分解成给定标签的平均 $`F_0`$ 和余项 $`F_1`$。$`F_0`$ 仍奇且模至多 1。每个单站重抽保持仅依赖标签的函数空间，自伴性使 $`F_0,F_1`$ 在二次型下也正交。对 $`F_1`$ 在每项条件方差中再给定所有标签，用条件乘积律的方差张量化可得

```math
D_{\widehat\pi}(F_1)\ge
 \mathbb E_{\widehat\pi}\operatorname{Var}(F_1\mid\text{所有标签})
=\|F_1\|_{2,\widehat\pi}^2 .
```

所以余项对目标的贡献 $`N D_{\widehat\pi}(F_1)-\|F_1\|_2^2`$ 非负。只用 $`F_0`$ 取得同一下确界，而它的费用就是 (24) 的费用。由此 $`\Gamma_N(\widehat\pi)=\Gamma_N(p_h)`$。这个比较没有把原连续变量截断为有限表示。

## 8. 无序对信息也可用静态有限矩阵作上界

对两概率律 $`J,R`$ 定义

```math
\mathcal B_A(J,R)=\sup_{0\le h\le1}\{\mathbb E_J h-A\mathbb E_R h\}.
```

若 $`dJ=m\,dR`$，即为 $`\int(m-A)_+dR`$。这个定义也容许 $`J`$ 有奇异部分，对两边施加同一概率核只会减小其值。

### 8.1 先去掉观测端

固定 $`Y`$，考虑 $`[S]`$ 与 $`[W_{u_0}]`$ 的联合律和边缘乘积律。用同一个核从 $`[S]`$ 先均匀选一个方向，再按原始条件通道产生 $`O`$，恰好得到 (19) 中所需的两种分布。因为重抽对整层反号等变，给定 $`S`$ 后 $`[W_{u_0}]`$ 的分布只依赖 $`[S]`$，而 $`O`$ 与重抽随机数条件独立。于是

```math
\beta_A\le\mathbb E_Y
\mathcal B_A\big(\operatorname{Law}_Y([S],[W_{u_0}]),
              \operatorname{Law}_Y([S])^{\otimes2}\big).
\tag{27}
```

这一步可以让静态检验完全不含高斯观测。它可能损失精度。独立钟存在某些站点没更新的正概率，直接把右边改成相对熵会遇到奇异性。

### 8.2 对有限矩阵的误差界

取第 7.3 节的 $`p_h`$，在这些有限标签上按同样规则运行重抽，初态按 $`p_h`$。记 $`J_h`$ 为初末两份全反无序对标签在时间 $`u_0`$ 的联合分布，$`R_h`$ 为边缘乘积。两者由有限转移矩阵确定。写

```math
\widehat\beta_B(Y)=\sum_{z,z'}\big[J_h(z,z')-B R_h(z,z')\big]_+,
```

此处 $`z,z'`$ 已为全反轨道。令 $`m_0=n u_0`$ 对独立钟，$`m_0=2n u_0`$ 对扫描，即实际更新次数的期望。则

```math
\boxed{\quad
\beta_A\le \mathbb E_Y\widehat\beta_{A e^{-2\omega}}(Y)
 +(e^\omega-1)\sqrt{(1+m_0)/2}
 +\mathbf1_{\text{独立钟}}\, n e^{-u_0}.
\quad}
\tag{28}
```

**比较更新历史。** 从 (27) 的原始更新过程改到 $`\widehat\pi`$ 的更新过程。固定钟表或排列，它们在两边有同一分布。初始及每次单站转移的相对熵均至多 $`(e^\omega-1)^2`$，因相对熵不超过相对密度与 1 的均方差，且第 7.3 节有逐点密度比界。按条件相对熵链式法则相加，再用总变差不超过相对熵一半的平方根，得到 (28) 第二项。边缘乘积律由 $`d\pi/d\widehat\pi\ge e^{-\omega}`$ 可直接下界为新乘积律的 $`e^{-2\omega}`$ 倍，故只需把 $`A`$ 改为 $`A e^{-2\omega}`$。

**消去胞元内部连续坐标。** 在 $`\widehat\pi`$ 下每次先按其余标签抽新标签，再独立抽胞元内的 Haar 点。时间 $`u_0`$ 时若所有站点都已更新，给定初末标签与更新表，初末的胞元内部坐标彼此独立。因为所有后续更新只用标签，内部抽样不会影响标签。若有未更新站点，可以只在末态把这些站点的内部坐标换成新样本，标签不动。此举在独立钟时总变差损失至多 $`n e^{-u_0}`$，完整扫描无此项。换后从两端无序对标签独立填入胞元内坐标再取全反轨道即可恢复连续无序对。选择标签代表不影响结果，因胞元和 Haar 测度成对。反向直接读取标签，故对换后的两律，$`\mathcal B`$ 的值与有限矩阵相同。由此得 (28)。

例如取 $`h=L^{-4}`$，则 $`\omega=O(L^{-2})`$，(26) 的因子趋一，(28) 额外误差为 $`O(L^{-1/2})`$。在给定 $`Y`$ 后，若对某些固定 $`d\gt 0,B\ge1`$ 的检验满足

```math
\mathbb E_Y \Gamma_N(p_h)\ge2d,\qquad
\mathbb E_Y\widehat\beta_B(Y)\le d/4 ,
\tag{29}
```

则对大 $`L`$ 可取 $`\gamma\ge d`$、$`A=2B`$、$`\beta_A\lt d/2`$。第 6.1 节给出相应过程的 $`q_L`$ 一致正下界。这两个期望仍按真实外部计算。有限矩阵只指条件于 $`Y`$ 的标签空间，矩阵维数随整层站点数增长。没有把连续外部平均变成有限枚举，也未对 $`p_h`$ 的实际取值作数值计算。

## 9. 四维取向在长时间后仍足以辨认标签的外部

这里写 $`q_L(Y)`$ 表示只在固定 $`Y`$ 后对物理层、重抽和记录平均的符号方差。前面一直使用 $`q_L=\mathbb E_Y q_L(Y)`$。下面证明对足够大的偶数 $`L`$，存在一组正真空概率的 $`Y`$，使

```math
\boxed{\qquad q_L(Y)\le C e^{-cL}
\quad\text{对独立钟和随机正反扫描同时成立。}\qquad}
\tag{30}
```

这比[前稿第 6 节](MODES.md)的部分无序对估计强，仍然只涉及一类特殊外部。

### 9.1 单站改变很小的奇函数

先固定任意 $`Y`$。设 $`F=F_Y`$ 为取值于固定 $`\mathbb R^d`$ 的奇函数，只改一站时向量改变至多 $`B/n`$，$`B,d`$ 固定。对每个固定 $`\alpha\gt 0`$，两种辅助过程都满足

```math
q_L(Y)\le4\pi\{\|F\|\le\alpha\}+C e^{-cL},
\tag{31}
```

其中 $`C,c`$ 只依赖 $`B,d,\alpha`$ 及前面选定的观测常数。分两步证明。

**重抽不会让这种量移动很远。** 固定更新表，记按事件编号、边缘均为 $`\pi`$ 的序列为 $`S_0,\ldots,S_m`$。对一个实分量 $`f`$，更新 $`i`$ 的那一步写

```math
d_j=f(S_j)-K_i f(S_{j-1}),\qquad
\widehat d_j=f(S_{j-1})-K_i f(S_j).
```

前者是正向鞅差，后者是逆向鞅差，因每步保持 $`\pi`$ 且自伴。两者模都至多 $`B/n`$。$`K_i f`$ 只依赖没更新的坐标，故 $`d_j-\widehat d_j=f(S_j)-f(S_{j-1})`$。对两列鞅差各用有界差指数估计。扫描有 $`m=2nL`$，独立钟有 $`m\sim\operatorname{Pois}(nL)`$，超过 $`2nL`$ 的概率至多 $`e^{-c nL}`$。所以

```math
\Pr_Y\{\|F(W_L)-F(S)\|\gt \alpha/4\}\le C e^{-c n/L}.
\tag{32}
```

此步对任意不看输入的固定顺序、更新总数至多 $`2nL`$ 也成立。

**全强度观测可以高精度读出这种量。** 记 $`\widehat F=\mathbb E[F(S)\mid Y,O]`$。给定记录和物理窗两端 $`D_0`$ 后，当前各站独立。逐坐标鞅有界差使 $`F(S)`$ 偏离此时的条件均值超过 $`\alpha/8`$ 的概率至多 $`C e^{-cn}`$。还需控制两端改变造成的均值变化。由[全强度观测](../signs/ENDPOINT.md)第 2、3 节，每个站点在改变两端时的总变差至多

```math
\xi_i(O)=\min\left(1,\prod_{j=-H}^{-1}\tau_{ij}
                         +\prod_{j=0}^{H-1}\tau_{ij}\right).
```

这里 $`\tau_{ij}`$ 是该文式 (5) 的单站单位时间收缩因子，仅用入射该站的四键本段记录和 $`Y`$。给定实际物理路径 $`X,Y`$，由该文式 (6) 及段间噪声独立性，$`\mathbb E[\xi_i\mid X,Y]\le2e^{-e^{-27}H}`$。同一颜色的非相邻站点的 $`\xi_i`$ 条件独立，横向格最多需五色。对每色用有界独立变量的尾界，再对五色求并，得任意固定 $`\epsilon\gt 0`$ 下

```math
\Pr_Y\left\{n^{-1}\sum_i\xi_i\gt \epsilon\right\}\le C_\epsilon e^{-c_\epsilon n}
```

对充分大 $`L`$ 成立。具体地，条件均值总和小于 $`\epsilon n/2`$ 后，至少一色的总量须比相应的条件期望大 $`\epsilon n/10`$ 以上，按每色至多 $`n`$ 个变量估计即可。

对两个端点条件下的当前行按站耦合，$`F`$ 的均值差至多 $`(B/n)\sum_i\xi_i`$。再对端点混合得到
$`\Pr_Y\{\|F(S)-\widehat F\|\gt \alpha/4\}\le C e^{-cn}`$。在 $`[W_L]`$ 的两个代表中选 $`F`$ 值离 $`\widehat F`$ 较近者。若 $`\|F(S)\|\gt \alpha`$ 且上述两个偏移都不超过 $`\alpha/4`$，必选中真实 $`W_L`$。判错率乘 4 控制方差，得到 (31)。

### 9.2 冻结层的等时联合高斯上界

先令两侧切向历史恒等，取条件转子
$`G_{\rm sh}=-\sum_i\Delta_i/4-\sum_{ij} X_i\cdot X_j`$，基态概率记为 $`\pi_{\rm fr}`$。设 $`Q_{k,a}`$ 是 $`S_i`$ 沿二维离散 Laplacian 一组实正交归一模的坐标，$`a=1,\ldots,4`$，$`k=0`$ 表示常数模，其余模的特征值为 $`\epsilon(k)\gt 0`$。要用的是所有非常数模的联合上界

```math
\mathbb E_{\pi_{\rm fr}}
\exp\left(\sum_{k\ne0,a}h_{k,a}Q_{k,a}\right)
\le\exp\left(\frac12\sum_{k\ne0,a}
             \frac{h_{k,a}^2}{\sqrt{8\epsilon(k)}}\right).
\tag{33}
```

只控制二阶矩不能直接推出 (33)。以下将[冻结切面](../SHEET.md)第 2 节的空间反射用到时空三个方向。

取虚时间步长 $`\Delta\gt 0`$，时间方向先取偶数 $`m\ge4`$ 个周期点。以独立三球 Haar 为参考，时空键耦合在两个空间方向取 $`\Delta`$，在时间方向取 $`2/\Delta`$，记作 $`J_{xy}`$。对任意四维实位移 $`a_x`$，配分函数取作用量

```math
\tfrac12\sum_{\langle x y\rangle}J_{xy}
  |(q_x-a_x)-(q_y-a_y)|^2 .
```

配分函数在 $`a=0`$ 达到最大。先减去全局平均，极大点可达，因为有限连通图上无界的位移至少使一条差趋于无界。在极大点中选邻点位移不同的键数最少者。若仍有这种键，沿该键中垂面及对面中垂面平分环面。跨界权拆去各自平方项后，是两侧加权向量内积的指数，由张量幂展开为正定核。Cauchy–Schwarz 使原配分函数的平方至多为两种反射复制配分函数之积。两种复制必仍为极大点，但它们都消除了跨界位移差，内部不同键的计数之和恰为原内部数的两倍，故至少一边严格改进。矛盾。时间方向同样适用，因同向键的耦合同值。

设 $`D_J`$ 为相应加权 Laplacian。展开位移项并取 $`a=D_J^{-1}h`$，对总和为零的源得到指数矩上界 $`\exp(\langle h,D_J^{-1}h\rangle/2)`$。把源只放在单个时片且只取空间非零模，对模 $`k`$ 的二次型系数为

```math
\frac1m\sum_{\ell=0}^{m-1}
\frac1{\Delta\epsilon(k)+(8/\Delta)\sin^2(\pi\ell/m)}
\quad\xrightarrow{m\to\infty}\quad
\frac1{\sqrt{\Delta^2\epsilon(k)^2+8\epsilon(k)}} .
\tag{34}
```

极限由正切代换积分。接下来核对它确实通向原量子转子的基态。

### 9.3 虚时间连续极限

固定 $`L`$，写 $`V=\sum_{ij}X_i\cdot X_j`$。令 $`Q_\Delta`$ 为单球归一化核 $`\exp((2/\Delta)x\cdot y)`$，每行质量为 1。上面的时空测度在时间方向的对称转移，略去标量，为
$`T_\Delta=e^{\Delta V/2}Q_\Delta^{\otimes n}e^{\Delta V/2}`$。固定 $`\Delta`$，正连续核的最大本征值简单，其他本征值的模严格较小。由紧性及平方可和的本征值，偶数 $`m\to\infty`$ 的单片律趋于正归一最大本征函数 $`v_\Delta`$ 的平方。

这里给出 $`\Delta\downarrow0`$ 时本征函数收敛的检查。单球次数 $`l`$ 上，$`Q_\Delta`$ 的乘子为

```math
\begin{aligned}
c_l(\Delta)&=
\frac{\int_0^\pi e^{\zeta\cos\theta}\sin\theta\sin((l+1)\theta)d\theta}
{(l+1)\int_0^\pi e^{\zeta\cos\theta}\sin^2\theta\,d\theta}
=\frac{I_{l+1}(\zeta)}{I_1(\zeta)},\\ I_j(\zeta)&=\pi^{-1}\int_0^\pi e^{\zeta\cos\theta}\cos(j\theta)\,d\theta,\qquad \zeta=2/\Delta .
\end{aligned}
```

第一式来自球谐的径向平均，归一解 $`\sin((l+1)\theta)/((l+1)\sin\theta)`$ 满足径向方程 $`u''+2\cot\theta\,u'+l(l+2)u=0`$ 和 $`u(0)=1`$。第二式分部积分即得。展开 $`\exp(\zeta e^{i\theta}/2)\exp(\zeta e^{-i\theta}/2)`$ 知 $`I_j\gt 0`$，同一分部积分给 $`I_j-I_{j+2}=2(j+1)I_{j+1}/\zeta`$，故同奇偶的 $`c_l`$ 递减。每个乘子至多为 1。固定 $`l`$，归一径向平均在零附近为 $`1-l(l+2)\theta^2/6+O_l(\theta^4)`$，径向概率满足 $`\mathbb E\theta^2\sim 3/\zeta`$、$`\mathbb E\theta^4=O(\zeta^{-2})`$。后两式可令 $`s=\sqrt\zeta\,\theta`$，用 $`1-\cos\theta\ge2\theta^2/\pi^2`$ 支配后作高斯积分。故

```math
c_l(\Delta)=1-\Delta\,l(l+2)/4+o_l(\Delta).
```

所以在有限球谐乘积和上 $`(I-T_\Delta)/\Delta`$ 强收敛到 $`G_{\rm sh}`$。还需排除最大本征函数逃到高频。因为 $`\|T_\Delta-Q_\Delta^{\otimes n}\|\le C_L\Delta`$ 且后者最大本征值为 1，故
$`\langle v_\Delta,(I-Q_\Delta^{\otimes n})v_\Delta\rangle\le 2C_L\Delta`$。任一站次数至少 $`D`$ 的部分，乘子至多为 $`\max(c_D,c_{D+1})`$。据此该部分平方质量的上极限至多 $`8 C_L/[D(D+2)]`$。固定有限格先取 $`\Delta\downarrow0`$ 再取 $`D\to\infty`$，得到 $`L^2`$ 预紧性。

沿收敛子列，$`(1-\lambda_{\max}(T_\Delta))/\Delta`$ 有界，可进一步取极限。对有限球谐乘积和测试本征方程，极限向量是 $`G_{\rm sh}`$ 的非负归一本征函数。这些测试构成 Laplacian 的核域，加有界势仍是核域。正基态简单，其他本征函数与之正交，故极限只能是正基态。于是 $`v_\Delta^2`$ 在 $`L^1`$ 收敛到原基态密度。固定 $`L`$ 和源时指数测试有界，将 (34) 送到连续极限即得 (33)。

### 9.4 小磁化概率与真实邻域

记 $`M(S)=n^{-1}\sum_i S_i`$，$`Q`$ 为所有非常数模构成的向量。由 Parseval，
$`\|Q\|^2=n(1-|M|^2)`$。记 (33) 右侧协方差上界为对角阵 $`D_0`$。借用[有限格红外和](../SHEET.md)第 3 节对偶数 $`L`$ 证明的 $`n^{-1}\sum_{k\ne0}\epsilon(k)^{-1/2}\lt 19/28`$ 以及 $`\epsilon_{\min}\ge16/L^2`$，得到

```math
\operatorname{tr}D_0/n\le \rho_*=\sqrt2\,19/28\lt 1,\qquad
\|D_0\|\le L/(8\sqrt2).
```

在 (33) 中取随机源 $`\sqrt{2s}`$ 乘标准正态向量再平均，$`0\le s\lt 1/(2\|D_0\|)`$ 时

```math
\mathbb E_{\pi_{\rm fr}}e^{s\|Q\|^2}
\le\det(I-2sD_0)^{-1/2}
\le\exp\left(\frac{s\,\operatorname{tr}D_0}{1-2s\|D_0\|}\right).
```

取 $`\alpha^2=(1-\rho_*)/2`$，再取充分小的固定 $`c_0\gt 0`$，使 $`\rho_* /(1-c_0/(4\sqrt2))\lt 1-\alpha^2`$。代入 $`s=c_0/L`$ 并用指数 Markov 界，得

```math
\pi_{\rm fr}\{|M|\le\alpha\}\le e^{-c L}.
\tag{35}
```

因为 $`M`$ 奇且每站改变至多 $`2/n`$，代入 (31) 就给出冻结层的 (30)。也可把 $`M/\max(\alpha,|M|)`$ 代入 (4)，单站变化至多 $`2/(n\alpha)`$，故 $`\Gamma_N\le e^{-cL}+O(1/L)`$。

对每个固定 $`L`$，先把外部近恒等时间窗取得足够长，再把该窗中的两侧切向路径限制在足够小的一致邻域，就能把当前行条件律与 $`\pi_{\rm fr}`$ 的总变差控制到 $`e^{-cL}`$ 以下。理由与[前稿第 6.5 节](MODES.md)相同。固定格的单位时间核在两个正数间，给定任意正终端权后，归一化转移的各行都支配同一概率律的正倍数。两端影响因而一致消失。固定较长窗和两端后，连续势的差控制路径对数权的差。最后混合任意窗外消息。自由桥对这样的有限路径管赋正概率，有界磁权保留正性。对这组实际 $`Y`$ 已有 (35) 右侧的两倍上界，再用对所有 $`Y`$ 有效的 (31)，得到 (30)。此步无须比较两种外部下全部重抽历史的密度。

### 9.5 真实真空中排除固定或局部选取的取向

刚才的外部邻域要求 $`\pi_Y\{|M|\gt \alpha\}\gt 1/2`$。在真空边缘里，所选层的各条法向边端点彼此不交，各起点独立的常时间规范转动使当前行恰为乘积 Haar。故

```math
\Pr_Y\big\{\pi_Y(|M|\gt \alpha)\gt 1/2\big\}
\le2\Pr_\mu\{|M|\gt \alpha\}\le C_\alpha e^{-c_\alpha n}.
\tag{36}
```

最后用四个分量的有界独立变量尾界即可。此估计也能处理局部外场选取的取向。下面说明允许的局部信息，尤其要排除一条沿 $`x`$ 绕过全格再返回的外部补路。

令法向层为 $`x=0`$ 到 1，每个站点 $`i`$ 取横向半径 $`R`$ 的方形，纵向取坐标 $`[-R,1+R]`$，$`2R+2\lt L`$。考虑

```math
M_{\rm loc}(Y,S)=\frac1n\sum_i U_i(Y,S)\in\mathbb R^d .
```

各 $`U_i`$ 模至多 1，只用本盒内部的层外边历史及本盒的当前法向值，且对本盒法向值共同取负为奇。另准许使用在常时间顶点中心变换和整层反号下均不变的公共参数。典型例子是 $`U_i=B_i(Y)S_i`$，$`\|B_i\|\le1`$，由本盒的切向输运选择坐标。

将横向 $`d_\infty`$ 距离不超过 $`2R`$ 的点视为相邻，贪心着色至多 $`k=(4R+1)^2`$ 色。固定一色，各盒互不交。对相应盒中 $`x\le0`$ 的顶点独立随机选择是否同时施加中心 $`-1`$。在同一盒内，跨 $`0,1`$ 的边都属于所选层，其余内部边不变。故这一色的各 $`U_i`$ 独立获得均匀符号。这个操作保持真实联合律，即使不同盒的原外场强相关也成立。对一色中某个坐标的和 $`A_j`$，若该色有 $`n_j`$ 点，则 $`\mathbb E e^{t A_j}\le e^{n_j t^2/2}`$。对各色使用 Hölder，

```math
\mathbb E e^{t\sum_j A_j}
\le\prod_j(\mathbb E e^{kt A_j})^{1/k}\le e^{knt^2/2}.
```

因此对任意预设的 $`D`$ 个这种局部规则，实际可以看完整外场再从中选取，

```math
\Pr_Y\left\{\max_{\ell\le D}\pi_Y
       \big(\|M_{{\rm loc},\ell}\|\gt \alpha\big)\gt 1/2\right\}
\le4dD\exp\!\left(-\frac{n\alpha^2}{2dk}\right).
\tag{37}
```

这里先对各候选分别用真实真空概率作估计，再对条件概率用 Markov 界并取并集。对固定 $`d,\alpha`$、$`R=o(L)`$ 和 $`\log D=o(n/k)`$，这种规则无法在典型外部重现第 9.4 节的宏观磁化。跨全层的平行输运还需另作分析。

### 9.6 长路径输运也有面积级尾界

下一条结论允许每个站点沿任意长、可重叠、可反复绕行的路径输运到同一个根。选择路径时有一个重要的信息限制。取 $`x=0`$ 平面的全部切向边为 $`\mathcal B`$。记 $`\mathcal F`$ 为下列资料生成的 $`\sigma`$ 代数，

* 不属于 $`\mathcal B`$ 的所有边的完整历史，含当前行 $`S`$。
* $`\mathcal B`$ 上各边只给零时刻 $`\mathrm{SO}(3)`$ 像。

在每条 $`e\in\mathcal B`$ 上按其当前投影取可测代表，当前群元等于该代表乘 $`\sigma_e=\pm1`$。写 $`\sigma_A=\prod_{e\in A}\sigma_e`$。真实真空有

```math
\left|\mathbb E[\sigma_A\mid\mathcal F]\right|
\le e^{-c_1 |A|},\qquad
c_1=\frac1{13}\log\frac{K+1}{K-1}\gt 0 .
\tag{38}
```

对任意确定的 $`A\subset\mathcal B`$，选至少 $`|A|/13`$ 条两两不在同一磁面上的边，因每边最多与 $`4\cdot3`$ 条边同面。多给其余所有边的完整历史，但这些选中边仍只给当前投影。条件于其余完整历史，选中边的路径独立，因任一磁面至多含其中一条。与单层条件分解相同，可先固定远端，独立传播后用单边正核消去远端影响。每条当前 Haar 密度比至多 $`K`$，再给 $`\mathrm{SO}(3)`$ 像后，单个提升符号的条件均值模至多 $`(K-1)/(K+1)`$，且符号间仍独立。其余符号已知，乘起来再退回 $`\mathcal F`$ 即得 (38)。有限格上对所有 $`A`$ 同时成立，允许 $`A`$ 由 $`\mathcal F`$ 选择。还可以把 $`\mathcal B`$ 上所有边在 $`|t|\ge2`$ 的完整有向历史加入 $`\mathcal F`$。此时对所选各边给定两端和窗外资料，窗内仍为条件独立的磁倾斜桥。由[有限桥的中点转动](../reveal/DISTANT.md)式 (3) 及大圆积分，可将 (38) 中 $`K`$ 换为 $`e^{3\pi^2}`$，下面的证明不变。若给出 $`\mathcal B`$ 在整个中心窗内的完整投影历史，此证明失效。

令 $`U_i`$ 为实 Hilbert 空间中的向量，可写成

```math
U_i=\sum_{A\subset\mathcal B\,:\,\partial A=\{i\}\triangle\{r\}}
        u_{i,A}\,\sigma_A,\qquad
\sum_A\|u_{i,A}\|\le B .
\tag{39}
```

系数和共同根 $`r`$ 为 $`\mathcal F`$ 可测。$`\partial A`$ 是平面子图奇度顶点的集合，$`\triangle`$ 表对称差。$`B`$ 为固定上界。在给定 $`\mathcal F`$ 后，这是对所有中心符号作的有限 Fourier 展开，不需要实际条件符号等概率。若左平面取一条根到 $`i`$ 的路径，右平面取任意相应路径，其当前有向乘积为 $`T_i^-,T_i^+`$，则
$`U_i=T_i^- S_i(T_i^+)^{-1}`$ 满足 (39)，$`B=1`$。左路径的奇数次经过边组成 $`A`$，重复与逆向不会影响模二计数。两侧路径可用全部外部资料选择，左平面的可用资料以 (38) 中选定的版本为准。选择时若还要求它是层外给出的线性方向，则也不使用 $`S`$ 或该层路径。带符号的多条路径组合只要满足 (39) 的系数和界也适用。

设 $`M_{\rm tr}=n^{-1}\sum_i U_i`$，$`C_1=\sum_{z\in\mathbb Z^2} e^{-c_1 |z|_1}`$。对每个正整数 $`m`$，有

```math
\mathbb E[\|M_{\rm tr}\|^{2m}\mid\mathcal F]
\le(2m-1)!!\left(\frac{B^2 C_1}{n}\right)^m .
\tag{40}
```

证明时展开 $`m`$ 个内积。对任意 $`2m`$ 个站点指标 $`i_1,\ldots,i_{2m}`$ 和相应边集，合并后的符号为 $`\sigma_{A_*}`$，$`A_*=\triangle_{j=1}^{2m}A_j`$。共同根出现偶数次，故 $`\partial A_*`$ 恰为指标表中出现奇数次的站点。把 $`A_*`$ 的边拆成圈和连接奇度点的迹，重复指标先就地两两配对，便得

```math
|A_*|\ge\min_{\mathcal P}\sum_{(j,k)\in\mathcal P}
                       d_1(i_j,i_k),
```

其中 $`\mathcal P`$ 遍历 $`2m`$ 个位置的配对，$`d_1`$ 是平面周期图距离。于是 (38) 至多为所有配对的 $`\prod_{(j,k)} e^{-c_1 d_1(i_j,i_k)}`$ 之和。对同一指标表求系数绝对值和至多 $`B^{2m}`$。对固定配对再求指标和，每一对至多 $`n C_1`$，用配对数 $`(2m-1)!!`$ 和归一因子 $`n^{-2m}`$ 即得 (40)。

将 (40) 代入指数级数，$`\sum_{m\ge0}\binom{2m}m/8^m=\sqrt2`$，所以

```math
\Pr\{\|M_{\rm tr}\|\gt \alpha\mid\mathcal F\}
\le\sqrt2\exp\!\left(-\frac{\alpha^2 n}{4B^2 C_1}\right).
\tag{41}
```

式 (41) 允许系数使用 $`\mathcal F`$ 中的全部资料。要退回当前行条件律 $`\pi_Y`$，以下把每套规则限定为只依赖 $`Y,S`$，即不用该层的非零时刻历史。对预定的 $`D`$ 套这种规则，允许最后再用全部外场选一套，得到

```math
\boxed{\quad
\Pr_Y\left\{\max_{\ell\le D}\pi_Y
  \big(\|M_{{\rm tr},\ell}\|\gt \alpha\big)\gt 1/2\right\}
\le2\sqrt2\,D\exp\!\left(-\frac{\alpha^2 n}{4B^2 C_1}\right).
\quad}
\tag{42}
```

式 (42) 排除了固定树、仅按当前投影选出的树，以及 $`B`$ 有界、$`\log D=o(n)`$ 的候选族重现宏观取向。它不要求这些树的根附近路径拥塞小。常数 $`C_1`$ 很大，但与体积无关。若按左平面的有向历史自适应选路，或对中心符号作一般非线性组合，必须重新证明 (39) 的支持和系数和条件。式 (42) 没有排除 (22) 中所有可能的慢函数。

## 10. 适用边界和自检

* **检查时间尺度。** 每站一个独立钟，时长 $`L`$ 平均每站更新 $`L`$ 次。随机正反扫描 $`L`$ 轮每站更新 $`2L`$ 次。(7) 与 (8) 中没有额外的 $`n`$ 倍换算。解析延长的额外时间只用于比较，没有在原物理动能不等式中增加扫描次数。
* **检查乘积情形。** 若条件当前行恰为独立的逐站反号对称乘积律，则方差张量化给 $`\Gamma_N=1`$。一轮完整扫描就与初态独立，$`q_L=1`$。独立钟时所有站点都更新过的概率至少 $`1-n e^{-L}`$，在该事件上末态与记录独立，给判别器额外告知该事件后仍有 $`q_L\ge1-n e^{-L}`$。这只是恒等式的检查，未将 $`r=1`$ 的条件律替换成乘积律。
* **检查冻结边界。** 式 (35) 用到了时空联合指数矩。仅有平均磁化平方下界不能推出该式。式 (30) 给每个充分大的偶周期一类正概率外部，但 (36) 说明这类固定磁化方向的外部在真空中很少，不能推出真实平均 $`q_L\to0`$。
* **当前缺口。** 对原格，(29) 的第一项尚无体积一致的证书，第二项也未控制。若只以物理隙为目标，第一项和 (5) 已足以比较单通量与中性谱底。若关心共同符号本身，(15) 或 (19) 还需控制无序对信息。本文没有给出中性隙的正下界。
