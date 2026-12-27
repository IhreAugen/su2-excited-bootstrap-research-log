# 许多弱读数可以辨认整层符号

[长时二元判据](LONG.md) · [有限数值核对](amplify.py) · [输出](amplify.txt)

## 1. 哪个逆推会失败

如果在每站平均重抽 $`L`$ 次后仍能辨认共同符号，能否推出必有一个接近 $`\pm1`$、重抽能量为 $`o(1/L)`$ 的奇函数？只用正光滑单站密度、有界单站条件密度比、线性高斯观测和观测后的精确乘积结构，答案是否定的。

下面构造一列 $`n=L^2`$ 个三球变量的分块例子。各块为固定强度的标量平均场耦合，各块之间独立。观测后各站独立，故[长时比较](LONG.md)式 (2) 可取 $`\eta=0`$。两种重抽分别为每站速率 1 的独立钟，和每轮重新均匀选排列的正反扫描。沿这列尺寸，

```math
\boxed{\quad
 L\,\operatorname{gap}(\mathscr L)\longrightarrow\infty,\qquad
 \Gamma_{\lfloor L/2\rfloor}=1,\qquad
 q_L\le C\exp[-c L^{7/4}/\log L] .\quad}
\tag{1}
```

$`\mathscr L`$ 是单站重抽正生成元，$`\Gamma_N`$ 是带模长限制的静态奇函数费用，$`q_L`$ 是给定初始记录和末态无序对后整层符号的平均条件方差。定义与[长时判据](LONG.md)相同。此例的耦合几何和观测均有别于原三维格。它检验从判别能力推出慢函数所需的信息条件。

## 2. 固定耦合的一个块

每块有 $`b`$ 个三球 $`S_i`$，写 $`x_i`$ 为其第一实坐标，$`X=\sum_i x_i`$。用概率 Haar，取

```math
 d\pi_b=Z_b^{-1} e^{5X^2/(2b)}\prod_i dS_i,
 \qquad Y=\sqrt{5/b}\,X+G,\quad G\sim N(0,1).
\tag{2}
```

这里 $`Y`$ 仅为本例的一维记录。给定 $`Y=y`$ 后，二次项完全抵消，后验是各站密度正比于 $`e^{\sqrt{5/b}\,y x_i}`$ 的乘积。给定其余站点时，原单站对数密度为 $`5(X_{-i}+x_i)^2/(2b)`$ 加常数，故振幅差至多 10，球上 Hessian 下界为 $`-5`$ 倍度量。特别地，没有随尺寸变坏的单站正性问题。

令 $`D_b(f)`$ 为各站条件方差平均后求和，$`g_b`$ 是它与方差之比的下确界。每个固定 $`b`$ 有 $`g_b\gt0`$，由密度与乘积 Haar 的双侧比较和条件方差的最小二乘表示可得。令 $`M(t)=\int e^{t x}dS`$。由 $`\int x^2dS=1/4`$、对称性和配方，

```math
 Z_b\ge e^{-b/40}M(1/2)^b\ge
 e^{-b/40}(33/32)^b\ge e^{b/200}.
```

最后用 $`\log(1+u)\ge u-u^2/2`$。取 $`\operatorname{sgn}X`$ 为试探，改变一站只有在 $`|X|\le2`$ 时才可能翻号。由每项条件方差至多 1 且当 $`|X_{-i}|\gt1`$ 时为零，

```math
 0\lt g_b\le b\,e^{10/b-b/200}.
\tag{3}
```

## 3. 低能量时几乎只剩记录的正负

记 $`\sigma=\operatorname{sgn}Y`$。证明存在绝对常数 $`C`$，使
$`\mathbb E\operatorname{Var}(f(S)\mid \sigma)\le C b D_b(f)`$。先由后验乘积和放掉额外条件，

```math
 \mathbb E\operatorname{Var}(f\mid Y)\le D_b(f),\qquad
 |m'(y)|^2\le5\,\operatorname{Var}(f\mid Y=y),\qquad
 m(y)=\mathbb E[f\mid Y=y].
\tag{4}
```

后式用 $`m'(y)=\sqrt{5/b}\operatorname{Cov}(f,X\mid y)`$ 和条件独立性。先取有界函数，再按平方平均逼近。

记录密度 $`p(y)`$ 正比于 $`e^{-y^2/2}M(\sqrt{5/b}\,y)^b`$。它在正半轴单峰。确实，三球角积分或偶矩递推给

```math
 M(t)=\sum_{j\ge0}\frac{(t^2/4)^j}{j!(j+1)!},\qquad
 \frac{M'(t)}{t M(t)}
 =\frac12\sum_{j\ge0}\frac{w_j(t)}{j+2},
```

其中 $`w_j`$ 为前式各项除以和。随 $`t\gt0`$ 增加，权重按单调似然比移向大的 $`j`$，所以 $`(\log p)'(y)/y=-1+5 M'(t)/(t M(t))`$ 递减，$`t=\sqrt{5/b}\,y`$。又 $`(\log p)'(y)\le-y+\sqrt{5b}`$。记峰位为 $`a`$，取 $`R=\sqrt{5b}+1`$。

以下积分均用原密度，无需另作半轴归一化。在 $`[0,R]`$ 连接 $`y`$ 和 $`a`$，区间内密度至少为 $`p(y)`$，故
$`\int_0^R|m-m(a)|^2p\le R^2\int_0^R|m'|^2p`$。在 $`[R,\infty)`$ 有 $`p\le-p'`$，分部积分和 Cauchy–Schwarz 给

```math
 \int_R^\infty |m-m(R)|^2p
 \le4\int_R^\infty |m'|^2p .
```

此外 $`\int_R^\infty p\le p(R)`$，且 $`p(R)|m(R)-m(a)|^2\le R\int_a^R|m'|^2p`$。合并并在负半轴反射，得到 $`\mathbb E\operatorname{Var}(m(Y)\mid\sigma)\le C b\int |m'|^2p`$。与 (4) 合起来即得所需估计。

取中心化、单位范数、$`D_b(f)\le g_b+g_b^2`$ 的近优实函数。因为 $`\sigma`$ 两值等概率，$`\mathbb E[f\mid\sigma]`$ 是其标量倍数。按需要更改 $`f`$ 的符号，使该倍数非负。由刚证的条件方差界，

```math
 \mathbb E|f(S)-\sigma|^2\le C b g_b,\qquad
 z(S)=\mathbb E[\sigma\mid S],\quad
 \|z-f\|_2\le C\sqrt{b g_b}.
\tag{5}
```

$`z`$ 是奇函数且 $`|z|\le1`$。这一步避免假定极小值达到或最低本征函数有固定形状。

## 4. 让许多独立块共同投票

对每个充分大的 $`b`$ 取

```math
 L=\left\lceil\frac{\log(1/g_b)}{32g_b}\right\rceil,
 \qquad B=\lfloor L^2/b\rfloor .
```

这是定义反例序列的解析选法。由 (3)，$`L\to\infty`$、$`b=O(\log L)`$、$`Lg_b\to\infty`$，且 $`Lg_b\le(\log L)/32+g_b`$。用 $`B`$ 份独立块，余下站点为独立 Haar，不必给余下站点信息。按块张量化，整层单站重抽隙恰为 $`g_b`$。因此对奇向量函数 $`F`$ 有 $`D(F)\ge g_b\|F\|_2^2`$，当 $`N g_b\ge1`$ 时静态费用最小为 1，由零函数取到。这里的静态费用指[长时判据第 2 节](LONG.md)。

记 $`P_L`$ 为一块内的重抽转移。独立钟按块独立。随机排列也按块给独立均匀的内部排列，可以给每站独立连续排序数验证。反扫只把每块内部次序反转，故不同块的重抽历史在忽略穿插顺序后独立。由谱 Jensen 和[扫描能量上界](LONG.md)式 (7)，

```math
 \langle f,P_L f\rangle\ge
 \begin{cases}
 e^{-L D_b(f)},&\text{独立钟},\\  (1-4D_b(f))^L,&\text{随机正反扫描}.
 \end{cases}
```

下式用于充分大的 $`b`$。两者均至少为 $`c L^{-1/8}`$，因为 $`L g_b^2\to0`$。由 (5) 和收缩性，替换成 $`z`$ 的代价至多 $`C\sqrt{b g_b}=O((\log L)/\sqrt L)`$。因此

```math
 \mathbb E[\sigma z(W_L)]=\langle z,P_L z\rangle\ge c' L^{-1/8}.
\tag{6}
```

给定整层无序对，在两个代表中选使 $`\sum_{j=1}^B\sigma_j z(W_{L,j})`$ 为正的那一个，平局任选。两代表分数相反。真实代表的各项独立、模至多 1，且有 (6) 的正均值。由有界独立变量的指数尾界，判错率至多 $`e^{-c B L^{-1/4}}`$。后验方差至多最佳判错率的四倍，证得 (1)。

每块的有向记录与末态联合律，相对乘积的总变差至少为 (6) 右侧的一半。用相对熵不小于两倍总变差平方，加总后把末态改成整层无序对最多损失 $`\log 2`$，所以本例甚至在终点也有

```math
 I_L^{\rm ev}\ge c B L^{-1/4}-\log 2 .
```

许多微弱读数足以合成可靠的共同符号。这解释了[长时判据式 (19)](LONG.md)为何还要限制无序对的信息。如果目标仅为比较物理能量，直接使用静态量的式 (5a) 无需这项信息。
