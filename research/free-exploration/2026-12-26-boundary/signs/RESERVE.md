# 固定纵线奇偶以后，怎样只检验单通量读数

接续[拼接代价](STITCH.md)第 5 至 7 节。模型仍为三维均匀 $`r=1`$ 周期格、无外荷、完整表示和连续虚时间。本稿只用一个夹层，研究给定双向切向历史后的纵线重抽。

**可以把有低能偶延拓的慢模从检验里分离。** 在一部分法向层上，每条纵线各留一个条件公平的符号，用它满足纵线乘积约束。其余目标层重新成为原来的独立乘积。对目标层整层翻转，同时改变这些预留符号，就得到保持纵线乘积的对合。物理函数在该对合下的偶分量由原法向动能控制。式 (7b) 估计给定乘积后的奇偶重合。式 (14) 给出只含各目标层奇传播的下界，同步更新不损失目标层数。式 (18) 把这项检验接回物理谱底。

**逐外场的一致界依然不成立。** 对充分大的偶数 $`L`$，第 5 至 7 节从原格构造正真空概率的连续切向历史邻域。在其中，除去条件概率至多 $`Ce^{-cL}`$ 的法向伴随像，对每一种纵线乘积符号都存在同一个符合物理规范约束、对整层成对翻转不变的慢读数。夹层取满 $`L`$ 层时，连排除偶分量后的损失也至多为 $`C e^{-cL}`$。证明用一个标量方向的磁化下尾界，读数只依赖当前构型。该邻域的概率没有体积一致的正下界，本稿没有证明真实真空平均下的检验趋零或一致为正。

## 1. 先固定哪些资料

记 $`L\ge6`$，$`n=L^2`$，

```math
 G=-\tfrac14\sum_e\Delta_{S^3,e}-\sum_p\tfrac12\operatorname{Tr}U_p,
 \qquad \mu=\Omega^2dU,\qquad
 \mathcal E_I(f)=\tfrac14\int\sum_{e\in I}|\nabla_e f|^2\,d\mu .
```

$`\Omega`$ 为正归一真空。选择 $`m\le L`$ 个连续 $`x`$ 法向层组成 $`J`$，纵线用横向位置 $`i`$ 编号，层号用 $`a`$。令 $`\vartheta`$ 包含 $`J`$、全部 $`y,z`$ 切向链路的双向历史 $`Y`$、夹层外法向当前值，以及夹层内所有法向当前值的伴随像。按伴随像可测地选择代表 $`u_{a,i}`$，实际链路为 $`\sigma_{a,i}u_{a,i}`$，$`\sigma_{a,i}\in\{\pm1\}`$。先不固定纵线乘积。由[条件分层](../membrane/SIGN.md)第 2 节，

```math
 p=\mathcal L(\sigma\mid\vartheta)=\bigotimes_{a\in J}p_a,\qquad
 p_a(s)=p_a(-s)\gt 0 .
 \tag{1}
```

固定 $`d_i=\prod_{a\in J}\sigma_{a,i}`$ 后记 $`\nu_d=p(\cdot\mid d)`$。这就是前稿式 (26)。所有 $`d`$ 都有正质量。用 $`K_i^*`$ 表示 $`\nu_d`$ 下给定其他纵线后整条重抽第 $`i`$ 条纵线，写

```math
 A=\sum_i(I-K_i^*),\qquad
 \mathcal H=\{(\zeta_a)_{a\in J}\in\{\pm1\}^m:\prod_a\zeta_a=1\}.
 \tag{2}
```

$`\mathcal H`$ 按整层反号作用。物理 $`100`$ 通量函数 $`f`$ 在 (1) 上对每层分别奇，在 $`\nu_d`$ 上对 $`\mathcal H`$ 不变。给定 $`d`$ 后直接在整个 $`\mathcal H`$ 不变空间取去常数隙，会把只读取某层无向构型的偶慢模也算进去。

用 $`K_{a,i}`$ 表示 $`p_a`$ 下单站符号条件期望，$`Q_{a,i}=I-K_{a,i}`$，$`D_a=\sum_i Q_{a,i}`$。这几个算符只作用于当前符号，不改变伴随像。由[单边比较](../compression/README.md)第 2 节，给定其他边的完整历史时单边当前密度振幅比至多

```math
 K=e^{64/3},\qquad \kappa=4K/3.
```

混合后仍有同样的密度比，给定该边的伴随像后两个符号的概率比至多 $`K`$。放掉该伴随像后，平均单站条件方差至多为对应动能乘 $`\kappa`$。给定乘积后重抽整条纵线，先放掉该线乘积，再在 (1) 按层张量化也有

```math
 \mathbb E\langle f,A f\rangle_{\nu_d}
 \le\mathbb E\sum_{a\in J}\langle f,D_a f\rangle_p
 \le\kappa\mathcal E_{X_J}(f).
 \tag{3}
```

这里固定 $`J`$，$`\mathbb E`$ 对所需真实资料取平均，$`X_J`$ 表示夹层法向边。每个条件二次型内只改变该条件下的自由符号。

## 2. 用预留符号满足纵线乘积

将 $`J=T\sqcup B`$ 分成非空目标层和预留层。横向环面拆成 $`q`$ 个独立点集 $`I_1,\ldots,I_q`$，同一集合内无横向近邻。三色足够，因为两个周期分别作三色正常着色后可把色号相加取模三。以后也可把每色分细。向每个 $`I_c`$ 分配互不重叠的 $`k=\lfloor |B|/q\rfloor`$ 个预留层，$`k\ge1`$。这些层只在 $`I_c`$ 上作如下标记。

### 2.1 公平符号的条件构造

在 (1) 下先多给预留层中未选站点的完整历史。所选站点在同一层互不相邻，故在给定其余路径后条件独立。可先固定有限窗端点按磁面分解，再由固定格的单位时间正核消去远端。给定所选站点的当前伴随像后，剩余符号仍独立。全过程不看目标层符号。若一个符号条件概率为 $`p_+,p_-`$，从中拆出质量 $`2\min(p_+,p_-)`$ 的公平符号。等价地，实际值为 $`s`$ 时以概率 $`\min(p_+,p_-)/p_s\ge1/K`$ 标记，辅助随机数独立。

令 $`\mathfrak G`$ 为每条纵线至少有一个标记的事件。即使已知所有实际符号，仍有

```math
 \Pr(\mathfrak G^c\mid\vartheta,\sigma)\le
 \epsilon_B=\min(1,n e^{-k/K}).
 \tag{4}
```

先给出上述额外历史，逐纵线用 $`(1-1/K)^k`$，再去掉额外历史即可。故固定任意 $`d`$ 后仍有此界。

在 $`\mathfrak G`$ 上，每条纵线按预定顺序保留一个标记位置 $`r(i)\in B`$。令 $`Z`$ 包含预留层的额外历史、标记表以及这 $`n`$ 个位置以外的全部预留层当前符号。额外历史只涉及未选站点，未包含任何保留位置的路径。失败时可把预留层符号全部给出。**在给定 $`d`$ 之前**，成功时给定 $`Z`$，保留的符号独立公平，目标层变量 $`x`$ 独立于它们且服从 $`p_T=\bigotimes_{a\in T}p_a`$。固定 $`d`$ 后，保留的符号恰好由

```math
 \sigma_{r(i),i}=d_i
 \prod_{b\in B\setminus\{r(i)\}}\sigma_{b,i}
 \prod_{a\in T}x_{a,i}
 \tag{5}
```

恢复。每个 $`x`$ 使这 $`n`$ 个公平符号匹配的概率都是 $`2^{-n}`$，所以给定 $`Z,d`$ 后 $`x`$ 仍服从 $`p_T`$。抽样时先按联合律加标记再条件化，不能在给定 $`d`$ 后直接宣称某一符号独立公平。

### 2.2 受限空间里的奇投影

对 $`\nu_d`$ 上的函数 $`b`$，用 (5) 写成 $`b_Z(x)`$。在 $`p_T`$ 上记 $`S_a`$ 为第 $`a`$ 个目标层整层反号，$`P^-=\prod_{a\in T}(I-S_a)/2`$。通过 (5)，单个 $`S_a`$ 对应于同时翻目标层 $`a`$ 和所有保留位置，仍保持 $`d`$。若 $`b`$ 对 $`\mathcal H`$ 不变，则 $`S_aS_{a'} b_Z=b_Z`$，因为保留位置被翻两次。因此对任意 $`a\in T`$，

```math
 P^- b_Z=(b_Z-S_a b_Z)/2 .
```

定义正半定收缩 $`\mathcal J_d`$ 的二次型

```math
 J_d(b)=\langle b,\mathcal J_d b\rangle_{\nu_d}
 =\mathbb E_{Z\mid\vartheta,d}
   \mathbf1_{\mathfrak G}\|P^-b_Z\|_{p_T}^2 .
 \tag{6}
```

归一符号若只落在上述偶分量上，$`1-J_d(b)=1`$，无论它在受限更新中多慢。由于 $`P^-`$ 与常数正交，$`J_d(b)\le\operatorname{Var}_{\nu_d} b`$。

**物理函数的损失。** 对 (1) 上任何对各层分别奇的 $`f`$，

```math
 \mathbb E_{d\mid\vartheta}
   [\|f\|_{\nu_d}^2-J_d(f)]
 \le\epsilon_B\|f\|_p^2+\sum_{a\in B}\langle f,D_a f\rangle_p .
 \tag{7}
```

失败部分用 (4)。成功时记 $`R`$ 为同时翻所有保留位置的变换。由全层奇性，$`(I-P^-) f_Z`$ 拉回原符号上等于 $`(f-f\circ R)/2`$。先平均 $`d`$，回到给定 $`Z`$ 和目标层时的独立公平符号。此时 $`R`$ 保测，差的一半的平方均值至多为这些公平符号上的方差。按保留位置张量化，对每个位置放掉标记及其他额外资料，只留 $`\vartheta`$ 和其余当前符号，便得 (7)。这里用的是原符号函数可在不同 $`d`$ 上取值，单独一个受限空间中任意选择的函数未必满足 (7)。

### 2.3 原乘积空间的偶慢模能否混进来

固定 $`\vartheta`$，记 $`D_B(v)=\sum_{a\in B}\langle v,D_a v\rangle_p`$，用 $`W_d`$ 表示在 $`\nu_d`$ 上乘以 $`\Pr(\mathfrak G\mid\vartheta,\sigma)`$ 的算符。对每层分别偶的 $`u`$，成功时 $`P^-u_Z`$ 恰好是 $`(u-u\circ R)/2`$。重做 (7) 的证明，同时把失败项分开，得到

```math
 \begin{aligned}
 0\preceq\mathcal J_d\preceq W_d\preceq I,\qquad
 &I-W_d\preceq\epsilon_B I,\\  \mathbb E_{d\mid\vartheta}J_d(u)&\le D_B(u),\\  \mathbb E_{d\mid\vartheta}
 \langle f,(W_d-\mathcal J_d) f\rangle_{\nu_d}&\le D_B(f).
 \end{aligned}
 \tag{7a}
```

其中 $`f`$ 对每层分别奇。将恒等分成 $`\mathcal J_d`$、$`W_d-\mathcal J_d`$ 和 $`I-W_d`$，对三个二次型分别作 Cauchy–Schwarz，得到

```math
 \boxed{\quad
 \mathbb E_{d\mid\vartheta}|\nu_d(fu)|
 \le \|f\|_p\sqrt{D_B(u)}
     +\|u\|_p\sqrt{D_B(f)}+\epsilon_B\|f\|_p\|u\|_p .
 \quad}
 \tag{7b}
```

绝对值在平均 $`d`$ 之前，所以允许事后按 $`d`$ 调整整体正负。$`u`$ 可同时依赖所有层，估计不含偶空间维数。它要求 $`u`$ 在未固定 $`d`$ 的原乘积空间有同一个低能偶延拓。若在每个 $`d`$ 上另选不同的偶方向，延拓的 $`D_B(u)`$ 可能很大，不能再由 (7b) 判为无关。

## 3. 同步重抽如何控制独立重抽

在目标层乘积空间上置

```math
 H_i=I-\bigotimes_{a\in T}K_{a,i},\qquad
 H=\sum_i H_i,\qquad D=\sum_{a\in T}D_a .
```

给定 $`d`$ 后，再给定 $`Z`$ 只能使每一条纵线的平均条件方差下降。在成功的条件空间中，给出其他纵线等价于给出 $`x`$ 的其他纵线，由 (5) 剩下一步恰是全部目标层在第 $`i`$ 站同步重抽。所以

```math
 \langle b,A b\rangle_{\nu_d}
 \ge\mathbb E_{Z\mid\vartheta,d}\mathbf1_{\mathfrak G}
                 \langle b_Z,H b_Z\rangle_{p_T}.
 \tag{8}
```

**算符比较。** 在整个目标层乘积空间，

```math
 \boxed{\qquad H\succeq D(I+D)^{-1}.\qquad}
 \tag{9}
```

写 $`R_i=\sum_{a\in T}Q_{a,i}`$。不同层的算符对易，$`H_i`$ 是 $`R_i`$ 的支撑投影，$`H_iR_i=R_i`$。又

```math
 \sum_i R_i^2
 =D+\sum_{a\ne b}\sum_i Q_{a,i}Q_{b,i}
 \preceq D+\sum_{a\ne b}D_aD_b\preceq D+D^2 .
```

第一个不等式只补入不同层之间的正项，不要求同层不同站点的投影对易。于是

```math
 |\langle u,Dv\rangle|^2
 =\left|\sum_i\langle H_i u,R_i v\rangle\right|^2
 \le\langle u,H u\rangle\,\langle v,(D+D^2)v\rangle .
```

取 $`v=(I+D)^{-1}u`$，第二因子恰等于 $`\langle u,D(I+D)^{-1}u\rangle`$，约去即得 (9)，零值时直接成立。若所有层都在同一站点有一个必改的分量，同步只计一次，所以大能量部分的饱和有必要。

例如令 $`g_a^-`$ 为 $`D_a`$ 在整层奇空间的谱底。同步更新和 $`P^-`$ 对易，故逐个 $`d`$ 都有

```math
 \langle b,A b\rangle_{\nu_d}
 \ge\frac{\sum_{a\in T}g_a^-}{1+\sum_{a\in T}g_a^-}\ J_d(b).
 \tag{10}
```

这里没有取最差一层，也没有使用单层偶隙。下面进一步消除对单层最坏奇函数的要求。

### 3.1 从形式比较到给定时间的符号损失

固定辅助时间 $`\tau\ge2`$。对 $`x\ge0`$，

```math
 1-e^{-\tau x}\le\frac{\tau x}{1+x}.
```

令 $`y=\tau x`$，由 $`\tanh(y/2)\le y/2`$ 得 $`1-e^{-y}\le y/(1+y/2)\le\tau x/(1+x)`$。定义 $`\nu_d`$ 上的正半定收缩 $`C_d`$，

```math
 \langle b,C_d b\rangle_{\nu_d}
 =\mathbb E_{Z\mid\vartheta,d}\mathbf1_{\mathfrak G}
         \langle b_Z,(I-e^{-\tau D})b_Z\rangle_{p_T}.
```

式 (8)、(9) 给出 $`C_d\preceq\tau A`$。不能直接对不对易矩阵用指数的标量单调性。由正定矩阵求逆反序及 $`0\preceq C_d\preceq I`$，

```math
 \tfrac12 C_d\preceq C_d(I+C_d)^{-1}
 \preceq\tau A(I+\tau A)^{-1}\preceq I-e^{-\tau A}.
 \tag{11}
```

最后一步只在同一算符的谱上用 $`1+y\le e^y`$。

对每个目标层取

```math
 M_a=\frac{I-S_a}{2}e^{-\tau D_a},\qquad
 s_a=\sup_{\|v(x)\|_{\ell^2}\le1}
         \sum_r\langle v_r,M_a v_r\rangle_{p_a}.
 \tag{12}
```

$`M_a`$ 正半定，$`s_a\in[0,1]`$。这是有限矩阵的向量最优化。它舍弃整层偶传播，也限制了靠放大小概率集合得到的二范数。若只取标量符号，其最优值未必有乘法性。对 (12) 有 $`s(\bigotimes M_a)=\prod s_a`$。简证如下。令 $`B_a=\operatorname{diag}(p_a)M_a`$。原问题等于最大化 $`\operatorname{Tr}(B_aG)`$，其中 $`G\succeq0`$、$`G_{ii}\le1`$。对偶最小化 $`\sum_i w_i`$，条件为 $`\operatorname{diag}(w)\succeq B_a`$。由严格可行点 $`G=I/2`$ 得强对偶。各个对角上界取张量积仍是上界，反向把原向量解取张量积。

定义固定纵线奇偶后的检验

```math
 \Theta^-_d=
 \min_{\substack{b=\pm1\\ b\ \mathcal H\text{ 不变}}}
 \left[1-J_d(b)+
     2\langle b,(I-e^{-\tau A})b\rangle_{\nu_d}\right].
 \tag{13}
```

常数给出上界 1。第一项至少为 $`\nu_d(b)^2`$。第二项是平稳链在辅助时间 $`\tau`$ 两端符号不同概率的四倍。它们都只用给定的真空条件律。

**逐条件的下界。** 对每一份允许的 $`\vartheta`$ 和每个 $`d`$，

```math
 \boxed{\qquad
 \Theta^-_d\ \ge\ 1-\prod_{a\in T}s_a .
 \qquad}
 \tag{14}
```

事实上用 (11) 将第二项下界为 $`\langle b,C_d b\rangle`$。失败事件的损失为 1。成功事件上，$`I-e^{-\tau D}`$ 的偶分量非负，在 $`P^-`$ 的像上与 $`I-\bigotimes_a M_a`$ 相同。加上 $`I-P^-`$ 的损失后，至少得到 $`1-\langle b_Z,(\bigotimes_a M_a)b_Z\rangle`$。再用 (12) 的乘积公式，得 (14)。

若不做向量优化，可直接用有符号转移。设 $`P_a=e^{-\tau D_a}`$，则

```math
 s_a\le r_a=\tfrac12\sum_{x,y}p_a(x)
            |P_a(x,y)-P_a(x,-y)|,\qquad
 1-r_a=\sum_{x,y}p_a(x)\min(P_a(x,y),P_a(x,-y)).
 \tag{15}
```

第一式将向量内积用 1 控制，第二式利用行归一性。正负传播先在同一终点相减，再取绝对值。若某层有极慢偶变量而给定初值后末态两个整体符号已等可能，该层的 $`r_a`$ 仍为零。

## 4. 接回物理谱底

取实归一最低单通量态与真空的比值 $`f`$，$`\lambda=m_{100,L}`$，$`\delta=m_{0,L}`$。则

```math
 \|f\|_\mu=1,\qquad \mathcal E_{\rm all}(f)=\lambda,\qquad
 \mathbb E(1-|f|)^2\le 2\lambda/\delta.
```

末式用 $`|f|`$ 中性和实 Sobolev 链式法则。对各 $`d`$ 令

```math
 B_d=I-\mathcal J_d+2(I-e^{-\tau A}),\qquad 0\preceq B_d\preceq3I.
```

在 (13) 试取 $`b=\operatorname{sgn}f`$，零点统一取正。令 $`c_*=\mu(|f|)`$。先用 $`c_* f`$ 逼近 $`b`$，由 $`\|b-c_*f\|_\mu^2=1-c_*^2\le\lambda/\delta`$ 和 $`c_*\le1`$，再用三角不等式、(3)、(7) 得

```math
 \begin{aligned}
 \sqrt{\mathbb E\Theta^-_d}
 &\le\sqrt{3\lambda/\delta}
       +\sqrt{\mathbb E\langle f,B_d f\rangle_{\nu_d}}\\  &\le\sqrt{3\lambda/\delta}+
       \sqrt{\epsilon_B+\kappa\mathcal E_{X_B}(f)
                              +2\tau\kappa\mathcal E_{X_J}(f)} .
 \end{aligned}
 \tag{16}
```

只在此处平均不同的 $`d`$，没有把 (7) 当作逐 $`d`$ 的上界。

取 $`\tau=2L/m`$，这是每条纵线速率 1 的辅助时间，和原虚时间无关。将 $`J,T,B`$ 的固定层号安排沿 $`x`$ 均匀平移，横线表示再作这一平均。记

```math
 z=\overline{\mathbb E}\left[1-\prod_{a\in T}s_a\right],
 \qquad \overline{\mathbb E}\Theta^-_d
 \le \left(\sqrt{3\lambda/\delta}+\sqrt{\epsilon_B+5\kappa\lambda}\right)^2 .
 \tag{17}
```

用到 $`\overline{\mathcal E_{X_J}}=(m/L)\mathcal E_x`$ 和 $`|B|\le L`$。由 (14)

```math
 \boxed{\qquad
 \lambda\ge\frac{(\sqrt z-\sqrt{\epsilon_B})_+^2}
                    {(\sqrt{3/\delta}+\sqrt{5\kappa})^2}.
 \qquad}
 \tag{18}
```

可以把 $`z`$ 换为 $`\overline{\mathbb E}\Theta^-_d`$。若固定当前资料还要对多份 $`Y`$ 共用同一张符号表，可如[前稿](STITCH.md)式 (35)，先按该当前资料下的真实历史后验平均 (13) 的二次型，再取最小值。下界仍成立，(16) 的同一物理试探也仍适用。

例如取 $`|T|`$ 与 $`|B|`$ 各占固定比例，$`m`$ 至少为足够大常数乘 $`\log L`$，令 $`\epsilon_B\to0`$。如果均匀选一个目标层，$`1-s_a\ge c/|T|`$ 的真空概率至少 $`p\gt 0`$，则 $`z\ge p(1-e^{-c})`$。确实，合格比例为 $`x`$ 时损失至少 $`1-e^{-cx}\ge x(1-e^{-c})`$。可用 (15) 的 $`1-r_a`$ 作更强的充分条件。这里不要求不同层的外场独立。

式 (14) 的用途是控制固定 $`d`$ 后的受限更新。若只要 (18) 中单层乘积这一个充分条件，也可以在未给出 $`d`$ 的乘积律上直接试探物理符号。受限版本另外给出 (7b) 和共同当前符号检验。

### 4.1 把标记失败的概率从损失里扣除

记 $`w_d=\Pr(\mathfrak G\mid\vartheta,d)`$。定义

```math
 \widehat\Theta_d=\Theta^-_d-(1-w_d).
```

这等于在 (13) 中用 $`w_d-J_d(b)`$ 取代 $`1-J_d(b)`$。对符号表该项就是 $`W_d-\mathcal J_d`$ 的二次型。保留 (14) 证明中的成功概率，并在 (16) 使用 (7a)，有

```math
 w_d\left(1-\prod_{a\in T}s_a\right)\le\widehat\Theta_d,\qquad
 \overline{\mathbb E}\widehat\Theta_d
 \le\left(\sqrt{3\lambda/\delta}+\sqrt{5\kappa\lambda}\right)^2 .
 \tag{18a}
```

故可把 (18) 分子换成 $`\overline{\mathbb E}\widehat\Theta_d`$ 或 $`(1-\epsilon_B)z`$，避免加性扣减。这里没有把标记失败的样本删掉再改变原链的平稳律。

## 5. 一个方向被选定时的磁化下尾界

本节只计算一个将由真实条件核逼近的极限。取偶数 $`L`$，单位四元数 $`S_i=(x_i,\boldsymbol v_i)\in S^3`$，令

```math
 G_{\rm ax}=-\tfrac14\sum_i\Delta_i-\sum_{\langle ij\rangle}x_i x_j,
 \qquad M=n^{-1}\sum_i x_i .
```

以 $`\pi_{\rm ax}`$ 记正基态平方。要证存在绝对 $`\alpha,c,C\gt 0`$ 使

```math
 \pi_{\rm ax}(|M|\le 2\alpha)\le C e^{-cL}.
 \tag{19}
```

四分量转子的磁化向量模长下界不能直接代入 (19)，因为一个固定分量仍可能接近零。这里分别估计 $`n^{-1}\sum_i x_i^2`$ 和非常数模。

### 5.1 实分量平方的下尾

先离散虚时间，步长 $`\Delta`$。每个时间键权为 $`\exp(J_t S\cdot S')`$，$`J_t=2/\Delta`$，空间键权为 $`\exp(\Delta x_i x_j)`$。本小节取开时间链、自由两端，观察中片。先去掉空间权，写

```math
 S=(\epsilon r,\sqrt{1-r^2}\,\omega),\quad
 0\le r\le1,\quad\epsilon=\pm1,\quad\omega\in S^2 .
```

开链可从端点依次积分 $`\omega`$。给定幅度，实分量符号在时间上形成无场 Ising 链。积分这些符号后，自由幅度转移对单站 Haar 的幅度边缘有核，略去与幅度无关的常数为

```math
 K_\Delta(r,r')=\cosh(J_t rr')
 \frac{\sinh(J_t\sqrt{1-r^2}\sqrt{1-r'^2})}
 {J_t\sqrt{1-r^2}\sqrt{1-r'^2}} .
```

它的行归一化常数与 $`r`$ 无关，由原球面转移的旋转不变性得到。两个因子都有非负系数幂级数。核 $`\sum_{k\ge0}a_k u^k v^k`$ 在非负变量上所有有序二阶子式非负，展开子式后按 $`k\lt l`$ 配对即见。两变量同时递减替换也保持子式符号。正核相乘保持交叉乘积不等式，所以 $`K_\Delta`$ 有此性质。故起点 $`r`$ 越大，下一步的密度比按 $`r'`$ 单调增加，转移按随机序增大。反向链因可逆也相同。

把空间权乘回，先在给定全幅度路径下对自由符号链取期望。所得权重随每个 $`r`$ 非减。具体地，展开时空所有符号键为 $`\cosh u(1+\epsilon\epsilon'\tanh u)`$。分母只有时间键且时间图是森林，符号和只留下空边集。时间键的 $`\cosh`$ 因子消去，分子余下空间键的 $`\cosh`$ 乘所有偶度子图的 $`\tanh`$ 乘积之和，每一项都非负且递增。虚部方向积分在分子分母中相同。

给定中片幅度，用同一组分位数向两端耦合自由幅度链，所以上述权重的条件均值仍随中片各幅度非减。自由中片为独立 Haar 的幅度边缘。乘积律下两个递增函数协方差非负，由一维两份独立样本作差再逐坐标条件化即可证明。因此加空间权后，中片幅度对逐坐标递增测试支配独立 Haar。Haar 下 $`\mathbb E x_i^2=1/4`$，由独立有界变量下尾界，对任何固定 $`\xi\gt 0`$ 有

```math
 \Pr\left(n^{-1}\sum_i x_i^2\le\tfrac14-\xi\right)
 \le e^{-2\xi^2 n}.
 \tag{20}
```

开链在这里用来消去符号展开的分母。下一小节的时间反射则要用周期链。

### 5.2 非常数模的联合上界

时间改为偶周期。令 $`Q_k`$ 为一张时间片上 $`x_i`$ 的二维实正交 Fourier 坐标，$`\varepsilon(k)`$ 是空间正 Laplacian 的特征值。对非常数模，

```math
 \mathbb E_{\pi_{\rm ax}}\exp\!\left(\sum_{k\ne0}h_k Q_k\right)
 \le\exp\!\left(\tfrac12\sum_{k\ne0}\frac{h_k^2}{\sqrt{8\varepsilon(k)}}\right).
 \tag{21}
```

这里需核对标量势下的位移。对实位移 $`a`$，空间作用量取

```math
 \frac{\Delta}{2}\sum_{\langle ij\rangle,t}
 [(x_{it}-a_{it})-(x_{jt}-a_{jt})]^2
 -2\Delta\sum_{i,t}x_{it}^2 .
```

第二项不随位移改变，$`a=0`$ 时恰给所需空间权。时间作用量取 $`\Delta^{-1}\sum_{i,t}|(S_{it}-a_{it}e_0)-(S_{i,t+1}-a_{i,t+1}e_0)|^2`$，$`e_0`$ 为实轴。沿任意坐标作穿键的中垂面反射，跨界平方拆开后留下正系数内积指数，是正定核，额外单点因子可分别归入两侧。配分函数在零位移达最大。确实，减去全局平均后最大值可达，选邻点位移不同的键数最少的最大点。沿任一不等键及其对面平分环面，Cauchy–Schwarz 使两种反射复制仍达最大，却至少有一种复制严格减少不等键数，矛盾。

令 $`\mathcal L`$ 是空间键重 $`\Delta`$、时间键重 $`2/\Delta`$ 的时空加权 Laplacian。展开位移项，配分函数比值为
$`\mathbb E\exp(\langle x,\mathcal L a\rangle-\langle a,\mathcal L a\rangle/2)\le1`$。对总和为零的源 $`h`$ 取 $`a=\mathcal L^{-1}h`$，得到高斯上界。源只放在中片时，每个非常数空间模的二次型系数在时间周期 $`N\to\infty`$ 后为

```math
 \lim_{N\to\infty}\frac1N\sum_{\ell=0}^{N-1}
 \frac1{\Delta\varepsilon(k)+(8/\Delta)\sin^2(\pi\ell/N)}
 =\frac1{\sqrt{\Delta^2\varepsilon(k)^2+8\varepsilon(k)}} .
```

极限积分可用正切代换。固定 $`L`$，开链中片与周期链中片在两端送远后都趋向同一个正转移主本征函数的平方。该转移为
$`e^{\Delta V/2}Q_\Delta^{\otimes n}e^{\Delta V/2}`$，其中 $`V=\sum_{\langle ij\rangle}x_i x_j`$，$`Q_\Delta`$ 为归一化单球时间键核。自由端向量严格正，与主本征函数重合非零。

再令 $`\Delta\downarrow0`$。这里用[长时标签](LONG.md)第 9.3 节的单球乘子证明。次数 $`l`$ 的乘子为 $`1-\Delta l(l+2)/4+o_l(\Delta)`$，同奇偶次数递减。换成当前 $`V`$ 后仍有 $`\|T_\Delta-Q_\Delta^{\otimes n}\|\le C_L\Delta`$，其中 $`T_\Delta`$ 为上述转移。故主本征函数在任一站次数至少 $`D`$ 的部分，其平方范数上极限至多 $`8C_L/[D(D+2)]`$。有限格上得到预紧性，有限球谐测试给极限方程 $`G_{\rm ax}`$，正基态简单遂得密度的 $`L^1`$ 收敛。故 (20) 同样适用于 $`\pi_{\rm ax}`$，并得到 (21)。

### 5.3 两个界之间有严格余量

由[有限格红外和](../SHEET.md)第 3 节，在偶周期上，(21) 的协方差上界矩阵 $`C_0`$ 满足

```math
 n^{-1}\operatorname{tr} C_0
 \lt \rho=\frac{19}{28\sqrt8}\lt \frac14,\qquad
 \|C_0\|\le L/(8\sqrt2).
```

第二个严格不等式等价于 $`19^2\lt 392`$。取 $`\xi=(1/4-\rho)/3`$。在 (21) 用独立标准正态源乘 $`\sqrt{2s}`$ 再平均，

```math
 \mathbb E_{\pi_{\rm ax}}\exp(s\sum_{k\ne0}Q_k^2)
 \le \det(I-2s C_0)^{-1/2}
 \le \exp\left(\frac{s\operatorname{tr}C_0}{1-2s\|C_0\|}\right).
```

取 $`s=c_0/L`$，使 $`\rho/(1-c_0/(4\sqrt2))\lt \rho+\xi`$。非常数模平方和超过 $`n(\rho+\xi)`$ 的概率至多 $`e^{-cL}`$。由 (20) 和 Parseval，除去两件坏事后

```math
 M^2=n^{-1}\left(\sum_i x_i^2-\sum_{k\ne0} Q_k^2\right)
 \ge\tfrac14-\xi-(\rho+\xi)=\xi .
```

取 $`2\alpha\lt \sqrt{\xi}`$ 即证 (19)。

## 6. 在原格上实现这样的条件层

### 6.1 快速切向转动与有限窗逼近

在所有 $`x`$ 平面、所有正向切向边上同时取同一个四元数 $`g(t)`$。一张触层面的半迹为

```math
 \operatorname{Re}(S_i g S_j^{-1}g^{-1})
 = x_i x_j+\boldsymbol v_i\cdot\operatorname{Ad}(g)\boldsymbol v_j .
```

让 $`g`$ 在 $`1,\mathbf i,\mathbf j,\mathbf k`$ 四个单位四元数上依次停留相同时间。它们的三维伴随矩阵之和为零，故快周期平均保留 $`x_i x_j`$。所有 $`yz`$ 面只依赖切向资料，不参与法向条件律。下面只用连续的外场。

先固定 $`L`$。给定任意误差 $`\eta\gt 0`$，依下列次序选择有限窗和历史。

1. 取窗 $`[-H,H]`$ 足够长，使 $`G_{\rm ax}`$ 对任意双端点的加权桥中片与 $`\pi_{\rm ax}`$ 的总变差小于 $`\eta/3`$。这是固定格上正连续单位时间核对端点的遗忘。
2. 在此固定窗内缩短上述周期，令平滑过渡所占的总时间趋零。还允许在零点附近长度趋零的一小段改成任意指定的切向当前构型，并连续接回。对每条连续法向路径，磁势时间积分趋向标量势的积分。在法向路径的任一紧集上，由一致等度连续性该收敛一致。
3. 固定 $`H,L`$ 时，自由桥对全部端点一致紧。到中片为止，它相对自由运动的密度由半窗热核上界与全窗热核下界之比控制，后半窗用时间反向。自由运动从不同初值出发可由同一过程左乘得到。磁倾斜在固定窗上下有界。因此第二步给出对所有端点一致的加权桥收敛，选足够快但有限的周期，使中片总变差误差小于 $`\eta/3`$。再限制切向历史到该连续路径的足够小一致邻域，势的变化使总变差再增加至多 $`\eta/3`$。

对任意窗外历史，真实条件中片是上述桥的端点混合。因此存在同一组真实外场，对所有法向层都有

```math
 \|\pi_a^Y-\pi_{\rm ax}\|_{\rm TV}\le\eta .
 \tag{22}
```

这里 $`\pi_a^Y`$ 是给定切向历史后尚未读伴随像的法向当前律。有限窗内自由运动对任意连续路径的一致邻域给正质量，真空端权和有界磁倾斜保持正性。这使所构造的切向历史集合有正真空概率。该论证只用原模型中的外场取值，未要求实际切向运动服从快速周期动力学。

### 6.2 只用当前构型构造物理读数

若直接在任意坐标架上取 $`x_i`$，它会随两个端面的规范转动改变。下面用格上原有的两个基本方格确定坐标轴，避免给读数额外的历史信息。

所有切向平面使用相同的根和生成树。取共根但没有公共边、除根外没有公共点的两个基本方格，每个去掉一条边后把剩下的路径纳入树。树可从这一无环子图延伸。在第 $`\ell`$ 面记从根到站点 $`i`$ 的树上输运为 $`U_{\ell i}`$，两条以根为起点的有向方格回路为 $`C_{\ell,1},C_{\ell,2}`$。对两虚部按次序正交归一，用叉积补第三轴。记将标准标架送到该标架的旋转的任一 $`\mathrm{SU}(2)`$ 提升为 $`F_\ell`$。退化集合为 Haar 零集。定义

```math
 M_a^F=\frac1n\sum_i
 \operatorname{Re}\!\left(
 F_{a-1}^{-1}U_{a-1,i}\,S_{a,i}\,U_{a,i}^{-1}F_a
 \right),\qquad
 b_{\rm ph}=\prod_{a=1}^L \operatorname{sgn}M_a^F .
 \tag{23}
```

这里 $`S_{a,i}=\sigma_{a,i}u_{a,i}`$，全局层号 $`a`$ 从平面 $`a-1`$ 指向 $`a`$，按周期识别平面。根处规范转动 $`h_\ell`$ 使 $`F_\ell`$ 变为 $`\epsilon_\ell h_\ell F_\ell`$，其中 $`\epsilon_\ell=\pm1`$。树上其余规范因子在乘积中消去，故 $`M_a^F`$ 只获得 $`\epsilon_{a-1}\epsilon_a`$。绕周期相乘后它们全部抵消。翻转一张法向层使 (23) 变负。翻转 $`y`$ 或 $`z`$ 中心缝不改变两个可缩方格，对相同树路径在相邻平面引入相同符号，故 (23) 不变。由此它是物理 $`100`$ 符号，在夹层内固定外部后对 $`\mathcal H`$ 不变。零磁化集合也为零测，可在例外轨道上用直绕行线半迹符号补足。有限格下所有中心变号构型的零集可一并丢掉。这里只作有界符号检验。

在上节第二步指定零时刻所有树边为 1，两个方格回路依次为 $`\mathbf i,\mathbf j`$，其余非树边取 1。可在该构型附近选 $`F_\ell`$ 接近 1。对于固定 $`L`$，再缩小历史邻域，使 $`|M_a^F-M|\le\alpha`$ 对所有法向构型逐层成立，其中 $`M`$ 用该层原始四元数实部计算。取 (22) 的 $`\eta\le e^{-cL}`$，由 (19) 得

```math
 \pi_a^Y\{|M_a^F|\le\alpha\}\le C e^{-cL}
 \quad\text{对全部 }a.
 \tag{24}
```

这些上界可由调整固定正常数同时使用。切向历史邻域可以非常小。事实上零时刻除两条指定非树边所触及的少数面外，每个 $`yz`$ 面都可要求距单位元小于任给常数。选取至少 $`c_1L^3`$ 个边互不交的这类面。固定其他所有当前值，仅留每个面上一条边，逐面用单边密度界，距单位元小球的 Haar 体积取到小于 $`1/(2K)`$ 后，各次条件概率至多 $`1/2`$。逐次放掉其余资料，得这类邻域连同其规范像的真空概率至多 $`2^{-c_1L^3}`$。

## 7. 纵线乘积不能消除这个反例

### 7.1 先给伴随像，再同时控制全部 $`d`$

固定第 6 节的 $`Y`$。由 (24)，对各层的伴随像取条件期望并用 Markov 不等式，再对至多 $`L`$ 层求并，除去条件概率至多 $`C e^{-c'L}`$ 的伴随像后有

```math
 p_a\{|M_a^F|\le\alpha\}\le C e^{-c'L}
 \quad(a\in J).
 \tag{25}
```

这里和下文可减小指数常数以吸收多项式。固定任何一组满足 (25) 的伴随像。还要防止选定的纵线乘积把小概率事件大幅放大。

令 $`\omega=(K-1)/(K+1)\lt 1`$。在任意 $`r`$ 层的乘积律中，给出除第 $`i`$ 条纵线之外的全部符号，剩余 $`r`$ 个符号条件独立，每个偏置的模至多 $`\omega`$。故该纵线乘积的两个概率都在 $`(1\pm\omega^r)/2`$ 给出的区间内。只给出前面若干纵线的乘积，仍是同一区间内的混合。依次揭示各列，记 $`p^{(r)}`$ 为这 $`r`$ 层的纵线乘积律，则

```math
 2^{-n}(1-\omega^r)^n
 \le p^{(r)}(d)\le 2^{-n}(1+\omega^r)^n .
 \tag{26}
```

不要求各层同分布。回到 $`m`$ 层，对任意 $`d`$，第 $`a`$ 层在 $`\nu_d`$ 下相对 $`p_a`$ 的密度为其余层取指定剩余乘积的概率除以 $`p^{(m)}(d)`$，故至多

```math
 \left(\frac{1+\omega^{m-1}}{1-\omega^m}\right)^n\le 2
 \tag{27}
```

只要 $`m\ge C_0\log L`$，$`C_0`$ 足够大且 $`L`$ 充分大。因此 $`\nu_d`$ 下任一夹层磁化落入 $`[-\alpha,\alpha]`$ 的并事件概率至多 $`C e^{-c'L}`$，对所有 $`d`$ 同时成立。这里没有对 $`2^n`$ 个乘积逐个使用概率并集界。

### 7.2 平衡、奇性与持久性

在第 2 节取 $`|B|=\lfloor m/2\rfloor`$，将每色再细分，使每个 $`I_c`$ 至多含 $`\alpha n/4`$ 个站点。充分大格上 $`q`$ 可取与 $`L`$ 无关的常数。每个预留层至多承担这么多保留位置。固定夹层外法向当前值，令 $`b`$ 为 (23) 在该条件下的限制。

成功时作第 2.2 节的对合。目标层整层反号使该层磁化反号。每个预留层的磁化变化至多 $`2|I_c|/n\le\alpha/2`$，在所有夹层磁化的模都超过 $`\alpha`$ 时，各预留层的磁化符号保持不变。因此 $`(I-P^-)b_Z=0`$ 在这些输入上逐点成立。由 (4)、(25) 至 (27)，

```math
 \nu_d(b)^2\le 1-J_d(b)\le \epsilon_B+C e^{-c'L}.
 \tag{28}
```

这控制的是带有受限奇读数的真实符号，不能归因于某个固定层的偶慢模。

每次整条纵线更新只在每层改一个站点，磁化变化至多 $`2/n`$。充分大 $`L`$ 时，只有更新前某层落入上述小磁化事件，(23) 才可能改变。因此

```math
 \langle b,A b\rangle_{\nu_d}\le 2n\, C e^{-c'L},
 \qquad
 2\langle b,(I-e^{-\tau A})b\rangle_{\nu_d}
 \le4\tau n\, C e^{-c'L}.
```

取 $`\tau=2L/m`$ 后，得到

```math
 \boxed{\quad
 \Theta^-_d\le C\left(L^2 e^{-c_2m}+e^{-c_3L}\right)
 \quad\text{同时对全部 }d .
 \quad}
 \tag{29}
```

特别取 $`m=L`$ 为指数小。对 (18a) 的版本，成功事件上只有小磁化才造成损失，所以在 $`C_0\log L\le m\le L`$ 全范围都有 $`\widehat\Theta_d\le C e^{-c_3L}`$。可取 $`C_0`$ 足够大使 $`w_d\ge1/2`$，这一小值不来自成功概率趋零。若保留前稿 (30) 中的均值平方和一次传播损失，同一符号也给出 (29) 的上界。由 (25)，每个 $`p_a`$ 自己也有近乎冻结的奇符号，故 (14) 的右侧在这些外场下同样小。

### 7.3 边界检查

* 对独立公平符号，$`D_a`$ 对非空 Walsh 字符的本征值为其次数。整层奇空间的首值为 1，单站符号达到 $`s_a=e^{-\tau}`$，故 (14) 给出 $`1-e^{-\tau |T|}`$。这个检验没有把常数或偶变量误算成慢奇方向。
* 当 $`d`$ 固定时，单独翻目标层并不保测。式 (5) 恢复预留符号后才得到对合。式 (7) 与 (16) 在物理函数上先平均 $`d`$，式 (14) 与 (29) 则是逐 $`d`$ 的结论。
* (29) 使用双向切向历史下的 $`\nu_d`$。即使 (23) 只看当前值，给定当前资料再混合所有可能历史时也未必保留 (24)。它不能否定单时刻 $`\Omega^2`$ 权重或前稿 (35) 的共同符号检验。将 (23) 局限在这些特殊外场上还要支付切向梯度，符号本身也没有被当作有限动能试探态。

在[任意有限切片上](CYLINDER.md)还可保持这里的反例机制，并估计该族在给定完整当前行后的概率。这里的下界避开了整层偶慢模，反例表明余下的奇方向确有可能在原模型的真实条件律中长久保持。要从这里证明体积一致的单通量比较，还缺典型真空下 (13) 或 (14) 的正缺口，或对不同历史共用同一符号的额外定量代价。
