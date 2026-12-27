# 静态慢奇函数拼成物理态的切向代价

接续[长时标签](LONG.md)。在原三维均匀 $`r=1`$ 模型下，考虑假想序列 $`\lambda\to0`$ 且 $`\lambda/\delta\to0`$，其中 $`\lambda`$ 是单通量隙，$`\delta`$ 是中性去真空隙。各层的慢奇函数要拼成这样的物理态，必须同时满足两项条件。

* **切向桥变化时，各层的慢空间要有近似共同方向。** 第 1 至 4 节核验条件重抽和投影。给定接触表后必须改用新的法向条件律。式 (12) 把所有截面的偏转加在一起，式 (17) 还检验共同方向能否近似符号。
* **改变夹层内部各平面的相对中心取向时，物理信号必须显著改变。** 第 5 节证明一个不需要中性隙的界。夹层含 $`m`$ 个连续法向层，固定全部法向群元，只按真空条件律重抽内部切向链路的顶点中心变换。对任意归一化实单通量函数 $`f`$，重抽前后相关至多

```math
  \left(\sqrt{\frac{8K}{3m}\mathcal E_{\rm slab,x}(f)}
       +L^2 e^{-\lfloor m/3\rfloor/(8K)}\right)^2,\qquad K=e^{64/3}.
```

因此 $`m`$ 取足够大常数乘 $`\log L`$ 时，有界动能的单通量信号在整块重抽后相关趋零。对低能物理态，局部重抽的代价却很小。第 6 节在同一有限符号集合上给出两种条件律和三种更新，均只在整层成对翻转不变的子空间检验。第 7 节再要求同一单时刻资料下的各份切向历史共用一个信号。

剩下的问题是局部更新能否在允许的步数内消去这个信号。下文没有用整块重抽的结论代替局部混合，也没有得到一致物理隙。

## 1. 原始条件律与慢空间

取边长 $`L\ge6`$ 的三维周期立方格，$`n=L^2`$，无外荷，完整表示。记

```math
 G=-\tfrac14\sum_e\Delta_{S^3,e}-\sum_p W_p,\qquad
 W_p=\tfrac12\operatorname{Tr}U_p,\qquad
 \mu=\Omega^2\,dU,\qquad
 \mathcal E_I(f)=\tfrac14\int\sum_{e\in I}|\nabla_e f|^2\,d\mu .
 \tag{1}
```

$`\Omega`$ 为正归一真空，$`dU`$ 为乘积 Haar 概率。用 $`\mathbb P`$ 表示双向平稳真空历史的律，$`\mathbb E`$ 也包括明确加入的辅助随机性。$`f`$ 是单时刻的实规范不变 $`100`$ 通量函数，$`\|f\|_{2,\mu}=1`$。记 $`\mathcal E_x,\mathcal E_\perp`$ 为法向与切向两部分动能。选 $`f=\psi_{100}/\Omega`$ 为最低态比值时，$`\mathcal E_x+\mathcal E_\perp=\lambda=m_{100,L}`$。$`|f|`$ 中性，故由中性去真空隙 $`\delta=m_{0,L}`$ 得

```math
 1-\mu(|f|)^2\le\lambda/\delta,\qquad
 \mathbb E(1-|f|)^2\le2\lambda/\delta .
 \tag{2}
```

关于全物理隙 $`m_L=\min(\delta,\lambda)`$，见[通量排序](../flux/README.md)。以下除使用 (2) 或代入 $`\lambda`$ 处外，可用任意上述有限动能的 $`f`$。

记 $`T_j`$ 为平面 $`x=j`$ 的全部 $`y,z`$ 链路历史，$`Y=(T_j)_j`$。$`X_j`$ 为从 $`j`$ 到 $`j+1`$ 的法向层历史，$`s_j=X_j(0)`$，$`s=(s_j)_j`$，横向位置记为 $`i`$。给定 $`Y`$，各 $`X_j`$ 独立，当前律写成 $`\bigotimes_j\pi_j^Y`$。$`\pi_j^Y`$ 只用 $`T_j,T_{j+1}`$，在 $`s_j\mapsto-s_j`$ 下不变。有限时间窗内给定两端后，磁权按法向层分解。固定 $`L`$ 时，各层单位时间核有严格正下界和有限上界，所以双端送远后不依赖端点，见[条件层分解](../membrane/SIGN.md)第 2 节。任意两次不同法向层的整层翻转之积都是顶点中心规范变换，故 $`f`$ 对每层分别为奇。

给定其余边的完整历史，单边零时刻密度 $`q`$ 满足 $`\sup q/\inf q\le K`$。事实上，[单边消息估计](../compression/README.md)第 2 节对每个时间方向给出对数振幅 $`32/3`$，两侧相乘得到此界。先用远处自由端，再由固定格上的端点遗忘取极限。若只给定其余链路的当前值，或同时给定其中一些链路的完整历史，所得密度是上述密度的混合，仍满足同一比值界。因此

```math
 \operatorname{Var}_q u\le \frac{K}{3}\int |\nabla u|^2 q\,dU_e,
 \qquad \kappa=\frac{4K}{3}.
 \tag{3}
```

这里用 Haar 下 $`-\Delta_{S^3}`$ 的首个正特征值 3，先以 Haar 均值作试探常数。式 (3) 暂未对额外依赖该边的点表作条件化。

给定 $`Y`$，令 $`K_{j,i}`$ 是 $`\pi_j^Y`$ 下给定其余站点后重抽第 $`i`$ 站的条件期望。固定 $`0\lt g\lt 1`$，取

```math
 \mathscr L_j=\sum_i(I-K_{j,i}),\qquad
 V_j(Y)=\operatorname{Ran}\mathbf1_{[0,g)}(\mathscr L_j|_{\rm odd}),
 \qquad P_j^\pi=\operatorname{Proj}_{L^2(\pi_j^Y)}V_j(Y).
 \tag{4}
```

设 $`J`$ 为若干法向层，$`P_J^\pi`$ 在这些层上取相应投影之积，其余变量不动。因为 $`f`$ 对每层为奇，$`I-P_J^\pi\le g^{-1}\sum_{j\in J}\mathscr L_j`$ 在所用空间成立。由 (3)

```math
 \mathbb E|f-P_J^\pi f|^2\le \frac{\kappa}{g}\mathcal E_{X_J}(f).
 \tag{5}
```

$`\mathcal E_{X_J}`$ 取这些法向边的零时刻梯度。特别，均匀选平面 $`j`$，$`A=X_{j-1}`$、$`B=X_j`$、$`J=\{j-1,j\}`$，$`F=P_J^\pi f`$。每条法向边计入两次，故

```math
 r_0=\mathbb E|f-F|^2\le\frac{2\kappa}{Lg}\mathcal E_x(f),\qquad
 \mathbb E(1-|F|)^2\le2r_0+4\lambda/\delta .
 \tag{6}
```

后式取最低态。给定 $`C=(j,\Xi,T_j)`$ 时，$`\Xi`$ 表示除 $`A,B,T_j`$ 外的全部历史。将 (4) 的两层空间记为 $`V_A(C),V_B(C)`$。

### 1.1 有限秩和可测性

固定 $`L,Y,j`$。依次用单站密度界，$`\pi_j^Y`$ 对乘积 Haar 的密度在 $`K^{-n}`$ 与 $`K^n`$ 之间。$`e^{-u\mathscr L_j}`$ 可用每站速率 1 的独立钟实现。固定一次全站均已更新的钟序，按各站最后一次更新的时间顺序揭示终值。每个新揭示值在给定已揭示值后密度至多 $`K`$，因为这是对更新前其余资料的混合，钟序独立于抽样值。所以全覆盖部分对 $`\pi_j^Y`$ 的核至多 $`K^{2n}`$，是紧算符。未覆盖部分由收缩算符混合而成，范数至多 $`ne^{-u}`$。在 (4) 的谱空间上，整个半群的范数下界为 $`e^{-gu}`$。取 $`u`$ 使 $`ne^{-u}\lt e^{-gu}`$，若空间无限维，紧部分在一列正交单位向量上的像趋零，产生矛盾。

用密度平方根把各 $`L^2(\pi_j^Y)`$ 等距放到固定 Haar 空间。条件积分可测，有界算符的谱投影可由连续函数演算再取逐点有界极限得到。投影一列可数稠密测试函数并逐次正交化，跳过零向量，就有可测实基。这里不假设体积一致的秩，也不假设最低奇模简单。

## 2. 切向重抽的真实条件律

选定一组切向边 $`B_T`$，可取一个平面的全部切向边，也可取所有平面。固定 $`0\lt h\lt \infty`$，$`I=(-h,h)`$。给定真实全历史后，在每个碰到 $`B_T`$ 的面 $`p`$ 上独立加点表 $`N_p`$，强度为 $`1+W_p(t)`$。相对于各面单位速率泊松参考律，似然为

```math
 \prod_{p:\,p\cap B_T\ne\varnothing}\left[
 \exp\!\left(-\int_I W_p(t)\,dt\right)
 \prod_{t\in N_p}(1+W_p(t))\right].
 \tag{7}
```

这里 $`t`$ 是物理虚时间。强度可为零，(7) 无需取对数。和[接触抽样](../signs/GRAPH.md)的原理相同，这里只读切向群元。

记录 $`D`$ 包含 $`B_T`$ 外的全部切向历史、$`B_T`$ 在 $`I`$ 外含两端的历史、点表，以及每次接触时该面上属于 $`B_T`$ 的链路值。暂不记录任何法向变量。可另保留某些切向边在窗内的完整路径，只要选边规则由点表确定。这样也可保留所有曾接触的切向边，只重抽无接触边。

**条件分解。** 记 $`\tau_D`$ 为按各条切向边的读数分段、在相邻读数间独立填入生成元 $`\Delta/4`$ 的自由桥的律。已保留的路径原样不动。存在法向路径律 $`\nu_j^D`$，使得

```math
 \mathcal L(Y,(X_j)_j\mid D)=\tau_D\otimes\bigotimes_j\nu_j^D .
 \tag{8}
```

其零时刻法向边缘记为 $`\rho^D=\bigotimes_j\rho_j^D`$。若只关心相邻两层，可在 $`D`$ 中再加入其余法向历史，由 (8) 剩余因子不变。

证明分两次条件化。先固定全部法向路径和窗外资料。由真空变换的桥公式，给定窗端点后真空因子相消，$`B_T`$ 的自由桥乘连续磁权。再乘 (7)，所有含待抽切向边的连续磁权恰好消去。给定点表及接触群元后，点上因子都已确定，桥的 Markov 分解给出 $`\tau_D`$，与法向路径无关。这先证明了 $`Y`$ 与法向路径在 $`D`$ 下独立。仅凭窗内自由桥分解还不能推出两侧法向层独立。

再固定 $`Y`$ 和点表。未加点时法向路径已分层独立。似然 (7) 中 $`yz`$ 面只含 $`Y`$，每个 $`xy,xz`$ 面只涉及一层 $`X_j`$。因此逐层乘各自的似然再归一即可。由于 $`(D,Y)`$ 与 $`(N,Y)`$ 给出同样的资料，第一步的独立性保证这些条件律就是 (8) 中的法向因子。它们仍对各层同翻不变。

对几乎每个 $`D`$ 及 $`\tau_D`$ 几乎每个 $`Y`$，$`\rho_j^D`$ 与 $`\pi_j^Y`$ 等价。确实，固定 $`Y,N`$ 后，法向层路径的权比为有限窗似然除以该层归一化常数。它有有限上界，且在原条件律下几乎处处严格正。每个触层点的 $`W_p=-1`$ 只占该时刻法向变量的 Haar 零集，点数几乎处处有限。固定 $`Y`$ 的法向有限时刻边缘由正核给出密度。纯切向面上的零权表在联合律下不出现。此论证不提供对 $`N`$ 一致的密度比较。

**两种法向律确实会不同。** 对加点的触层面 $`p`$，给定 $`Y`$ 时，取 $`0\lt a\lt h`$，

```math
 \operatorname{Cov}(W_p(0),N_p((0,a))\mid Y)
 =\int_0^a\operatorname{Cov}(W_p(0),W_p(t)\mid Y)\,dt .
```

因条件路径连续、$`W_p`$ 有界且零时刻条件方差严格为正，右侧对充分小的 $`a\gt 0`$ 为正。若给定 $`Y,N`$ 后该层当前律仍总是 $`\pi_j^Y`$，左侧应为零。这也是后面要重做正交投影的原因。

### 2.1 切向方差的收取顺序

固定 $`D`$ 和全部法向路径，独立再抽 $`Y'\sim\tau_D`$。对依赖 $`Y,s`$ 的函数 $`u`$，记

```math
 \mathcal D_R(u)=\tfrac12\mathbb E|u(Y,s)-u(Y',s)|^2
 =\mathbb E\operatorname{Var}(u\mid D,s).
```

在扩充概率空间上 $`R`$ 是给定 $`D,s`$ 的正交投影。由 (8) 按切向边张量化，先保留其他所有切向路径，再去掉额外信息，得到

```math
 \begin{aligned}
 \mathcal D_R(f)
 &\le\sum_{e\in B_T}\mathbb E\operatorname{Var}
             (f\mid D,s,Y_{-e})\\  &\le\sum_{e\in B_T}\mathbb E\operatorname{Var}_\mu
             (f\mid U_{-e}(0))
 \le\kappa\mathcal E_{B_T}(f).
 \end{aligned}
 \tag{9}
```

这里 $`Y_{-e}`$ 去掉的是一条切向边的整条路径。若该边已经保留，第一行对应项为零。第二行只用条件方差在增加信息后平均下降，故不需要对极短自由桥的任意端点证明统一 Poincaré 不等式。还可把 $`B_T`$ 的零时刻读数也存入 $`D`$，此时 $`Rf=f`$，适合单独检查慢空间对非零时刻历史的依赖。

在单平面选择下再对 $`j`$ 均匀平均，$`\mathcal D_R(f)\le\kappa\mathcal E_\perp/L`$。由 $`\|I-R\|\le1`$ 与 (6)，

```math
 \sqrt{\mathcal D_R(F)}
 \le\sqrt{\kappa\mathcal E_\perp/L}+\sqrt{r_0}.
 \tag{10}
```

这一步不对随历史变化的基求导。

## 3. 变换内积后怎样计算偏转

固定 $`D`$。在 $`L^2(\rho_j^D)`$ 中对 (4) 的同一组函数重新正交投影，记为 $`Q_j(Y;D)`$。若 $`W`$ 为原基组成的列，$`G_D(Y)=\int WW^\top d\rho_j^D`$，则

```math
 Q_j u=W^\top G_D(Y)^{-1}\int W u\,d\rho_j^D .
```

零维时取零投影。第 2 节的绝对连续性、有限密度上界与等价性保证矩阵有限且非零维时可逆。记 $`Q_J`$ 为这些投影的乘积。给定 $`D`$ 后 $`Q_J`$ 正交，原来的 $`P_J^\pi`$ 一般已经不正交。利用最佳逼近再撤去接触记录，

```math
 \mathbb E\|(I-Q_J)f_Y\|_{\rho^D}^2
 \le\mathbb E\|f_Y-P_J^\pi f_Y\|_{\rho^D}^2
 =\mathbb E|f-P_J^\pi f|^2 .
 \tag{11}
```

$`f_Y(s)=f(Y(0),s)`$。等号成立是因为被积函数只用 $`Y,s`$，它们的联合边缘未变。等号不在各个 $`D`$ 上逐点成立。

对原来的两层 $`J=\{j-1,j\}`$，固定 $`D`$ 中的其余法向历史，置

```math
 M_D=\mathbb E_{\tau_D}Q_J,\qquad \alpha_D=1-\|M_D\|.
```

对 $`F_Y\in\operatorname{Ran}Q_J(Y;D)`$ 和任意单位向量 $`u`$，

```math
 |\langle u,\mathbb E_{\tau_D} F_Y\rangle|^2
 =|\mathbb E_{\tau_D}\langle Q_Ju,F_Y\rangle|^2
 \le\langle u,M_Du\rangle\,\mathbb E_{\tau_D}\|F_Y\|^2 .
```

故 $`\mathcal D_R(F)\ge\mathbb E[\alpha_D |F|^2]`$ 成立。又因 $`Q_A\otimes Q_B\le Q_A\otimes I`$ 及另一侧同理，任一侧的 $`1-\|\mathbb E_{\tau_D}Q_j\|`$ 都给出 $`\alpha_D`$ 的下界。

### 3.1 直接约束物理函数并累加各层

有一个避免再把 $`F`$ 换回 $`f`$ 的办法。在给定 $`D`$ 的联合空间中，$`Q`$ 表示逐个 $`Y`$ 作用的 $`Q_J`$，$`R`$ 表示对 $`Y`$ 取条件平均。$`RQR`$ 在 $`R`$ 的像上等于 $`M_D`$，故 $`\|QR\|^2=1-\alpha_D`$。对任意向量 $`u`$，

```math
 \sqrt{\alpha_D}\|u\|\le\|(I-Q)u\|+\|(I-R)u\|.
```

证明时令 $`\|u\|=1`$。若 $`Qu,Ru`$ 之一为零，不等式直接成立。否则将 $`Qu,Ru`$ 分别归一，记它们与 $`u`$ 的夹角为 $`x,y\in[0,\pi/2]`$。两单位向量的内积至少 $`\cos(x+y)`$，至多 $`\|QR\|`$，故 $`x+y\ge\arcsin\sqrt{\alpha_D}`$。于是 $`\sin x+\sin y\ge\sqrt{\alpha_D}`$。

单平面时由 (6)、(9)、(11) 得

```math
 \mathbb E[\alpha_D f^2]
 \le\frac{\kappa}{L}
       \left(\sqrt{2\mathcal E_x/g}+\sqrt{\mathcal E_\perp}\right)^2
 \le\frac{\kappa(2/g+1)}{L}\lambda .
```

因此若 $`\lambda\to0`$ 且 $`\lambda/\delta\to0`$，则 $`L\alpha_D\to0`$ 依概率成立。具体地，事件 $`L\alpha_D\ge b`$ 的概率平方根至多 $`\sqrt{\kappa(2/g+1)\lambda/b}+\sqrt{2\lambda/\delta}`$。这里及下文用 $`\lambda`$ 的式子取最低态。作为次序检查，若把切向当前值也保留，则 $`Rf=f`$，可直接对每个 $`D`$ 写出 $`\alpha_D\|f\|^2\le\|(I-Q)f\|^2`$，平均后只剩 (6) 的法向误差。

现在让 $`B_T`$ 包含全部切向边，一次产生同一个 $`D`$。对每个 $`j`$ 定义

```math
 M_j(D)=\mathbb E_{\tau_D}Q_j(Y;D),\qquad
 \alpha_j(D)=1-\|M_j(D)\|,\qquad S(D)=\sum_j\alpha_j(D).
```

$`Q_j`$ 只依赖待抽的 $`T_j,T_{j+1}`$ 以及给定的 $`D`$。固定其余切向和法向变量，仅在这两个平面上应用刚才的夹角不等式。由 (11)、(5) 和 (9)，对 $`j`$ 求平方和再用三角不等式得到

```math
 \boxed{\quad
 \mathbb E[S(D)f^2]\le
 \kappa\left(\sqrt{\mathcal E_x/g}+\sqrt{2\mathcal E_\perp}\right)^2
 \le\kappa(1/g+2)(\mathcal E_x+\mathcal E_\perp).
 \quad}
 \tag{12}
```

每条切向边只被两层使用，法向边只被一层使用。式 (9) 对局部平均仍适用，因为给定 $`D`$ 后不同平面的桥独立。

令 $`V(U)=\mathbb E[S(D)\mid U(0)=U]`$。因 $`f`$ 只看当前，(12) 左边也等于 $`\int Vf^2d\mu`$。记 $`B=\kappa(1/g+2)`$，$`z=\mathbb E_\mu[V/(1+V)]`$。用权 $`1+V`$ 作 Cauchy–Schwarz，

```math
 1-\lambda/\delta\le\mu(|f|)^2
 \le(1+B\lambda)(1-z),\qquad
 \lambda\ge \frac{z}{\delta^{-1}+B(1-z)} .
 \tag{13}
```

这要求假想的慢态在典型当前构型上，连给定当前后平均的偏转总和也趋于零。只检验一张随机截面可能漏掉每个构型中仅出现在少数位置的大偏转。

## 4. 同时检验方向和符号形状

为使检验适用于多维慢空间，对概率空间 $`(E,\rho)`$ 上的实正半定收缩 $`M`$ 定义

```math
 s(M)=\sup_{\|a(w)\|_{\ell^2}\le1}
     \sum_\ell\langle a_\ell,M a_\ell\rangle_\rho,\qquad
 \beta_j(D)=1-s(M_j(D)).
 \tag{14}
```

有 $`0\le s(M)\le\|M\|`$，故 $`\beta_j\ge\alpha_j`$。若 $`M`$ 是投到单位实函数 $`v`$ 的秩一投影，则 $`s(M)=(\int|v|d\rho)^2`$，由向量三角不等式和取 $`\operatorname{sgn}v`$ 得到。即使投影方向不动，离符号很远的单位函数仍产生损失。一般的 $`M_j`$ 只作用在奇部，取 $`a`$ 的奇部不改变目标且保持点态单位球约束。

**乘积公式。** 对有限个这样的算符，

```math
 s\left(\bigotimes_j M_j\right)=\prod_j s(M_j).
 \tag{15}
```

下界把向量函数作张量积。为证上界，先限于有限分割上的阶梯函数。记 $`A_{kl}=\langle\mathbf1_{E_k},M\mathbf1_{E_l}\rangle_\rho`$。向量值的 Gram 矩阵给出

```math
 \max_{G\succeq0,\ G_{kk}\le1}\operatorname{Tr}(AG)
 =\min_{\operatorname{diag}(d)\succeq A}\sum_k d_k .
```

左侧有严格可行点 $`I/2`$，故强对偶成立。各个对偶上界都是正半定对角矩阵，它们的张量积仍支配相应 $`A`$ 的张量积。对乘积分割由此得上界。取递增生成分割，向量函数的条件平均保持点态约束且在 $`L^2`$ 收敛，便得到 (15)。同一逼近也给出可测版本。这里用向量单位球放宽了标量符号最优化，未假定标量最优值可乘。

取法向层集合 $`J`$，其中任意两层没有共同切向平面。由于给定 $`D`$ 后各平面桥独立，且法向当前律为乘积，

```math
 \mathbb E_{\tau_D} Q_J=\bigotimes_{j\in J} M_j(D)
```

在其余层上补恒等。记

```math
 Z(D)=\max_{J\ \text{无相邻层}}
       \left[1-\prod_{j\in J}(1-\beta_j(D))\right].
 \tag{16}
```

取实现最大值的 $`J(D)`$，平局按固定次序选。对固定 $`D,Y`$，将 $`a_Y=\operatorname{sgn} f_Y`$ 视作法向变量的函数，零点任选符号。独立抽 $`Y'\sim\tau_D`$，由 (15) 对其余层逐值应用，

```math
 Z(D)\le\mathbb E_{Y'\mid D}\|(I-Q_{J(D)}(Y';D))a_Y\|_{\rho^D}^2 .
```

右侧依次以 $`f_Y,f_{Y'}`$ 逼近 $`a_Y`$。第一项用 (2)，第二项用 (9) 的两份独立桥差，最后一项先以全部法向层的投影上界，再用 (11)、(5)。这最后一步避免对按 $`D`$ 选出的 $`J`$ 直接撤去条件。于是

```math
 \boxed{\quad
 \sqrt{\mathbb E Z}\le\sqrt{2\lambda/\delta}
    +\sqrt{2\kappa\mathcal E_\perp}+\sqrt{\kappa\mathcal E_x/g}
 \le\sqrt{2\lambda/\delta}+\sqrt{B\lambda}.
 \quad}
 \tag{17}
```

将一个含 $`\lfloor L/2\rfloor`$ 层的无相邻集合沿周期平移，至少有一次取到 $`\sum_j\beta_j`$ 的 $`\lfloor L/2\rfloor/L`$ 份额。因此

```math
 1-\exp\!\left(-\frac{\lfloor L/2\rfloor}{L}\sum_j\beta_j\right)
 \le Z(D)\le\min(1,\sum_j\beta_j).
```

固定 $`g`$，若 $`\lambda\to0`$ 且 $`\lambda/\delta\to0`$，则 $`\sum_j\beta_j\to0`$ 依概率成立。反向只需证 $`\mathbb E Z`$ 有一致正下界，即得 $`\lambda\ge c\min(1,\delta)`$。这些量均由真空条件律和选定的谱阈值定义。

## 5. 夹层内的相对中心取向必须携带信号

前几节的夹角可能因共同慢空间很大而很小。这里改为直接检验物理函数在若干平面上的取向依赖。整个中间平面作同一个中心规范变换会同时翻转相邻两层，两个奇符号相消。要看到代价，就让同一平面不同顶点的中心元分别变化。

### 5.1 只重抽切向中心变换

取 $`3\le m\le L`$ 个连续法向层组成夹层 $`J`$，按次序临时编号 $`1,\ldots,m`$。内部有 $`m-1`$ 个平面，端面不动，$`m=L`$ 时把起点平面固定即可。对内部平面 $`\ell`$ 的横向站 $`i`$ 取 $`g_{\ell i}=\pm1`$，令 $`g_{0i}=g_{mi}=1`$。定义两个作用。

* $`T_g`$ 只改变内部切向边，把平面 $`\ell`$ 上连接 $`i,i'`$ 的群元乘 $`g_{\ell i}g_{\ell i'}`$。
* $`N_g`$ 只改变法向边，把 $`s_{a,i}`$ 乘 $`g_{a-1,i}g_{a,i}`$。

$`T_gN_g`$ 是真实顶点规范变换。因中心作用为对合，

```math
 f(T_g U)=f(N_g U),\qquad \Omega(T_g U)=\Omega(N_g U).
 \tag{18}
```

单时刻切向轨道的条件重抽算符为

```math
 R_T f(U)=
 \frac{\sum_g\Omega(T_gU)^2 f(T_gU)}
      {\sum_g\Omega(T_gU)^2}.
 \tag{19}
```

有限群作用保持 Haar，故这是对轨道资料的条件期望。不同 $`g`$ 产生同一切向变换时重复次数相同。由 (18)，$`R_T f=R_N f`$，其中 $`R_N`$ 用相同公式改为 $`N_g`$。每个纵向位置 $`i`$ 上，$`N_g`$ 实现恰好所有偶数个法向变号。给定法向符号改变量 $`\sigma_{a,i}`$，递推 $`g_{a,i}=\prod_{b\le a}\sigma_{b,i}`$ 即可验证。

再定义含有更多资料的条件期望。记 $`\mathcal B_J`$ 包含全部切向双向历史 $`Y`$，夹层外法向当前值，以及夹层中每一条法向边的 $`\operatorname{Ad}s_{a,i}`$ 和每个位置的有序群乘积

```math
 H_i=s_{1,i}s_{2,i}\cdots s_{m,i}.
```

给定每条边的伴随像后，只剩中心符号，$`H_i`$ 恰好再固定该纵线符号的乘积。令 $`R_* f=\mathbb E[f\mid\mathcal B_J]`$。将 $`Y`$ 缩到 $`Y(0)`$ 得到的资料正是 $`N_g`$ 的单时刻轨道资料。故

```math
 \langle f,R_T f\rangle_\mu=\|R_T f\|_\mu^2
 =\|R_N f\|_\mu^2\le\|R_*f\|_{\mathbb P}^2 .
 \tag{20}
```

$`R_*`$ 不给出夹层内法向边的整条投影历史。若把这种历史也加进去，后面的重抽论证不再适用。

### 5.2 单通量投影的无条件界

令 $`k=\lfloor m/3\rfloor`$，$`\varepsilon_m=\min(1,L^2e^{-k/(8K)})`$。对任意归一化的实物理单通量 $`f`$，

```math
 \boxed{\qquad
 \|R_* f\|_{\mathbb P}
 \le \sqrt{\frac{8K}{3m}\mathcal E_{X_J}(f)}+\varepsilon_m .
 \qquad}
 \tag{21}
```

特别地，取均匀起点的 $`m`$ 层，横线表示对起点平均，有

```math
 \overline{\|R_* f\|^2}
 \le\left(\sqrt{\frac{8K}{3L}\mathcal E_x(f)}+\varepsilon_m\right)^2 .
 \tag{22}
```

用的是每条法向边落入夹层的比例 $`m/L`$，不要求 $`f`$ 平移不变。

**第一步，留下独立站点。** 取任意 $`\mathcal B_J`$ 可测实函数 $`b`$，要求它在夹层内每个法向层的整层反号下为奇，且 $`\mathbb E b^2\lt \infty`$。实际取 $`b=R_*f`$。因为真空历史对整层全时反号不变，且 $`\mathcal B_J`$ 在此变换下封闭，$`R_*f`$ 确有这个奇性。由资料定义，$`b`$ 在同一纵线任意两条夹层边同时反号下不变。给定 $`Y`$ 后各层当前律都与乘积 Haar 等价，故可对固定 $`Y`$ 和夹层外当前值同时使用这两种对称性，有限次变号的零集不影响结论。

将横向二维环面作三色正常着色。可先给两个周期各作三色正常着色，再把两色号之和取模三，奇周期也可用。给三种颜色各分配 $`k`$ 个不同法向层，每个层只分配给一种颜色。在该层只选对应色的站点，选中的法向边集合记作 $`I_0`$。每条纵线恰有 $`k`$ 个选中站点，没有磁面同时包含其中两条边。

给定未选边的全部双向历史后，选中边的当前值条件独立。证明与第 1 节相同，有限窗固定端点时无磁面连接两条选中边，单位时间正核消去远端。每个选中边的密度 $`q_e`$ 满足 (3) 前的比值界。这里先给定未选边的历史，尚未给出 $`\mathcal B_J`$ 中选中边的伴随像和纵线乘积。$`b`$ 作为这些自由变量的函数保留在积分里。

**第二步，给定原构型也能控制坏事件。** 令 $`p_e=\operatorname*{ess\,inf}q_e`$。将 $`q_e`$ 独立拆为质量 $`p_e`$ 的 Haar 部分和密度 $`q_e-p_e`$ 的剩余部分。等价地，给定当前值 $`u_e`$，再以概率 $`p_e/q_e(u_e)`$ 标记该边为 Haar 抽样。标记所用随机数独立，且

```math
 \mathbb P(e\text{ 被标记}\mid\text{全部原始路径})\ge 1/K .
```

几乎处处的比值界足够。令 $`I_1\subset I_0`$ 为被标记边，$`\mathfrak G`$ 为每条纵线至少有 $`d_*=k/(2K)`$ 条被标记边的事件，阈值按实数比较。每条纵线的条件期望计数至少为 $`k/K`$，由条件独立 Bernoulli 计数的半均值下尾界和并集界得到

```math
 \mathbb P(\mathfrak G^c\mid\text{全部原始路径})\le\varepsilon_m,\qquad
 |\mathbb E[\mathbf1_{\mathfrak G^c}fb]|\le\varepsilon_m\|f\|_2\|b\|_2 .
 \tag{23}
```

第二式没有假定 $`f,b`$ 在坏事件上有界。

**第三步，符号奇偶性迫使高阶依赖。** 改为只给定未选边历史、标记集合及未标记选中边的当前值。此时 $`I_1`$ 上是独立 Haar。好事件由标记决定。把 $`b`$ 按 $`I_1`$ 各边的中心反号对合分解成正交字符分量，每个分量由奇边子集 $`A\subset I_1`$ 标记。同纵线两条被标记边一起反号不改 $`b`$，所以在每条纵线上，所有被标记边要么都在 $`A`$，要么全都不在。

在每条纵线上任选一条被标记边，同时反号。这与某个固定夹层内法向层的整层反号仅差各纵线上的成对反号，故使 $`b`$ 变负。因此 $`A`$ 必须包含奇数条纵线的全部被标记边，特别有 $`|A|\ge d_*`$。此论证允许 $`b`$ 非线性依赖所有伴随像、群乘积和切向历史。

在同一 Haar 空间内，$`f`$ 只有 $`|A|\ge d_*`$ 的分量能和 $`b`$ 配对。每一条奇边上 Haar 均值为零，故该边的 $`-\Delta`$ 至少付出 3。反号是等距变换，各字符投影也对梯度二次型正交。记当前条件下的期望为 $`\mathbb E_H`$，则在 $`\mathfrak G`$ 上

```math
 |\mathbb E_H(fb)|^2
 \le\mathbb E_H b^2\,
       \frac1{3d_*}\mathbb E_H\sum_{e\in I_1}|\nabla_e f|^2 .
```

撤去条件并用 Cauchy–Schwarz，$`I_1\subset I_0`$，得到

```math
 |\mathbb E(fb)|
 \le \|b\|_2\left(\sqrt{\frac{4}{3d_*}\mathcal E_{I_0}(f)}
                  +\varepsilon_m\|f\|_2\right).
 \tag{24}
```

**第四步，均摊选边代价。** 将三个颜色的层分配表在夹层内循环移位，包括未分配的位置。每条法向边被选中的比例为 $`k/m`$，故可选一张表使 $`\mathcal E_{I_0}\le(k/m)\mathcal E_{X_J}`$。代入 (24)，用 $`\mathbb E(f R_*f)=\|R_*f\|_2^2`$ 即得 (21)。无需对 $`b`$ 求导。先对光滑 $`f`$ 证明，用形式范数逼近即覆盖有限动能函数。

例如取 $`m=3\lceil32K\log L\rceil`$，在足够大使 $`m\le L`$ 的格子上有 $`\varepsilon_m\le L^{-2}`$。系数很大，这个选择只用于说明渐近阶。由 (20) 至 (22)，若 $`\mathcal E_x=O(1)`$，任何这样的固定夹层都有 $`\|R_Tf\|^2=o(1)`$，平均起点后为 $`O(1/L)`$。若 $`f`$ 完全不依赖相对中心取向，即 $`R_Tf=f`$，则

```math
 \mathcal E_{X_J}(f)\ \ge\frac{3m}{8K}(1-\varepsilon_m)^2 .
 \tag{25}
```

对 $`m=L`$，这也排除了只用全部直绕行群乘积、法向伴随像和切向资料拼成有界动能物理态的方案。此处排除的是这类函数本身或与它们有大重合的低能函数，和有限格上单条直绕行线有非零谱权相容。

**用一条直绕行线核对系数。** 记 $`P`$ 为该线半迹，$`f=P/\sqrt{\mu(P^2)}`$。它对 $`T_g`$ 完全不变。沿线上任一边，$`P`$ 是三球上单位方向的线性坐标，故 $`|\nabla_eP|^2=1-P^2`$。于是

```math
 \mathcal E_{X_J}(f)=\frac m4\frac{\mu(1-P^2)}{\mu(P^2)}
 \ge \frac{3m}{4K}.
```

最后一步固定其余当前值，两个函数的单边 Haar 均值分别为 $`3/4,1/4`$，再用密度比界。直接计算与 (25) 的厚度依赖一致，其中动能系数 $`1/4`$ 保持原归一化。

## 6. 余下的代价在何处

### 6.1 固定双向切向历史后，纵线可整条更新

固定 $`\mathcal B_J`$，给夹层内各条法向边选一个与所给伴随像相容的代表 $`u_{a,i}`$，写 $`s_{a,i}=\sigma_{a,i}u_{a,i}`$。$`H_i`$ 确定 $`\prod_a\sigma_{a,i}=d_i\in\{\pm1\}`$。以 $`p_a^Y`$ 表示原条件律 $`\pi_a^Y`$ 对乘积 Haar 的密度。由第 1 节的分层独立和 Haar 对两个提升等权，得到精确有限条件律

```math
 \nu_*(\sigma)\ \propto
 \prod_{a=1}^m p_a^Y((\sigma_{a,i}u_{a,i})_i)
 \prod_{i=1}^n\mathbf1_{\prod_a\sigma_{a,i}=d_i}.
 \tag{26}
```

换代表只重命名符号。令 $`K_i^*`$ 按 (26) 给定其余纵线，重抽第 $`i`$ 条纵线的全部 $`m`$ 个符号，$`\mathscr A_*=\sum_i(I-K_i^*)`$。一条纵线的条件律是独立偏置符号再给定乘积，各层的偏置可以依赖该层的全部其他横向位置。

取 $`f`$ 在给定资料下的限制为 $`f_{\mathcal B}`$。在真空平均下，

```math
 \mathbb E\langle f_{\mathcal B},\mathscr A_* f_{\mathcal B}\rangle_{\nu_*}
 \le \kappa\mathcal E_{X_J}(f).
 \tag{27}
```

确实，对每条纵线，先放掉这条线的伴随像和乘积，留下 $`Y`$ 及该线外全部法向当前值。平均条件方差只能增大。此时纵线上 $`m`$ 条边按层独立，张量化后逐边用 (3) 即得。这里在放掉约束后才使用独立性。

### 6.2 单时刻版本，可在任意两层间翻一对符号

把 $`\mathcal B_J`$ 中的 $`Y`$ 换成 $`Y(0)`$，记为 $`\mathcal B_J^0`$。对应条件律 $`\nu_0`$ 在同一符号集合上按 $`\Omega(U^\sigma)^2`$ 加权，$`U^\sigma`$ 表示把夹层法向边填为 $`\sigma_{a,i}u_{a,i}`$ 的当前构型。不能在这个条件下直接使用 (26) 的层独立性。

令 $`K_{ab,i}^0`$ 在第 $`i`$ 条线上只保留第 $`a,b`$ 两个符号的乘积，给定其余符号重抽这一对。取

```math
 \mathscr A_0=\frac1{m-1}\sum_i\sum_{1\le a\lt b\le m}(I-K_{ab,i}^0).
```

每条法向边的总参与速率为 1。由 (18)，这等价于在同一横向位置将两层之间各内部平面的顶点中心符号同时翻转或保持，按真实二点权抽取。对任意距离的两层，

```math
 \mathbb E\langle f_{\mathcal B^0},\mathscr A_0 f_{\mathcal B^0}\rangle_{\nu_0}
 \le \kappa_0 \mathcal E_{X_J}(f),\qquad \kappa_0=4K^2/3 .
 \tag{28}
```

放掉这两条边的伴随像和乘积，得到给定所有其他当前值的双边方差。其密度逐坐标振幅比至多 $`K`$，故总振幅比至多 $`K^2`$，乘积 Haar 谱底为 3。按参与速率求和得到 (28)。

若只用相邻层对，取每对速率 1，得到 $`\mathscr A_{\rm near}`$。由相同计算，上界为 $`2\kappa_0\mathcal E_{X_J}`$。也可直接在切向轨道上算。一个内部顶点的变换只作用于四条切向边，条件轨道权由 (18) 相同。放掉这四条边的读数，用密度比 $`K^4`$，每条切向边被两个顶点使用，得到

```math
 \mathbb E\langle f_{\mathcal B^0},\mathscr A_{\rm near} f_{\mathcal B^0}\rangle_{\nu_0}
 \le \frac{8K^4}{3}\mathcal E_{\perp,\mathrm{int}}(f).
 \tag{29}
```

这里 $`\mathcal E_{\perp,\mathrm{int}}`$ 只收夹层内部平面的切向梯度。尽管切向轨道与法向轨道有不同的稳定子，逐顶点的二点平均对物理函数是相同的。这样可同时检验两种动能实际能承担多少拼接代价。

### 6.3 只在整层成对翻转不变的函数上检验

对以上任一选择，记相应条件律为 $`\nu`$，生成元为 $`\mathscr A`$，法向比较常数 $`c_{\mathscr A}`$ 依次为 $`\kappa,\kappa_0,2\kappa_0`$。有限群

```math
 \mathcal H=\{(\zeta_1,\ldots,\zeta_m)\in\{\pm1\}^m:
                         \prod_a\zeta_a=1\}
```

按 $`\sigma_{a,i}\mapsto\zeta_a\sigma_{a,i}`$ 作用。它保持条件律、与各更新对易，并逐轨道保持 $`f`$ 的值。单层本身可能有慢奇模，但直接把这些模当成夹层的慢模会忽略 $`\mathcal H`$ 不变性。

令 $`\tau=L/m`$，这是辅助更新的时间，取上述速率。定义只含真空输入的有限量

```math
 \Theta(\nu,\mathscr A)
 =1-\max_{\substack{b=\pm1\\ b\ \mathcal H\text{ 不变}}}
     \big[\langle b,e^{-\tau\mathscr A}b\rangle_\nu-\nu(b)^2\big].
 \tag{30}
```

若 $`\sigma,\sigma'`$ 为平稳更新的两端，括号外的损失等于对 $`b`$ 取最小的 $`\nu(b)^2+2\mathbb P_\nu(b(\sigma)\ne b(\sigma'))`$。所以要使 $`\Theta`$ 很小，必须有近乎平衡且保持很久的符号，集中在小概率集合上的慢模本身不够。

取最低物理态比值，夹层起点均匀。记 $`\overline{\mathbb E}`$ 同时平均起点和真空资料。则

```math
 \boxed{\quad
 \sqrt{\overline{\mathbb E}\Theta}
 \le\sqrt{2\lambda/\delta}
    +\sqrt{\left(c_{\mathscr A}+\frac{8K}{3L}\right)\lambda}
    +\varepsilon_m .
 \quad}
 \tag{31}
```

证明时取 $`P_{\rm c}`$ 为条件律下常数投影，$`B_\tau=I-e^{-\tau\mathscr A}+P_{\rm c}`$。它是正半定收缩，在常数上等于 1，在正交补上至多为 $`\tau\mathscr A`$。在 (30) 用 $`b=\operatorname{sgn}f`$，零点统一取正。由 $`\mathcal H`$ 不变性该选择合法。对 $`B_\tau^{1/2}b`$ 作三角不等式，第一项 $`\|b-f\|_2`$ 由 (2) 控制。第二项平方至多

```math
 \tau\,\overline{\mathbb E}\langle f_{\mathcal B},\mathscr A f_{\mathcal B}\rangle_\nu
 +\overline{\mathbb E}|\nu(f_{\mathcal B})|^2
 \le c_{\mathscr A}\mathcal E_x
   +\left(\sqrt{\tfrac{8K}{3L}\mathcal E_x}+\varepsilon_m\right)^2 ,
```

其中单时刻选择用 $`\mathcal B_J^0`$ 及 (20)。用 $`\tau m/L=1`$ 和二维三角不等式即得 (31)。

选择 $`\varepsilon_m\to0`$ 的厚度。以上任一更新只要能使 $`\overline{\mathbb E}\Theta`$ 一致远离零，就足以给出单通量与中性隙的比较。精确地，

```math
 \lambda\ge
 \frac{(\sqrt{\overline{\mathbb E}\Theta}-\varepsilon_m)_+^2}
 {(\sqrt{2/\delta}+\sqrt{c_{\mathscr A}+8K/(3L)})^2}.
 \tag{32}
```

还可在 $`\mathcal H`$ 不变的去常数空间上取 $`\mathscr A`$ 的谱底 $`\eta`$，则 $`\Theta\ge1-e^{-\tau\eta}`$。若有固定正概率使 $`\eta\ge b\,m/L`$，固定 $`b\gt 0`$，就能通过检验。这是有限条件符号链的充分条件。它不以物理隙或静态单层奇隙为输入。

### 6.4 这一步排除了什么

若同时有 $`\lambda\to0`$、$`\lambda/\delta\to0`$，取第 5 节的对数厚度，则对三种更新分别有 $`\Theta\to0`$ 依概率成立。即使允许沿纵线重抽整串符号，或者在任意两层间成对翻转，仍须在典型夹层上找到对 $`\mathcal H`$ 不变的近乎平衡长寿命符号。同时，物理态对整块重抽的平均相关由 (22) 趋于零。这给出静态慢函数能够拼接时必须具备的更具体结构。

第 5 节的独立 Haar 分量只用于估计**保留下来的投影**。它们不组成保持每条纵线符号乘积的混合路径。真正的条件更新受到这些乘积约束，且同一层不同横向位置仍可强相关。还没有给出 (30) 的一致正下界。

## 7. 不同切向历史下的共同符号

### 7.1 单独给每份历史选择符号的局限

式 (21) 有一个不需要光滑性的版本。设 $`u=u(Y,s)`$ 对夹层各层分别奇，定义

```math
 D_J(u)=\sum_{a\in J,i}\mathbb E\operatorname{Var}(u\mid Y,s_{-(a,i)}).
```

这里允许 $`u`$ 使用零时刻以外的切向资料。则

```math
 \|R_*u\|_2\le \sqrt{\frac{2K}{m}D_J(u)}+\varepsilon_m\|u\|_2,\qquad
 \mathbb E\langle u,\mathscr A_*u\rangle_{\nu_*}\le D_J(u).
 \tag{33}
```

第一式重用 (23) 至 (24) 的字符分解。每个被标记的奇边上，单边 Haar 条件方差算符 $`I-\mathbb E_e^H`$ 等于恒等，因此把 $`1/(3d_*)`$ 乘梯度平方和改成 $`1/d_*`$ 乘各标记边的 Haar 条件方差和即可。对固定选中边 $`e`$，给定其余当前值、未选边历史和全部标记。该边被标记时剩余律正是 Haar。只计被标记情形的平均方差，至多为放掉额外资料后的 $`\mathbb E\operatorname{Var}(u\mid Y,s_{-e})`$。均摊选边如前。第二式直接用 (27) 的张量化步骤。

现在假定每层可按 $`Y`$ 选标量奇函数 $`a_j(Y,s_j)`$，$`|a_j|\le1`$。对全格各层平均记

```math
 d=\frac1L\sum_j D_{\{j\}}(a_j),\qquad
 v=\frac1L\sum_j\mathbb E(1-a_j^2).
```

用 $`u=\prod_{j\in J}a_j`$ 作试探。每个单边条件方差只多乘其他层函数的平方，故 $`\overline{D_J(u)}\le md`$。又 $`\overline{\mathbb E}(1-|u|)^2\le mv`$。该乘积在 $`\mathcal H`$ 下不变，但允许任意依赖整条 $`Y`$。对 $`\mathscr A_*`$ 重做 (31) 的证明，由 (33)

```math
 \sqrt{\overline{\mathbb E}\Theta(\nu_*,\mathscr A_*)}
 \le \sqrt{mv}+\sqrt{(L+2K)d}+\varepsilon_m .
 \tag{34}
```

因此若 $`\varepsilon_m\to0`$、$`d=o(1/L)`$、$`v=o(1/m)`$，分历史检验必然趋零，即使没有证明这些函数能拼成物理态。这里只是给出充分失效条件，尚未证明真实条件层存在这样的函数。尤其不能把 $`v=o(1)`$ 直接代入增长的 $`m`$。

### 7.2 同一当前资料只能选一个符号

固定 $`\mathcal B_J^0`$，选代表时只用当前资料。按真实条件律再给 $`Y`$，记 $`w(dY)=\mathcal L(Y\mid\mathcal B_J^0)`$，$`\nu_Y=\nu_*`$，则

```math
 \nu_0(\sigma)=\int w(dY)\nu_Y(\sigma).
```

这里 $`w`$ 已经考虑所给的法向伴随像和纵线乘积。给定完整符号 $`\sigma`$ 后，历史的后验为 $`w(dY)\nu_Y(\sigma)/\nu_0(\sigma)`$。有限格上每个允许符号的条件概率几乎处处严格为正。

记 $`P_Y=\exp(-\tau\mathscr A_*^Y)`$，$`D_Y^\nu=\operatorname{diag}(\nu_Y)`$，条件概率向量写成列。构造单个有限实对称矩阵

```math
 M=\int w(dY)\,[D_Y^\nu P_Y-\nu_Y\nu_Y^\top],\qquad
 0\preceq M\preceq \operatorname{diag}(\nu_0).
```

半群可逆且谱在 $`[0,1]`$，减去常数投影后仍正半定，由此得到矩阵界。定义

```math
 \boxed{\qquad
 \Theta_{\rm joint}=1-
   \max_{\substack{b=\pm1\\b\ \mathcal H\text{ 不变}}} b^\top M b .
 \qquad}
 \tag{35}
```

它与 (30) 的差异在于先平均矩阵，后选同一个 $`b`$。故

```math
 \Theta_{\rm joint}\ge
 \int w(dY)\,\Theta(\nu_Y,\mathscr A_*^Y).
```

式 (31)、(32) 对 $`\Theta_{\rm joint}`$ 仍成立，比较常数取 $`\kappa`$。证明只需注意，固定 $`\mathcal B_J^0`$ 后，$`\operatorname{sgn}f`$ 在全部历史下是同一张符号表，因而可在 (35) 中作试探。试探损失的平均仍恰是 (31) 中的二次型。这一步利用物理态只依赖当前构型，未对任意外部要求一致条件隙。式 (34) 的乘积一般随 $`Y`$ 改变，不能直接用于 (35)。

还可取 $`\Lambda`$ 为 $`\operatorname{diag}(\nu_0)^{-1/2}M\operatorname{diag}(\nu_0)^{-1/2}`$ 在 $`\mathcal H`$ 不变空间的最大特征值，则 $`\Theta_{\rm joint}\ge1-\Lambda`$。矩阵虽有限，权重仍涉及真实历史积分。

### 7.3 两份历史的最小预测误差

可以只比较两份历史的慢空间。固定 $`\mathcal B_J^0`$，先抽 $`\sigma\sim\nu_0`$，再由上述后验独立抽 $`Y,Y'`$。对固定阈值 $`a\gt 0`$，在 $`\mathcal H`$ 不变子空间中取 $`\mathscr A_*^Y`$ 的谱区间 $`(0,a/\tau)`$，记其 $`\nu_Y`$ 标准正交基列为 $`W_Y(\sigma)`$。每个允许配置的权重严格正，各纵线可依次整条重抽，因此核只有常数。记 $`F_Y=c_Y^\top W_Y`$ 为物理函数 $`f`$ 对此慢空间的投影。由 (22) 控制常数分量，再对谱值至少为 $`a/\tau`$ 的部分用 (27)，得

```math
 r_*=\overline{\mathbb E}|f-F_Y|^2
 \le\left(\sqrt{\frac{8K}{3L}\mathcal E_x}+\varepsilon_m\right)^2
      +\frac{\kappa}{a}\mathcal E_x .
 \tag{36}
```

给定 $`\mathcal B_J^0,\sigma`$ 后 $`f`$ 完全确定，故 $`\overline{\mathbb E}|F_Y-F_{Y'}|^2\le2r_*`$。

给定 $`e=(\mathcal B_J^0,Y,Y')`$，两个基都在同一个 $`\sigma`$ 上取值。此时 $`\sigma`$ 的权重正比于 $`\nu_Y(\sigma)\nu_{Y'}(\sigma)/\nu_0(\sigma)`$。定义

```math
 A_e=\mathbb E[W_YW_Y^\top\mid e],\quad
 B_e=\mathbb E[W_{Y'}W_{Y'}^\top\mid e],\quad
 C_e=\mathbb E[W_YW_{Y'}^\top\mid e],\quad
 \Delta_e=A_e-C_e B_e^\dagger C_e^\top .
```

对任意 $`v`$，$`v^\top\Delta_e v`$ 是允许新系数看见整条边 $`e`$ 时，$`\mathbb E[(v^\top W_Y-w^\top W_{Y'})^2\mid e]`$ 对 $`w`$ 的最小值。用 Moore–Penrose 逆可以统一处理空空间。置

```math
 \ell(Y)=\lambda_{\min}\mathbb E[\Delta_e\mid\mathcal B_J^0,Y],
```

旧空间为空时置 1。由条件平均 $`A_e`$ 等于恒等得 $`0\le\ell\le1`$。代入真实投影系数后有 $`\overline{\mathbb E}\,\ell(Y)\|c_Y\|^2\le2r_*`$，故

```math
 \sqrt{\overline{\mathbb E}\,\ell}
 \le\sqrt{2r_*}+\sqrt{r_*}+\sqrt{2\lambda/\delta}.
 \tag{37}
```

最后一步用 $`\overline{\mathbb E}\ell F_Y^2=\overline{\mathbb E}\ell\|c_Y\|^2`$，再由 $`F_Y`$ 换回 $`f`$ 和 $`|f|`$。该量不需选择各历史下的基符号。

**闭路想法的边界。** 若两方向的整个残差矩阵都为零，则两端的函数空间作为同一个有限符号集合上的函数完全相同。理由是边条件律有全支撑，零均方误差就是逐点相等。沿这样的闭路连续用基变换，复合一定是恒等。仅有最小特征值为零时，各边的无损方向仍可能不一致。式 (35) 保留同一个当前函数在所有历史上的要求，避免从逐边最优选择推断全局一致。

[多层同时检验](PRODUCT.md)把不同夹层的代价相加，允许只有少数位置混合得快。这里得到的是 (8) 至 (13) 的条件投影、(21) 的整块投影衰减，以及 (35) 至 (37) 的共同选择检验。若要由此获得体积一致的单通量比较，仍须在真实真空平均下证明相应损失不趋零。中性隙本身也需独立控制。
