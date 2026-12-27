# 从全格单边热浴回到连续动能

[单面字符与矩检验](reverse.py) · [结果](reverse.txt)

接续[各层的乘积检验](PRODUCT.md)。这里要求一个物理函数同时使用全格当前构型。热浴按真空的单时刻条件律重抽所有方向的边。每份切向历史各自选出的近全奇符号，还需要证明能拼成这样的函数，并且重抽切向边的总代价也小。

**原格结论**　设 $`N=3L^3`$，$`b`$ 为单通量物理空间内单边热浴之和的谱底，$`\lambda=m_{100,L}`$。存在与 $`L`$ 无关的正数 $`C,c`$，使所有充分大的整数 $`R`$ 在 $`\rho_R=C N\exp(-c R\log R)\le1`$ 时满足

```math
 \boxed{\quad
 \frac{\lambda}{R^2+\lambda}
 \le C\left(b+\frac{\sqrt{b\rho_R}}{R^2}\right),\qquad
 b\le\frac43 e^{64/3}\lambda .
 \quad} \tag{1}
```

特别地，对某个与体积无关的 $`b_0\gt 0`$，当 $`b\le b_0`$ 时有 $`\lambda\le C'(R^2 b+\sqrt{b\rho_R})`$。因此沿 $`L\to\infty`$，若 $`b=o((\log\log L/\log L)^2)`$，则 $`\lambda\to0`$。反过来，$`\lambda`$ 有一致正下界时，$`b`$ 至少为常数乘 $`(\log\log L/\log L)^2`$。这里不需要中性隙。证明依靠每个磁面在各条边上只改变一级球谐次数。第 5 节说明真空局域方程能直接控制哪些量。第 6 节用一个非局域磁势检验单边条件的局限。

## 1. 算符和反向比较的入口

在边长 $`L\ge6`$ 的三维立方周期格上，取完整的 $`SU(2)=S^3`$ 表示，单位球度量、乘积 Haar 概率 $`dU`$，无外荷，磁耦合 $`r=1`$。记

```math
 T_e=-\tfrac14\Delta_e,\qquad W_p=\tfrac12\operatorname{Tr}U_p,\qquad
 V=\sum_p W_p,\qquad G=\sum_e T_e-V,\qquad K=G-E_0 .
```

$`E_0`$ 为全空间的基态能，$`\Omega\gt 0`$ 为归一化基态，$`\mu=\Omega^2dU`$，$`F=\log\Omega`$。写 $`\mathcal Uu=\Omega u`$，把 $`L^2(\mu)`$ 酉映到 $`L^2(dU)`$。有

```math
 \begin{aligned}
 D&=\mathcal U^{-1}K\mathcal U=\sum_e D_e,\qquad
 D_e=T_e-\tfrac12\nabla_e F\cdot\nabla_e,\\  \mathcal E(u)&=\langle u,Du\rangle_\mu
 =\tfrac14\int |\nabla u|^2\,d\mu,\qquad
 \mathcal U D_e\mathcal U^{-1}=T_e-q_e,\qquad
 q_e=\frac{T_e\Omega}{\Omega}.
 \end{aligned} \tag{2}
```

令 $`E_e`$ 为给定其余所有当前边时对第 $`e`$ 条边的条件期望。定义

```math
 B=\sum_e(I-E_e),\qquad
 \mathcal B(f)=\langle f,Bf\rangle_\mu=\sum_e\|f-E_ef\|_\mu^2 .
```

顶点规范变换与三个方向的中心翻转均保持 $`\mu`$ 和每个补集代数，因而与 $`B`$ 对易，也与 $`D`$ 对易。在规范不变且中心字符为 $`100`$ 的实单位球上，$`\mathcal B`$ 的下确界为 $`b`$，$`\mathcal E`$ 在形式域内的下确界为 $`\lambda`$。

由[单边消息估计第 2 节](../compression/README.md)，$`\operatorname{osc}_e F\le32/3`$，$`|\nabla_e F|\le16/3`$。故单边条件密度最大最小比至多 $`e^{64/3}`$。先用 Haar 均值作常数试探，再用 $`T_e`$ 的首个非零特征值 $`3/4`$，得

```math
 \mathcal B(u)\le\kappa\mathcal E(u),\qquad \kappa=\tfrac43e^{64/3}.
 \tag{3}
```

以下证明原格的估计

```math
 \boxed{\quad
 \sum_e\|D_eu\|_\mu^2
 \le C\left(\|Du\|_\mu^2+R^2\mathcal E(u)+\rho_R\|u\|_\mu^2\right).
 \quad} \tag{4}
```

取任意上述物理单位函数 $`f\in L^2(\mu)`$，令 $`u=(a+D)^{-1}f`$，其中 $`a\gt 0`$。谱定理给出

```math
 X=\langle f,Du\rangle_\mu
 =\|Du\|_\mu^2+a\mathcal E(u)
 \ge\frac{\lambda}{a+\lambda},\qquad \|u\|_\mu\le a^{-1}.
```

单边分部积分给 $`E_e D_eu=0`$。因此

```math
 X^2=\left|\sum_e\langle f-E_ef,D_eu\rangle_\mu\right|^2
 \le \mathcal B(f)\sum_e\|D_eu\|_\mu^2
 \le C\mathcal B(f)\left(\max(1,R^2/a)X+\rho_R/a^2\right).
 \tag{5}
```

取 $`a=R^2`$，解二次不等式后对 $`f`$ 取下确界，结合 (3) 即得 (1)。由于 $`\rho_R\le1`$，可取固定 $`b_0`$ 使 $`C(b_0+\sqrt{b_0})\le1/2`$，于是 $`b\le b_0`$ 时可以移项得到开头的 $`\lambda`$ 上界。此处无需 $`f`$ 光滑，也无需 $`b`$ 有本征函数。

取 $`R`$ 为足够大常数乘 $`\log N/\log\log N`$ 后上取整，$`\rho_R`$ 可小于任意预先指定的 $`N^{-p}`$，常数可依赖 $`p`$。若要把根号项也压到 $`b`$，可令 $`R`$ 按 $`N/\min(1,b)`$ 的同一对数尺度选取。固定有限格的 $`b\gt 0`$ 也可用全格密度上下界与乘积 Haar 方差比较得到。

## 2. 真空沿单边的高频尾

在 $`dU`$ 空间中记 $`P_{e,\ell}`$ 为第 $`e`$ 条边的 $`\ell`$ 次球谐投影，$`c_\ell=\ell(\ell+2)/4`$ 为对应的 $`T_e`$ 本征值。用 $`P_{e,\ge\ell}`$ 表示求和投影。接触 $`e`$ 的四个磁面之和 $`V_e`$ 固定其余边后是 $`S^3`$ 上的线性函数，$`\|V_e\|_\infty\le4`$。一次谐波乘 $`\ell`$ 次谐波只有 $`\ell+1,\ell-1`$ 两个次数，这是齐次调和多项式乘坐标后作调和分解的结果。

对任意其余当前坐标 $`z`$，有一致估计

```math
 \|T_e P_{e,\ge\ell}\Omega(\cdot,z)\|_{2,e}
 \le C e^{-c\ell\log\ell}\|\Omega(\cdot,z)\|_{2,e},
 \qquad \|q_e\|_\infty\le C.
 \tag{6}
```

这里 $`2,e`$ 用单边 Haar 概率，尾界取 $`\ell\ge2`$。为保留对 $`z`$ 的一致性，从 $`e^{-tG}1`$ 的路径表示出发，固定其余边的自由路径。提走与该边无关的正标量，剩下单边消息 $`h`$ 从 $`1`$ 开始满足

```math
 \partial_t h=-T_e h+v_t h,\qquad
 v_t(x)=a_t\cdot x,\qquad |a_t|\le4 .
```

按从自由端到当前端的顺序排列外场。记 $`m=\int h\,dU_e`$，$`y_\ell=\|P_{e,\ge\ell}h\|_{2,e}/m`$。单边对数振幅界给 $`y_0\le e^{32/3}`$，且 $`|m'|\le4m`$。由于 $`P_{e,\ge\ell}v_tP_{e,\lt \ell-1}=0`$，对 $`\ell\ge1`$ 有

```math
 y_\ell'\le-(c_\ell-4)y_\ell+4y_{\ell-1},\qquad y_\ell(0)=0 .
```

在范数为零处取右上导数。对 $`\ell`$ 充分大，用积分因子并取时间上确界，得到逐级因子 $`4/(c_\ell-4)\le C/\ell^2`$。从有限个低次数启动，有 $`y_\ell\le C_1 C_2^\ell/(\ell!)^2`$。这个界对外场和时长一致。对其余路径按正权积分，三角不等式给出同一个范数对质量之比的上界。固定有限格后把时间送往无穷，正热半群经标量归一收敛到 $`\Omega`$，故同一尾界适用于 $`\Omega(\cdot,z)`$。

对次数乘 $`c_\ell`$ 再求和即得 (6) 的第一式。单边 $`\ell`$ 次空间维数为 $`(\ell+1)^2`$，投影核对角由齐性恒定，所以 $`\|P_{e,\ell}h\|_\infty\le(\ell+1)\|P_{e,\ell}h\|_{2,e}`$。再乘这个因子求和仍收敛，最后用 $`\inf_e\Omega(\cdot,z)\ge e^{-32/3}\int\Omega(\cdot,z)\,dU_e`$，得到第二式。这里下确界只对该边的取值取。

## 3. 在全格上控制高电谱的总量

若逐边解 $`K\psi`$ 的方程再平方求和，会把 $`\|K\psi\|^2`$ 计入 $`N`$ 次。以下先控制总高频动能，再从总量取回各边平方。此节内积、范数均用 $`dU`$。

### 3.1 降低高频上的动能

在第 $`e`$ 条边的 $`\ell`$ 次空间上定义乘子

```math
 A_e=a_R(\ell),\qquad a_R(\ell)=\tfrac14(\ell-R)_+,\qquad
 Q_R=\sum_e A_e^2 .
```

有 $`A_e^2\le T_e/4`$，且 $`\ell\ge2R`$ 时 $`c_\ell\le C a_R(\ell)^2`$。先证

```math
 K-Q_R\ \succeq\ -\epsilon_R I,\qquad
 0\le\epsilon_R\le C N e^{-cR\log R}.
 \tag{7}
```

考虑辅助算符 $`G'=G-Q_R`$，只用于二次型比较。它的动能仍至少是原来动能的 $`3/4`$，所以在固定有限格上有归一化基态 $`\chi`$，底能记 $`E'`$。这里不用 $`\chi`$ 的正性。删除边 $`e`$ 和接触它的四张面，余下算符记 $`G'_{\bar e}`$，底能为 $`E'_{\bar e}`$。由

```math
 G'=T_e-A_e^2+G'_{\bar e}-V_e
```

和在 $`e`$ 上取常函数、其余边取删除后的基态，得到 $`E'\le E'_{\bar e}`$。这一步用了 $`\int V_e\,dU_e=0`$。于是将 $`G'\chi=E'\chi`$ 投影到 $`\ell_e\ge\ell\ge1`$，有

```math
 \tfrac34 c_\ell\,\|P_{e,\ge\ell}\chi\|
 \le\|P_{e,\ge\ell}V_e\chi\|
 \le4\|P_{e,\ge\ell-1}\chi\|.
```

左边来自 $`G'_{\bar e}-E'\ge0`$，右边再次只用改变一级的性质。迭代给出和第 2 节同阶的阶乘尾界，这次取全格范数。用 $`\chi`$ 试探 $`G`$ 得

```math
 0\le E_0-E'\le\langle\chi,Q_R\chi\rangle
 \le C N e^{-cR\log R}.
```

取 $`\epsilon_R=E_0-E'`$，即 (7)。同一估计还可以控制进入高频的边数算符。令 $`r_0=\lfloor R/2\rfloor`$，则

```math
 M_R=\sum_e P_{e,\ge R}\ \preceq
 \frac{64}{R^2} Q_{r_0}
 \ \preceq\ \frac{64}{R^2}(K+\epsilon_{r_0}I).
 \tag{8}
```

这里 $`r_0`$ 仅为整数截止。下文把常数取得使 $`\rho_R`$ 同时支配 $`\epsilon_R,\epsilon_{r_0}`$ 和 (6) 求和后的误差。

### 3.2 从二次型到平方范数

设 $`H_R=K-Q_R`$。展开双重交换子得到

```math
 \begin{aligned}
 \operatorname{Re}\langle K\psi,Q_R\psi\rangle
 =&\ \|Q_R\psi\|^2+\sum_e\langle A_e\psi,H_R A_e\psi\rangle\\  &+\tfrac12\sum_e\langle\psi,[A_e,[A_e,H_R]]\psi\rangle .
 \end{aligned} \tag{9}
```

中项至少为 $`-\epsilon_R\langle\psi,Q_R\psi\rangle`$。双重交换子只看 $`-V_e`$。在次数 $`\ell,k`$ 之间，它给 $`-V_e`$ 的相应矩阵元乘 $`(a_R(\ell)-a_R(k))^2`$。因 $`|\ell-k|=1`$，这个乘子恰为两次数都至少是 $`R`$ 时的 $`1/16`$，其余为零。故

```math
 [A_e,[A_e,H_R]]
 =-\tfrac1{16} P_{e,\ge R} V_e P_{e,\ge R}.
```

特别地，跨越 $`R-1,R`$ 的一项为零，而跨越 $`R,R+1`$ 的一项保留。由 (7)–(9)，

```math
 \begin{aligned}
 \|Q_R\psi\|^2
 &\le \|K\psi\|\,\|Q_R\psi\|
 +\epsilon_R\langle\psi,(K+\epsilon_R I)\psi\rangle
 +\tfrac18\langle\psi,M_R\psi\rangle ,\\  \|Q_R\psi\|^2
 &\le C\left(\|K\psi\|^2+
 \langle\psi,K\psi\rangle+\rho_R\|\psi\|^2\right)
 \qquad(\rho_R\le1).
 \end{aligned} \tag{10}
```

最后利用所有 $`A_e`$ 可同时对角化，得到

```math
 \sum_e\|P_{e,\ge 2R}T_e\psi\|^2
 \le C\sum_e\|A_e^2\psi\|^2
 \le C\|Q_R\psi\|^2 .
 \tag{11}
```

这些计算先在有限球谐和上进行。固定有限格，$`V`$ 为有界乘法，$`K`$ 与 $`\sum T_e`$ 有同一算符域，球谐和为图范数核心，$`0\le Q_R\le\sum T_e/4`$ 且与总动能对易。于是 (10)–(11) 延拓到整个算符域。

## 4. 单边中心化并还原 $`D_e`$

写 $`\psi=\Omega u`$，$`w_e=\Omega(u-E_eu)`$。因 $`E_eu`$ 与第 $`e`$ 条边无关，

```math
 \mathcal U D_eu=(T_e-q_e)w_e,\qquad
 \sum_e\|w_e\|^2=\mathcal B(u)\le\kappa\mathcal E(u).
```

又 $`\nabla_e w_e=\Omega\nabla_eu+w_e\nabla_e F`$，故

```math
 \sum_e \|T_e^{1/2}w_e\|^2\le C\mathcal E(u),\qquad
 \sum_e\|P_{e,\lt 2R}T_e w_e\|^2\le C R^2\mathcal E(u).
 \tag{12}
```

用 (11) 控制 $`w_e`$ 中来自 $`\psi`$ 的高频。另一部分在单边上只是 $`\Omega`$ 的常数倍，可以把 (6) 的逐条件界乘 $`|E_eu(z)|^2`$ 再对 $`z`$ 积分。由条件期望收缩，

```math
 \sum_e\|P_{e,\ge2R}T_e(\Omega E_eu)\|^2
 \le C e^{-cR\log R}\sum_e\|E_eu\|_\mu^2
 \le \rho_R\|u\|_\mu^2 .
 \tag{13}
```

(6) 还给 $`\sum_e\|q_e w_e\|^2\le C\mathcal E(u)`$。合并 (10)–(13) 得到 (4)，从而完成 (1) 的证明。

体积损失有两个来源。降低高频动能后，基态能的改变量按所有边相加。恢复每个 $`w_e`$ 的高频时，(13) 又将真空尾项逐边相加。即使 $`u=1`$，$`w_e`$ 恒为零，这两处估计仍允许正误差。作为归一化检查，若把磁势暂时置零，$`\Omega=1`$ 且各 $`T_e`$ 对易，直接有 $`\sum_e\|D_eu\|^2\le\|Du\|^2`$。原格证明保留了完整电谱，$`R`$ 只用于不等式。

## 5. 真空方程给的控制与仍需的估计

### 5.1 长程项是局部磁力的一个正交投影

由真空方程和交换关系 $`[K,T_e]=[T_e,V]`$ 得

```math
 \sum_e q_e=V+E_0,\qquad
 Dq_e=\Omega^{-1}[K,T_e]\Omega
 =T_e V-\tfrac12\nabla_e F\cdot\nabla_e V=D_e V.
 \tag{14}
```

右侧的 $`V`$ 可以换成 $`V_e`$，因而逐边一致有界。$`\nabla_e F`$ 仍可依赖所有当前边。对 (14) 求和给 $`DV`$，也检查了符号。

记 $`\Pi_e`$ 为切向量中仅保留第 $`e`$ 条边三个分量的投影，$`v_e=\Pi_e\nabla V`$。在 $`L^2(\mu)`$ 向量场中，$`P`$ 为到梯度闭包的正交投影。任取光滑 $`g`$，由 (14) 得

```math
 \int \nabla g\cdot\nabla q_e\,d\mu
 =4\langle g,D_eV\rangle_\mu
 =\int\nabla g\cdot v_e\,d\mu.
```

因此 $`\nabla q_e=Pv_e`$。令 $`s_e=\nabla q_e-v_e=-(I-P)v_e`$，则 $`s_e`$ 对 $`\mu`$ 无散。对任意固定实数列 $`(a_e)`$，

```math
 \left\|\sum_e a_e \nabla q_e\right\|_\mu^2+
 \left\|\sum_e a_e s_e\right\|_\mu^2
 =\sum_e a_e^2\|v_e\|_\mu^2\le16\sum_e a_e^2 .
 \tag{15}
```

最后用了各 $`v_e`$ 位于互相正交的坐标和 $`|\nabla_e V|\le4`$。这一步同时处理所有边。把 $`a_e`$ 换成依赖构型的函数时，$`P`$ 一般不与乘法交换。

更具体地，在光滑函数上

```math
 [D,D_e]u=\tfrac12 s_e\cdot\nabla u .
 \tag{16}
```

将左边共轭回 Haar 空间得 $`[T_e,V]-[\sum_d T_d,q_e]`$。代入 $`\Omega u`$ 后，无 $`u`$ 导数的部分由 (14) 消失，余下的两项就是 (16)。$`s_e`$ 无散与交换子反对称一致。

直接用带权 Bochner 恒等式会遇到另一种形式的困难。单位三球的 Ricci 曲率为 $`2`$，故

```math
 16\|Du\|_\mu^2
 =\|\nabla^2u\|_\mu^2+2\|\nabla u\|_\mu^2
 -2\int\nabla^2 F(\nabla u,\nabla u)\,d\mu .
```

[路径转动估计式 (6)](../neutral/CURRENT.md)给出 $`\nabla^2F`$ 的下界。这里要从左边控制全 Hessian 平方，需要限制 $`\nabla^2F`$ 的正方向。式 (16) 允许只检验与单边分解有关的部分。

### 5.2 一个足以去掉体积损失的条件

取任意光滑 $`h_e`$ 满足 $`E_eh_e=0`$，取光滑 $`u`$。如果有与体积无关的 $`C_*`$ 使

```math
 \left|\sum_e\int h_e\,s_e\cdot\nabla u\,d\mu\right|
 \le C_* \left(\sum_e\mathcal E(h_e)\right)^{1/2}\mathcal E(u)^{1/2},
 \tag{17}
```

则可去掉 (4) 中的 $`\rho_R`$，且用固定常数替换 $`R^2`$。这里 $`\mathcal E(h_e)`$ 使用全部坐标。这个条件只涉及真空给出的无散场及测试函数的一阶导数。一个更强的检验是逐构型有 $`\sum_e s_e\otimes s_e\preceq C I`$，再用 (3) 的单边版本。式 (15) 只控制固定组合的积分，尚未证明 (17)。

下面给出推论的证明。令 $`z_e=D_eu`$，$`Z(u)=\sum_e\|z_e\|_\mu^2`$，$`A(u)=\sum_e\mathcal E(z_e)`$。由 $`E_ez_e=0`$，有 $`Z(u)\le\kappa A(u)`$。用 (16) 和 (17) 得

```math
 \begin{aligned}
 A(u)
 &=\sum_e\langle z_e,D_e Du\rangle_\mu
   +\tfrac12\sum_e\int z_e\,s_e\cdot\nabla u\,d\mu\\  &\le A(u)^{1/2}
 \left(\mathcal E(Du)^{1/2}+\tfrac12 C_*\mathcal E(u)^{1/2}\right).
 \end{aligned}
```

首项分部积分只用 $`z_e`$ 沿第 $`e`$ 条边的导数。此处出现三阶导数，需再降一阶。取 $`u_t=e^{-t(1+D)}u`$，则

```math
 -\tfrac12\frac{d}{dt}Z(u_t)=
 Z(u_t)+\sum_e\langle D_eu_t,D_e D u_t\rangle_\mu
 \le C\left(\mathcal E(Du_t)+\mathcal E(u_t)\right).
```

对 $`t`$ 从零积到无穷，$`Z(u_t)`$ 趋零。谱参数 $`x\ge0`$ 对应的右侧积分权重为 $`(x^3+x)/(2(1+x))\le(x^2+x)/2`$。于是

```math
 \sum_e\|D_eu\|_\mu^2
 \le C\big(\|Du\|_\mu^2+\mathcal E(u)\big).
 \tag{18}
```

先用 $`D`$ 的有限个本征函数作线性组合，再按图范数延拓即可。回到 (5) 的第一步，取 $`a=1`$ 并用 (18)，得 $`\lambda/(1+\lambda)\le C b`$，故 $`b`$ 充分小时有 $`\lambda\le 2Cb`$。这个条件推论无需假定任一物理谱隙。

## 6. 非局域势的检验例

这一节只检查证明需要哪些假设。保留同一个周期格、连续群、规范约束与中心字符，另选非局域势。例子同时有一致的单边密度比和 (6) 形式的单边阶乘尾，却满足

```math
 \widetilde b\asymp\left(\frac{\log\log L}{\log L}\right)^2,\qquad
 \widetilde\lambda\asymp1 .
```

所以仅靠上述真空单边性质不能把 (1) 中的体积依赖去掉。例子不决定原磁势的最优比较尺度。

### 6.1 两个乘积振幅

取 $`n=L^2`$ 条沿 $`x`$ 方向环绕的直线，各自有 $`L`$ 条边。令 $`H_i`$ 为第 $`i`$ 条直线的有序乘积，$`\tfrac12\operatorname{Tr}H_i=\cos\theta_i`$，$`0\le\theta_i\le\pi`$。取奇数 $`k\ge3`$ 满足 $`k\sim(\log L)/(4\log\log L)`$，并令

```math
 z_i=\cos(k\theta_i),\qquad
 M=nt^2=\log L+2\log k+\tfrac12\log\log L,
```

```math
 a(z)=\operatorname{artanh}(tz),\qquad
 A=\sum_i a(z_i),\qquad R_0=\prod_i(1-t^2z_i^2).
```

下文只取 $`L`$ 充分大使 $`0\lt t\lt 1/2`$。$`z_i`$ 是半迹的多项式。在乘积 Haar 律下，各 $`H_i`$ 独立 Haar，固定一条直线中除任一边外的所有边时，该直线乘积仍为 Haar。其径向概率为 $`(2/\pi)\sin^2\theta\,d\theta`$。对 $`j\ge1`$，$`\cos(jk\theta)`$ 的积分为零，故 $`z`$ 的分布等于均匀角的余弦分布，特别地 $`\mathbb E z=0`$，$`\mathbb E z^2=1/2`$。

定义

```math
 \begin{aligned}
 \widetilde\Omega
 &=\frac{\prod_i(1+t z_i)+\prod_i(1-t z_i)}{2\sqrt Z}
 =\frac{\sqrt{R_0}\cosh A}{\sqrt Z},\\  m_s&=\mathbb E_z[(1-t^2 z^2)e^{2s a(z)}],\qquad
 Z=\tfrac12(m_1^n+m_0^n),\qquad
 Z_*=\frac{Z}{m_0^n}.
 \end{aligned}
```

因 $`m_{-1}=m_1=1+t^2/2`$，$`m_0=1-t^2/2`$，这是正归一振幅。用 $`nt^4=o(1)`$ 展开对数得到 $`Z_*\asymp e^M\asymp L k^2\sqrt M`$。它规范不变，沿 $`x`$ 的中心翻转将所有 $`z_i`$ 同时变号，交换两个乘积，另外两向的中心翻转无作用。

在单条 $`x`$ 边上固定其余当前坐标，$`\widetilde\Omega`$ 的形式为 $`c_0(1+\alpha z_i)`$，$`c_0\gt 0`$，$`|\alpha|\le t`$。其余方向为常数。单边条件密度比至多 $`((1+t)/(1-t))^2`$。若以 $`\chi_\ell(\theta)=\sin((\ell+1)\theta)/\sin\theta`$ 记 $`SU(2)`$ 角色，则

```math
 2\cos(k\theta)=\chi_k(\theta)-\chi_{k-2}(\theta).
```

两项分别为 $`k,k-2`$ 次球谐。固定同一直线其余边只造成左右平移。由 $`\log(1/t)\sim4 k\log k`$，对每个固定 $`d`$ 都有 $`k^d t\le C_d/(k!)^2`$，故 (6) 的两个估计均成立。每个固定阶的单边对数导数也一致有界，可从角色是次数 $`\ell`$ 的对称张量表示之迹、每次沿单位群方向求导至多多出 $`O(\ell)`$ 因子直接得到。

取 $`\widetilde V=(\sum_e T_e\widetilde\Omega)/\widetilde\Omega`$，真空变换 (2) 保证 $`\widetilde\Omega`$ 是 $`\sum_e T_e-\widetilde V`$ 的零能基态。这个势耦合任意远的两条直线。可将其余直线都取 $`\theta=\pi/2`$，此时 $`z=Tz=0`$，$`T`$ 为直线乘积上的 $`-\Delta/4`$。在余下两条直线 $`i,j`$ 上有

```math
 \widetilde V
 =L t^2\,\frac{(Tz_i) z_j+z_i(Tz_j)}{1+t^2 z_i z_j}.
```

若其中一个角为 $`\pi/2`$，它为零。两个角都为零时 $`Tz(0)=3k^2/4`$，故混合有限差分非零。这一步明确了和原格局域磁势的差别。

### 6.2 过渡区的概率与两种上界

令 $`\widetilde\mu=\widetilde\Omega^2dU`$，定义一族直线之间独立的概率测度

```math
 d\nu_s=\frac{R_0e^{2sA}}{m_s^n}\,dU,\qquad -1\le s\le1 .
```

在 $`\nu_0`$ 下，$`A`$ 是 $`n`$ 个独立对称变量之和，各项绝对值至多 $`Ct`$，方差至少 $`ct^2`$。有

```math
 \sup_{b_0\in\mathbb R}\nu_0\{|A-b_0|\le1\}
 \le C M^{-1/2},\qquad
 \nu_0(e^{-|A|})\le C M^{-1/2}.
 \tag{19}
```

事实上，$`|\xi|\le1`$ 时，单项特征函数为余弦均值，在 $`t`$ 充分小时非负，且由 $`1-\cos y\ge c y^2`$ 在 $`|y|\le1`$ 上成立而至多为 $`e^{-ct^2\xi^2}`$。将 $`A-b_0`$ 代入

```math
 \left(\frac{\sin(y/2)}{y/2}\right)^2
 =\int_{-1}^1(1-|\xi|)e^{i\xi y}\,d\xi
```

并取均值。左边在 $`|y|\le1`$ 有正下界，右边绝对值至多 $`\int_{-1}^1 e^{-c M\xi^2}d\xi`$，得到第一式。按单位区间加权求和得到第二式。

取 $`f=\tanh A`$，它属于物理 $`100`$ 空间。直接有

```math
 \|f\|_{\widetilde\mu}^2=1-\frac1{Z_*},\qquad
 \widetilde\mu(\operatorname{sech}^4 A)
 =Z_*^{-1}\nu_0(\operatorname{sech}^2 A)
 \le\frac{C}{Z_*\sqrt M}.
```

改变一条 $`x`$ 边至多改变 $`A`$ 一个 $`C t`$ 大小的量。由 $`\cosh(A+h)\ge e^{-|h|}\cosh A`$，相应 $`f`$ 的改变至多 $`Ct\,\operatorname{sech}^2 A`$。另一方面 $`|\nabla_e z_i|\le k`$，给出 $`|\nabla_e f|\le Ctk\,\operatorname{sech}^2 A`$。其他边不影响它。条件方差可用同一条件下两次独立取值之差的平方均值除以二表示，故

```math
 \widetilde b\le\frac{C L M}{Z_*\sqrt M}\le\frac{C}{k^2},
 \qquad
 \widetilde\lambda\le\frac{C L M k^2}{Z_*\sqrt M}\le C .
 \tag{20}
```

### 6.3 连续动能仍有一致正隙

利用分解

```math
 \widetilde\mu=\frac{m_1^n(\nu_1+\nu_{-1})+2m_0^n\nu_0}{4Z}.
 \tag{21}
```

每个 $`\nu_s`$ 沿不同直线为乘积，切向边独立 Haar。整条直线相对乘积 Haar 的密度为

```math
 g_s(z)=\frac{(1-t^2 z^2)e^{2s a(z)}}{m_s},
```

它有与 $`L,s`$ 无关的正常数上下界。故在每个分量内，可以先跨直线用乘积方差不等式，再在一条直线内与乘积 Haar 比较。写 $`\widetilde E_e`$ 为 $`\widetilde\mu`$ 下的条件期望。对任意光滑 $`u`$ 定义

```math
 H_B(u)=\left(\sum_e|u-\widetilde E_eu|^2\right)^{1/2},
 \qquad H_D(u)=|\nabla u|.
```

对 $`H=H_B,H_D`$ 分别有

```math
 \operatorname{Var}_{\nu_s}u\le C\nu_s(H(u)^2).
 \tag{22}
```

对 $`H_B`$，在乘积 Haar 的单边方差中允许用任意不看该边的函数作常数试探，所以可用 $`\widetilde E_eu`$。对 $`H_D`$，用单边 Haar 的 Poincaré 不等式。密度比较仅在一条直线内各用一次上下界。

还要控制 (21) 各分量均值的差。下面两个一阶估计共用同一族 $`\nu_s`$，

```math
 \left|\partial_s\nu_s(u)\right|
 \le C t\sqrt{\frac nL}\,\nu_s(H_B(u)),\qquad
 \left|\partial_s\nu_s(u)\right|
 \le \frac{C t}{k}\sqrt{\frac nL}\,\nu_s(H_D(u)).
 \tag{23}
```

确实，令 $`\bar a_s=\nu_s(a(z_i))`$，有

```math
 \partial_s\nu_s(u)=2\sum_i\nu_s\big((a(z_i)-\bar a_s)u\big).
```

固定第 $`i`$ 条直线上任意一条边 $`e`$ 以外的所有边，$`z_i`$ 的条件律是 $`g_s`$ 倾斜的余弦分布。故可用 $`u-\widetilde E_eu`$ 替换 $`u`$。在每条直线的 $`L`$ 条边上平均，再对 $`nL`$ 条边用 Cauchy 不等式和 $`|a-\bar a_s|\le Ct`$，得到 (23) 的第一式。

第二式要多得 $`1/k`$。固定同样的补集，单边用 $`H_i`$ 作坐标，这是等距换元。设

```math
 h_s(\theta)=\big(a(\cos(k\theta))-\bar a_s\big)g_s(\cos(k\theta)),
 \quad
 p_s(\theta)=\frac{\int_0^\theta \sin^2 r\,h_s(r)\,dr}{\sin^2\theta}.
```

$`h_s`$ 的 Haar 均值为零，其对无权角度的一个周期均值也为零，因为两种角度平均对 $`\cos(k\theta)`$ 给出同一余弦分布。故 $`\|h_s\|_\infty\le Ct`$，它的无权原函数从任一点积分到另一点都至多为 $`Ct/k`$ 的绝对值。在 $`[0,\pi/2]`$ 上对分子分部积分，利用 $`\sin^2 r`$ 单调增加，得 $`|p_s|\le Ct/k`$。在另一半区间，由带权总积分为零改从 $`\pi`$ 积分，同样成立。

因此径向向量场 $`p_s\partial_\theta`$ 的散度为 $`h_s`$，极点处的边界项为零。分部积分并用 $`g_s`$ 的正下界，有

```math
 \big|\nu_s((a(z_i)-\bar a_s)u)\big|
 \le (Ct/k)\nu_s(|\nabla_eu|).
```

再平均直线内的边并对所有边用 Cauchy 不等式，得到 (23) 第二式。

### 6.4 均值之差的积分及尺度核对

要保留过渡区的概率因子，先对 $`s`$ 积分再对构型作平方估计。令

```math
 J(U)=\int_{-1}^1\frac{d\nu_s}{d\widetilde\mu}(U)\,ds,\qquad
 \frac{d\nu_s}{d\widetilde\mu}
 =Z_*\left(\frac{m_0}{m_s}\right)^n
   \frac{e^{2sA}}{\cosh^2 A}.
```

由对称性及 $`\cosh y\ge1+y^2/2`$，$`m_s/m_0\ge1+ct^2s^2`$，于是 $`(m_0/m_s)^n\le e^{-c' M s^2}`$。特别有

```math
 \widetilde\mu(J^2)\le C Z_* M^{-3/2}.
 \tag{24}
```

为证此式，把 $`J`$ 分为 $`|s|\le1/4`$ 和 $`|s|\gt 1/4`$ 的两部分。在前一段，积分至多 $`C Z_* M^{-1/2} e^{|A|/2}/\cosh^2 A`$。平方后用 $`d\widetilde\mu=Z_*^{-1}\cosh^2 A\,d\nu_0`$，余下的期望由 (19) 控制，

```math
 \frac{C Z_*}{M}\,\nu_0\left(\frac{e^{|A|}}{\cosh^2 A}\right)
 \le C Z_* M^{-3/2}.
```

在后一段，因 $`e^{2sA}/\cosh^2 A\le4`$，密度比至多 $`C Z_* e^{-c''M}`$。这部分积分的 $`L^1(\widetilde\mu)`$ 范数至多 $`2`$，故平方积分也至多 $`C Z_* e^{-c''M}`$。两段合并得 (24)。

任取 $`s_1,s_2\in[-1,1]`$，用 (23) 后对 $`\widetilde\mu`$ 施 Cauchy 不等式，得到

```math
 \begin{aligned}
 |\nu_{s_1}(u)-\nu_{s_2}(u)|^2
 &\le\frac{C Z_*}{L\sqrt M}\,\widetilde\mu(H_B(u)^2),\\  |\nu_{s_1}(u)-\nu_{s_2}(u)|^2
 &\le\frac{C Z_*}{Lk^2\sqrt M}\,\widetilde\mu(H_D(u)^2).
 \end{aligned}
```

(21) 的总方差等于分量内方差的加权平均与分量均值的方差之和。把 (22) 和这两个界代入，再用 $`Z_*\asymp L k^2\sqrt M`$，得

```math
 \operatorname{Var}_{\widetilde\mu}u
 \le C k^2\widetilde{\mathcal B}(u),\qquad
 \operatorname{Var}_{\widetilde\mu}u
 \le C\widetilde{\mathcal E}(u).
```

第一式在 $`L^2`$ 上按稠密性延拓，第二式延拓到形式域。它们对全空间成立，特别对零均值的 $`100`$ 函数成立。结合 (20) 就得到本节开头的两个同阶估计。过渡区内一次热浴只改变大小为 $`O(t)`$ 的一项，连续导数却能读到这项上频率为 $`k`$ 的振荡，两种代价相差 $`k^2`$。

## 7. 结论的范围

[有限核验](reverse.py)在单面字符基上用有理数逐列检查双重交换子。每条边的球谐次数相同，面半迹在两个相邻次数之间的矩阵元是 $`1/2`$。另用径向 Haar 权的 Fourier 常数项检查第 6 节的奇频率矩和两分量归一化。见[输出](reverse.txt)。有限核验不代替全格的高频尾和过渡区估计。

对原格，已证的是 (1) 和 (4)，以及无散场的恒等式 (14)–(16)。若要从任意速率的 $`b\to0`$ 得到 $`\lambda\to0`$，一个具体缺口是 (17) 中依赖构型的系数。第 6 节说明即使真空在每条边上都有阶乘尾，仍需进一步使用原磁势的结构。它没有在均匀 $`r=1`$ 模型内构造反例。关于从逐份历史的符号得到全格当前函数，(1) 可在已有该函数且总代价满足速率要求时使用，尚未从 $`J_L\to0`$ 推出这一步。
