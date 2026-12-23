> 公式显示修订版；[原始研究文档](../../../../legacy/note_20261119/audit_tail_dual.md) 保持字节不变。仅调整 Markdown 数学定界符及相对链接。

# 电窗口、两能级对偶与总能预算的独立审计

本稿为 2026 年 11 月 19 日论文式 note 的证明补篇。审查对象为三空间维、周期边长 $`L\ge6`$、$`W_p=\operatorname{Tr}U_p/2`$ 的原 Hamiltonian。记 $`n=3L^3`$，物理能量均除以 $`\kappa`$。以下证明在完整电表示中进行，最终的有限压缩只是一个被明确控制的步骤。

本次未发现需要修改两组 $`L=6`$ 数值的错误。需要在论文中写清的三点是环境能量比较的所在空间、两分支必须先构造两能级和下界、以及完整算符正性与受限对偶求解的不同职责。末节给出不导入原生成器的有理重算结果。

## 1. 环境比较与整个低能谱投影的尾

令 $`\mathcal H^{\rm kin}=L^2(SU(2)^{\mathcal E})`$，物理空间是每个顶点规范群的共同不变子空间。有限连通紧群乘积上的电算符 $`h`$ 有紧预解，磁势有界。严格正的热核保证 $`G=h-r\sum_pW_p`$ 的基态唯一且可取严格正。规范变换保持 Hamiltonian 和正性，所以此基态规范不变。因此运动学空间底与物理空间底相同，均记为 $`E_0`$。

固定一条边 $`e`$，设
```math
 V_e=\sum_{p\ni e}W_p,\qquad G_e^{(0)}=G+rV_e=C_e+H_e^{\rm env}.
```
三维立方格每边属于四张面，故 $`\|V_e\|\le4`$。环境 Hamiltonian 作用于其余边。对任意归一化环境向量 $`\xi`$，将它张量上该边 Haar 常数态 $`1_e`$。相邻磁项对这一边的 Haar 积分为零，因此
```math
 E_0\le\langle1_e\otimes\xi,G(1_e\otimes\xi)\rangle
       =\langle\xi,H_e^{\rm env}\xi\rangle.
```
这一步允许 $`\xi`$ 是任意运动学环境态。$`1_e\otimes\xi`$ 一般不满足顶点 Gauss 约束；前面证明的两个空间基态能相同正是使比较合法的原因。故作为环境空间的形式不等式，$`H_e^{\rm env}\ge E_0I`$。

为避免把自旋和阈值混用，以下用整数 $`q=2j_e`$，写
```math
 c_q=\frac{q(q+2)}4,\qquad Q_{e,q}=\mathbf1_{\{2j_e\ge q\}},\qquad Q_{e,0}=I.
```
这些投影与 Gauss 约束、$`G_e^{(0)}`$ 对易。设
```math
 \Pi_D=\mathbf1_{[E_0,E_0+D]}(G)\big|_{\mathcal H^{\rm phys}},\qquad
 K_D=(G-E_0)\big|_{\operatorname{Ran}\Pi_D},\quad 0\le K_D\le D.
```
令 $`X_q=Q_{e,q}\Pi_D`$，并将 $`G_e^{(0)}-E_0`$ 限制在 $`Q_{e,q}`$ 的物理像上，得到自伴算符 $`A_q\ge c_qI`$。直接由 $`G=G_e^{(0)}-rV_e`$ 有
```math
 A_qX_q-X_qK_D=rQ_{e,q}V_e\Pi_D
              =rQ_{e,q}V_eQ_{e,q-1}\Pi_D.                 \tag{1}
```
最后一个等号使用 fundamental 磁项只会把整数标签 $`q`$ 改变一单位，保留了全部相邻磁项和高电能方向。当 $`c_q>D`$ 时，方程由强算符积分
```math
 X_q=\int_0^\infty e^{-tA_q}
       (rQ_{e,q}V_eQ_{e,q-1}\Pi_D)e^{tK_D}\,dt
```
求解，因而
```math
 \|X_q\|\le\frac{4r}{c_q-D}\|Q_{e,q-1}\Pi_D\|.          \tag{2}
```
这里的积分范数收敛，且不含 $`\operatorname{rank}\Pi_D`$。逐阶取
```math
 t_0(D)=1,\qquad
 t_q(D)=\begin{cases}
 1,&c_q\le D,\\
 \min\{1,4rt_{q-1}(D)/(c_q-D)\},&c_q>D,
 \end{cases}
```
即可得到 $`\|Q_{e,q}\Pi_D\|\le t_q(D)`$。由于比较只用四个相邻磁项，这些单边常数与总体积无关。

对真空单独取 $`D=0`$。不使用 $`\min\{1,\cdot\}`$ 仍得到有效上界
```math
 f_q=\prod_{b=1}^q\frac{4r}{c_b}
     =\frac{2(16r)^q}{q!(q+2)!},\qquad
 \|Q_{e,q}\Omega\|\le f_q.                              \tag{3}
```
这证明的是整条单边电表示尾的向量范数，而非只控制一阶平均电能。

## 2. 全电窗与完整窗间耦合

令
```math
 P_N=\prod_{e\in\mathcal E}(I-Q_{e,N+1}),\qquad Q_N=I-P_N,\qquad
 A_N=P_NGP_N\big|_{\operatorname{Ran}P_N\cap\mathcal H^{\rm phys}}.
```
$`P_N`$ 保持 Gauss 约束，并有有限秩。由于不同边的标签投影对易，
```math
 Q_N\le\sum_eQ_{e,N+1},\qquad
 \|Q_N\Pi_D\|^2\le n,t_{N+1}(D)^2.                    \tag{4}
```

电项与 $`P_N`$ 对易，所以全部窗间耦合均由磁项产生。对每个面 $`p`$，定义对角投影 $`D_p`$ 选取至少有一条超窗边、且所有超窗边都位于 $`p`$ 中的电标签。于是
```math
 P_NW_pQ_N=P_NW_pD_p,\qquad \sum_pD_p\le4I.
```
第二式可逐个电标签验证。任取其中一条超窗边，所有可能修复该标签的面都必须含这条边，而它只属于四张面。对任意向量 $`v`$，
```math
 \left\|\sum_pP_NW_pD_pv\right\|^2
 \le n\sum_p\|D_pv\|^2\le4n\|v\|^2.
```
因此
```math
 b_N:=\|P_NGQ_N\|\le2r\sqrt n.                         \tag{5}
```
这条界覆盖整个窗外空间。实际返回窗内还要求超窗幅度可以由一次 fundamental 融合修复；忽略这个附加限制只会使界更宽。

## 3. 压缩误差的 min–max 证明

设 $`K=G-E_0`$，$`V`$ 是 $`G`$ 的一个低能不变子空间，且 $`0\le K|_V\le D`$、$`\|Q_N|_V\|\le u<1`$。对单位向量 $`v\in V`$，有 $`w=P_Nv\ne0`$，并且
```math
 \langle w,Kw\rangle
 =\langle v,Kv\rangle-\langle Q_Nv,Kv\rangle
                           -\langle P_Nv,KQ_Nv\rangle.
```
$`Kv\in V`$ 给出
```math
 |\langle Q_Nv,Kv\rangle|
 =|\langle Q_Nv,Q_NKv\rangle|\le Du^2,\qquad
 |\langle P_Nv,KQ_Nv\rangle|\le b_Nu.
```
若 $`\langle v,Kv\rangle\le\lambda\le D`$，则
```math
 \frac{\langle w,Kw\rangle}{\|w\|^2}
 \le\lambda+\frac{2Du^2+b_Nu}{1-u^2}.                  \tag{6}
```
因为 $`P_N`$ 在 $`V`$ 上单射，可以将整个低能子空间代入 min–max。记原来的前两级为 $`E_0,E_1`$，压缩前两级为 $`a_0,a_1`$，便得到
```math
 E_0\le a_0\le E_0+\epsilon_0,\qquad
 E_1\le a_1\le E_1+\epsilon_1\quad\hbox{若 }E_1-E_0\le\Lambda,
```
其中记 $`f=f_{N+1}`$、$`t=t_{N+1}(\Lambda)`$，
```math
 \epsilon_0=\frac{2rnf}{1-nf^2},\qquad
 \epsilon_1=\frac{2\Lambda nt^2+2rnt}{1-nt^2}.           \tag{7}
```
真空单独使用 $`D=0`$，低能子空间使用 $`D=\Lambda`$。必须分别验证 $`nf^2<1`$ 与 $`nt^2<1`$。对本文 $`\Lambda=4`$，式 (7) 就是原记录中的 $`8nt^2`$ 公式。所有有关 $`G`$ 的二次型在这些向量上合法，因为低能谱子空间属于 $`\operatorname{Dom}G`$，$`P_N`$ 的有限 Peter–Weyl 像属于同一定义域。

## 4. 原两能级下界为何有两个分支

假定已经给出有限压缩的下界
```math
 s_A\le a_0+a_1,\qquad \ell_A\le a_0,
```
及原 Hamiltonian 的合法归一化试探态上界 $`U\ge E_0`$。式 (7) 先给
```math
 E_0\ge\ell_A-\epsilon_0,\qquad
 d_0:=U-\ell_A+\epsilon_0\ge U-E_0\ge0.                \tag{8}
```
定义真正的原两能级和下界
```math
 s_L=\min\{s_A-\epsilon_0-\epsilon_1,
              2(\ell_A-\epsilon_0)+\Lambda\}.           \tag{9}
```
若 $`\Delta:=E_1-E_0\le\Lambda`$，式 (7) 说明第一支不超过 $`E_0+E_1`$。若 $`\Delta>\Lambda`$，式 (8) 说明第二支不超过 $`2E_0+\Lambda<E_0+E_1`$。于是无需预先知道 gap 属于哪一支就有
```math
 s_L\le E_0+E_1,\qquad
 B_L=s_L-2U
 =\min\{s_A-2U-\epsilon_0-\epsilon_1,\Lambda-2d_0\}
 \le\Delta.                                            \tag{10}
```
写出式 (9) 能解释 $`2d_0`$ 的来源。若只把式 (10) 的第二支换成 $`\Lambda`$，仍可得到一个 gap 下界，但 $`2U+B_L`$ 将失去原两能级和下界的保证。本项目要求 $`s_L`$ 本身有效，故保留现有公式。

进一步有准确误差恒等式
```math
 \Delta-B_L=(E_0+E_1-s_L)+2(U-E_0),
```
两项都非负。对总体积一致的下界，必须使两个总能误差的和有一致上界，按能量密度控制不能替代此要求。

## 5. 全局占据约束与秩一对偶

有限物理窗维数至少为二时，Ky Fan 原问题为
```math
 a_0+a_1=\min\{\operatorname{Tr}(A_N\Gamma):
 0\preceq\Gamma\preceq I,\ \operatorname{Tr}\Gamma=2\}.
```
取归一化物理向量 $`\phi\in\operatorname{Ran}P_N`$ 及 $`u\ge0`$。若
```math
 A_N+uP_\phi\succeq yI,\qquad P_\phi=|\phi\rangle\langle\phi|,
```
则每个原问题可行 $`\Gamma`$ 满足
```math
 \operatorname{Tr}(A_N\Gamma)
 \ge2y-u\operatorname{Tr}(P_\phi\Gamma)
 \ge2y-u.
```
因此 $`s_A=2y-u`$ 是合法两能级和下界。$`\Gamma\preceq I`$ 与 $`P_\phi`$ 的全系统秩一性质使该步骤只支付一次迹。完整算符不等式可以通过解析形式估计证明，无需在计算机中展开全部矩阵元；其数学结论与逐矩阵元检验同样作用于所有窗内物理方向。但这是一个构造得到的对偶可行点，不能据此声称已优化过完整 SDP。

## 6. 归一化 Taylor 真空及统一总能预算

设实值、规范不变、去 Haar 常数的有限多项式 $`F_M`$ 已构造，定义
```math
 J_M=(\nabla-\nabla F_M)^*(\nabla-\nabla F_M),\qquad
 P_M=\frac{|e^{F_M}\rangle\langle e^{F_M}|}{\|e^{F_M}\|_2^2}.
```
本节的两个解析输入为
```math
 J_M\ge\tau(I-P_M),\qquad
 \|G-J_M-c_M I\|\le\eta,\qquad 0<\eta\le1,\quad0<\tau\le3.      \tag{11}
```
前者须由完整补空间的谱证明提供，后者必须是总算符范数。递推给每个 $`f_j`$ 的边自旋整数标签至多 $`j`$，且 $`c_M=-\int|\nabla F_M|^2`$。

若 $`\|F_M\|_\infty,\|\nabla F_M\|_\infty\le S`$，令 $`s=\lceil S\rceil`$，取
```math
 J\ge6s+16,\qquad 2^{2s-J}\le\eta,\qquad
 2^{2+2s-2J}\le\eta,\qquad p=T_J(F_M)=\sum_{b=0}^J F_M^b/b!.
```
$`\int F_M=0`$ 使 $`\|e^{F_M}\|_2\ge1`$。由阶乘下界及 $`e<3`$，
```math
 \delta:=\|p-e^{F_M}\|_2
 \le e^S\frac{S^{J+1}}{(J+1)!}
 \le2^{2s-J-1}\le\eta/2.
```
故 $`\|p\|_2\ge1/2`$，$`\phi=p/\|p\|_2`$ 定义良好，归一化向量的三角不等式给
```math
 \|P_\phi-P_M\|\le2\delta\le\eta.
```
同时
```math
 (\nabla-\nabla F_M)p=-\frac{F_M^J}{J!}\nabla F_M,\qquad
 \frac{S^{J+1}}{J!}\le s2^{-J}\le2^{s-J}.
```
因此 $`\langle\phi,J_M\phi\rangle\le2^{2+2s-2J}\le\eta`$。取 $`N\ge MJ`$ 则 $`\phi`$ 全部落在物理电窗中，其原模型试探能为
```math
 U=\langle\phi,G\phi\rangle\le c_M+2\eta.              \tag{12}
```

设置
```math
 \ell_A=c_M-\eta,\qquad u=\tau,\qquad
 y=c_M+\tau-(2+\tau)\eta,\qquad s_A=2y-\tau.
```
由式 (11) 和投影误差，
```math
 G+\tau P_\phi\ge[c_M+\tau-(1+\tau)\eta]I
                 =(y+\eta)I.                          \tag{13}
```
压缩保留式 (13)。再将 $`N`$ 增大至 $`\epsilon_0,\epsilon_1\le\eta`$，式 (8)、(12) 给 $`d_0\le4\eta`$，式 (10) 给
```math
 B_L\ge\min\{\tau-(10+2\tau)\eta,\ 4-8\eta\}
       \ge\tau-16\eta.                                 \tag{14}
```
式 (13) 特意保留了一份 $`\eta`$ 正裕量。所有损失都已按总能量支付。

在旧的 Catalan 主控有效区 $`\rho=128r/3<1`$，有
```math
 p_*=\frac{16r}{1-\rho},\qquad
 \|G-J_M-c_M\|\le np_*\rho^M,\qquad S=np_*.
```
这是因为残差中不超过 $`M`$ 阶的非恒定项由递推抵消，剩余各阶的带根绝对范数由 Catalan 正系数尾控制，去掉根至多乘 $`n`$。选 $`M`$ 使 $`np_*\rho^M\le\eta`$ 给 $`M=O(\log(n/\eta))`$。固定 $`r,\eta`$ 时 $`J=O(n)`$、$`N=O(n\log n)`$。这些是窗口参数的增长，完整物理矩阵维数仍可能极大。

对于扩域的 $`r\le3/100`$，旧 $`\rho<1`$ 条件不成立。应单独使用 $`r'=601/20000`$、$`b'=49/100`$ 的已证根范数和
```math
 \|G-J_M-c_M\|\le\tfrac32n(b')^2(r/r')^{M+1},\qquad
 S=\tfrac32nb'.
```
其余 Taylor、有限窗、对偶步骤完全复用。不得把旧 $`p_*`$ 代入该端点。

## 7. 已实际求解的低阶受限对偶

令 $`\alpha=r/3`$、$`F_1=\alpha W`$、$`p=1+\alpha W+\alpha^2W^2/2`$。恒等式 $`hW=3W`$ 给
```math
 G=J_{F_1}-\alpha^2\Gamma(W,W),\qquad
 0\le\alpha^2\Gamma(W,W)\le\nu I,\quad\nu=4n\alpha^2.
```
每条边四张面的梯度各不超过 $`1/2`$，因而每边的 $`|\nabla_eW|^2`$ 至多为 4。全正能空间的相对漂移界给母算符 gap $`\tau_1=3-32r`$。

在 $`L\ge6`$，至五阶的中心筛选和单面 Haar 矩给
```math
 M_1=M_3=M_5=0,\qquad M_2=\frac n4,\qquad
 M_4=\frac{3n^2-n}{16}.
```
$`M_4`$ 中只有单面四次和两面各两次的项，后者每对给 $`1/16`$。因此
```math
 Z=\|p\|_2^2=1+2\alpha^2M_2+\alpha^4M_4/4,\qquad
 U=\frac{(3\alpha^2-2r\alpha)M_2+(\alpha^4-r\alpha^3)M_4}{Z}.     \tag{15}
```
动能计算使用分部积分 $`\int W^a\Gamma(W,W)=3M_{a+2}/(a+1)`$。

设 $`S=n\alpha`$。利用 $`\|F_1^3\|_2\le S\alpha^2\sqrt{M_4}`$ 估计指数的三阶余项，得到
```math
 \|P_\phi-P_{F_1}\|\le\zeta,\qquad
 \zeta=\min\left\{1,
 3^{\lceil S\rceil}S\alpha^2\frac{\lfloor\sqrt{3n^2-n}\rfloor+1}{12}\right\}.
```
对任何 $`0\le u\le\tau_1`$，
```math
 G+uP_\phi\ge[u(1-\zeta)-\nu]I.
```
所以 $`\ell_A=-\nu`$，并可准确求解两变量受限对偶
```math
 \max(2y-u),\qquad0\le u\le\tau_1,\qquad
 y\le u(1-\zeta)-\nu-r^4.                              \tag{16}
```
目标沿可行上边界的斜率是 $`1-2\zeta`$，从而最优 $`u`$ 为 $`\tau_1`$ 或 0。该判断使用准确有理数，原始三个标量约束的违反量为零。此处的 $`r^4`$ 是留出的正裕量。式 (16) 的完整算符正性来自其上方的解析不等式。

下表为此次不导入生成器的重算。小数用于阅读，准确分数保留在原 JSON 和验证记录中。

| 参数或结果 | $`r=1/2500`$ | $`r=1/1800`$ |
|---|---:|---:|
| $`L,N,\Lambda`$ | $`6,6,4`$ | $`6,6,4`$ |
| $`s_A`$ | 2.987105263647488 | 2.982037553424592288 |
| $`\ell_A`$ | $`-0.00004608`$ | $`-0.000088888888888889`$ |
| $`U`$ | $`-0.000008639999974346428`$ | $`-0.000016666666571022256`$ |
| $`\epsilon_0`$ | $`2.4932236458\cdot10^{-25}`$ | $`3.4522422684\cdot10^{-24}`$ |
| $`\epsilon_1`$ | $`3.8044638749\cdot10^{-15}`$ | $`1.9662148985\cdot10^{-14}`$ |
| $`d_0`$ | 0.000037440000025653572 | 0.000072222222317866632 |
| $`B_L`$ | 2.987122543647432888 | 2.982070886757714670 |

独立程序 verify_dual_entries.py 从 Haar 矩、阶乘闭式和有限谱窗递推分别重算了全部字段，单独验证两个分母、三条标量约束、受限最优值、两分支和 $`r^4`$ 误差预算。Python 优化模式也保留全部显式异常检查。输出保存为 dual_entries_rechecked.json。

这些数据实证的是两变量受限对偶。全体积高阶规则则给可生成的 $`F_M,T_J(F_M),N,c_M,U,y,u`$ 及误差证明，现有大尺寸记录主要列出阶数和预算，尚未展开其高阶 $`U`$ 与全矩阵。论文应在陈述各表格时说明这一差别。
