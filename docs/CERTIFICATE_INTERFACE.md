# 原全格两能级证书的接口

[研究总览](../RESEARCH_PLAN.md) · [证明状态](PROOF_STATUS.md) · [准确数据](../results/finite_certificates.json)

## 1. 物理空间和有限电窗口

主线使用三空间维周期立方格，$`W_p=\mathrm{Tr}(U_p)/2`$，电能为 $`j(j+1)`$。令

```math
\mathcal H_L=\left[L^2(SU(2)^{\mathcal E_L})\right]^{SU(2)^{\mathcal V_L}},\qquad
P_N=\prod_e\mathbf1_{\{2j_e\le N\}},\qquad A=P_NG_LP_N.
```

所有电投影与规范群对易。窗口保留给定电标签的全部交织子和绕行扇区。完整空间的谱隙不能由孤立中性 patch 的谱隙代替。

## 2. 整个低能谱投影的尾

对三维中一条边移去四个相邻磁项，可将辅助算符写成 $`C_e+H_e^{\mathrm{env}}`$。环境能下界的比较先在运动学空间做；需要使用完整基态唯一正性及其规范不变性，才能识别运动学和物理基态能。原始证明见 [note 的压缩部分](../legacy/note_20261119/source/certificates.tex)。

设整数电标签 $`a=2j`$，$`c_a=a(a+2)/4`$，低能窗宽为 $`D`$。Sylvester 方程对整个 $`\Pi_D=\mathbf1_{[E_0,E_0+D]}(G_L)`$ 给出

```math
t_0(D)=1,\qquad
t_a(D)=\begin{cases}
1,&c_a\le D,\\
\min\{1,4rt_{a-1}(D)/(c_a-D)\},&c_a>D.
\end{cases}
```

其作用是控制算符范数 $`\|Q_{e,a}\Pi_D\|`$，不通过逐个本征向量求和，因此不引入低能空间维数。真空还可使用 $`f_a=2(16r)^a/[a!(a+2)!]`$。全窗尾至多为 $`\sqrt{n_e}\,t_{N+1}(D)`$，返回耦合满足 $`\|P_NG_L(1-P_N)\|\le2r\sqrt{n_e}`$。

令 $`f=f_{N+1},t=t_{N+1}(\Lambda)`$，分别核验 $`n_ef^2<1,n_et^2<1`$ 后定义

```math
\epsilon_0=\frac{2rn_ef}{1-n_ef^2},\qquad
\epsilon_1=\frac{2\Lambda n_et^2+2rn_et}{1-n_et^2}.
```

前者控制 $`a_0-E_0`$；后者只在 $`\Delta_L\le\Lambda`$ 时控制 $`a_1-E_1`$。二维小环面使用其自身完整补空间比较，系数见[原二维说明](../legacy/full_backend/README.md)，不能代入三维的四邻面常数。

## 3. 两分支恢复

有限数据必须认证 $`s_A\le a_0+a_1`$、$`\ell_A\le a_0`$。$`U`$ 来自原 Hamiltonian 中合法归一化物理试探态。置

```math
d_0=U-\ell_A+\epsilon_0,\qquad
s_L=\min\{s_A-\epsilon_0-\epsilon_1,\;2(\ell_A-\epsilon_0)+\Lambda\}.
```

若 $`\Delta_L\le\Lambda`$，第一项不超过 $`E_0+E_1`$。若 $`\Delta_L>\Lambda`$，第二项不超过 $`2E_0+\Lambda<E_0+E_1`$。所以

```math
B_L=s_L-2U=\min\{s_A-2U-\epsilon_0-\epsilon_1,\;\Lambda-2d_0\}
\le\Delta_L.
```

$`\Lambda`$ 是选定低能窗口，不是预先假设的 gap。所有分母和两个分支都进入最终核验。

## 4. 全局占据与误差账本

若 $`A+zP_\phi\succeq yI`$，$`z\ge0`$ 且 $`\phi`$ 归一化，则对所有合法 Ky Fan 密度 $`\Gamma`$ 有 $`\mathrm{Tr}(P_\phi\Gamma)\le1`$，从而 $`s_A=2y-z`$。若删去 $`\Gamma\preceq I`$，$`\Gamma=2P_\phi`$ 可能让两份占据都留在真空。

```math
\Delta_L-(s_L-2U)
=(E_0+E_1-s_L)+2(U-E_0).
```

两项误差均非负。因此固定能量密度误差、快速电尾或局部矩收敛，各自都不够完成全体积证书。note 的生成规则按总残差选阶数；固定精度时给出 $`M=O(\log n_e),J=O(n_e),N=O(n_e\log n_e)`$。这只说明有限生成规模的规则，不等于多项式时间算法；完整运动学窗口维数仍为 $`[(N+1)(N+2)(2N+3)/6]^{n_e}`$。
