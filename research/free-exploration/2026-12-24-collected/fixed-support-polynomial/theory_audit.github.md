> GitHub 阅读副本；原始归档和证明内容见 [theory_audit.md](theory_audit.md)。仅处理公式分隔符，不改变命题。

# 不扩大空间支撑的 SU(2) 多项式激发：独立理论审计

## 审计结论

用户给出的两式在源文档的归一化下严格成立：


```math
S_{ij}=m_{i+j}-m_i m_j,\qquad
D_{ij}=ij(m_{i+j-2}-m_{i+j}),\qquad i,j\ge1.
```


这里 $`W=\tfrac12\operatorname{Tr}U_p`$，基本方格的四条边互不相同，电项归一化使 $`[W,[G,W]]=2(1-W^2)`$，磁项与 $`W`$ 对易；$`m_s=\omega(W^s)`$，$`m_0=1`$。这不是有限角色截断矩阵的精确恒等式，而是无限物理算符的恒等式。真空矩可以来自任何包含这个方格的完整有限格点；无需把磁势限制成单方格势。

参考起点：[原始接口文档](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/blob/main/docs/MOMENT_GAP_UPPER_BOUND.md)。以下证明与审计独立完成。

## 1. 交叉项的完整证明

记 $`C=[G,W]`$、$`\Gamma=1-W^2`$。已知


```math
[W,C]=2\Gamma,\qquad[W,\Gamma]=0.
```


因此对整数 $`j\ge1`$，交换子乘积法则给


```math
[G,W^j]=\sum_{a=0}^{j-1}W^a C W^{j-1-a}
=jW^{j-1}C-j(j-1)\Gamma W^{j-2}.
\tag{1}
```


第二项在 $`j=1`$ 时为零，不需要定义负次幂。

在平稳态中 $`\omega([G,W^s])=0`$。取 $`s=i+j\ge2`$，由 (1) 得


```math
\omega(W^{s-1}C)=(s-1)\omega(\Gamma W^{s-2}).
\tag{2}
```


中心化不改变分子，因为 $`\omega([G,W^j])=0`$。结合 (1)、(2)，


```math
\begin{aligned}
D_{ij}
&=\omega((W^i-m_i)[G,W^j])\\
&=j\omega(W^{i+j-1}C)
-j(j-1)\omega(\Gamma W^{i+j-2})\\
&=ij\omega(\Gamma W^{i+j-2}).
\end{aligned}
```


所以完整矩阵是实对称的。**同一标量 $`W`$ 的多项式这一条件非常有用：不必另外假设真空实、时间反演不变或没有概率流。** 实际只需上述算符恒等式及所需阶数的平稳性。真空条件另用于上界方向及正性。

一般复系数多项式 $`p,q`$ 因而满足


```math
D(p,q)=\omega\!\left((1-W^2)\overline{p'(W)}q'(W)\right),
```



```math
S(p,q)=\omega(\overline{p(W)}q(W))
-\overline{\omega(p(W))}\omega(q(W)).
```


取复系数不会进一步降低最小商：实矩阵下复向量的商是其实部、虚部两个实向量商的正权平均。

### 为什么不能只写“平稳性 + 半双对易子”

对任意两个自伴、相互对易的乘法算符 $`A,B`$，平稳性通常仅给


```math
\frac12\omega([A,[G,B]])=\frac12(D_{AB}+D_{BA})=\operatorname{Re}D_{AB}.
```


一般不自动消灭反对称虚部。例如圆周上
$`G=(-i\partial_\theta-\alpha)^2`$、$`0<\alpha<1/2`$，常数函数是唯一基态；取 $`A=\cos\theta`$、$`B=\sin\theta`$。则


```math
S=\tfrac12 I,\qquad
D=\begin{pmatrix}1/2&i\alpha\\-i\alpha&1/2\end{pmatrix}.
```


半双对易子只给实部，丢掉实际有用的虚部。上面的单变量链式证明 (1)—(2) 完整修补了该逻辑缺口；因此候选公式本身不受此反例影响。

## 2. 上界、单调性和真空退化

设 $`K=G-E_0\ge0`$、$`\ker K=\mathbb C\Omega`$。对
$`p_c(W)=\sum_{i=1}^k c_i W^i`$，令
$`\Psi_c=(p_c-\omega(p_c))\Omega`$。若 $`c^\dagger S c>0`$，


```math
\Delta\le\frac{c^\dagger D c}{c^\dagger S c},\qquad
\lambda_k=\inf_{c^\dagger S c>0}\frac{c^\dagger D c}{c^\dagger S c}.
```


由于试探空间嵌套，


```math
\Delta\le\lambda_{k+1}\le\lambda_k.
```


若基态简并，只减去 $`\omega(p)\Omega`$ 不足以消除其他零能向量。此时应投影掉整个零能空间，或者证明这些局部向量与其余零能向量正交；否则对正谱隙的上界可能失效。

在有限连通 SU(2) 格点、普通实磁势的标准椭圆 Hamiltonian 中，严格正的唯一基态给出所需条件。无限体积中应明确使用已构造的真空 GNS、$`\ker K=\mathbb C\Omega`$ 及局部多项式向量属于 $`K`$ 的二次型定义域。这个上界不要求已经证明全部无界电场词构成图范数核心。

这里界的是无外部色荷的物理谱隙。局部方格算符通常不是零动量投影，不能直接把所得值称为已认证的零动量粒子质量。

## 3. 三次基底与矩阶数

三次基底的 Dirichlet 矩阵明确为


```math
D=\begin{pmatrix}
1-m_2&2(m_1-m_3)&3(m_2-m_4)\\
2(m_1-m_3)&4(m_2-m_4)&6(m_3-m_5)\\
3(m_2-m_4)&6(m_3-m_5)&9(m_4-m_6)
\end{pmatrix}.
```


$`k`$ 个试探方向只需 $`m_0,\ldots,m_{2k}`$，而不是 $`m_{2k+2}`$。令
$`J=\operatorname{diag}(1,\ldots,k)`$，则


```math
D=J H_{k-1}^{(1-x^2)} J,\qquad
(H_{k-1}^{(1-x^2)})_{ab}=m_{a+b}-m_{a+b+2},\quad 0\le a,b<k.
```


因 $`\sigma(W)\subset[-1,1]`$，局部矩阵自然满足


```math
H_k=(m_{a+b})_{a,b=0}^k\succeq0,\qquad
H_{k-1}^{(1-x^2)}\succeq0.
```


$`S`$ 正是 $`H_k`$ 对左上角 $`m_0=1`$ 的 Schur 补。这些是单变量区间矩的标准正性，不会自动补全完整 Hamiltonian 真空 SDP 的物理约束。

## 4. 空间支撑不变，代数复杂度确实增长

$`W_p^k`$ 只依赖原方格四条边，不引入相邻方格或更大空间回路。但它提高相同 holonomy 的表示阶数：


```math
\chi_{n/2}(U_p)=U_n(W_p),
```


其中 $`U_n`$ 是第二类 Chebyshev 多项式。$`k`$ 次试探多项式最高包含 $`j=k/2`$ 的乘法角色；所需矩直到 $`2k`$ 次，所以需要最高 $`j=k`$ 的矩信息。这里的表示上限只描述乘法算符，并不意味着 $`p(W)\Omega`$ 的全部电表示被截在此处。

同一方格的绕行迹 $`\tfrac12\operatorname{Tr}U_p^n=T_n(W_p)`$、角色 $`U_n(W_p)`$、单项式 $`W_p^n`$ 在相同最高次数下张成同一个多项式空间。这些是不同基底，不是三种独立扩基方法。

## 5. 为什么单方格收敛，而完整格点可能停在严格更高值

令 $`\mu`$ 为真实真空下 $`W_p`$ 的概率分布。全部多项式扩基逼近的是加权 Poincaré 常数


```math
\lambda_{\rm local}
=\inf_{\operatorname{Var}_\mu f>0}
\frac{\int_{-1}^{1}(1-x^2)|f'(x)|^2\,d\mu(x)}
{\operatorname{Var}_\mu f}.
\tag{3}
```


若 $`d\mu=\rho(x)dx`$，形式上对应一维有效算符


```math
L_\mu f=-\rho^{-1}\partial_x\big[(1-x^2)\rho\,\partial_x f\big].
```


在单方格角色模型中，物理 Hilbert 空间就是 Haar 类函数空间，


```math
d\mu_H(x)=\frac2\pi\sqrt{1-x^2}\,dx,\qquad
h=-(1-x^2)\partial_x^2+3x\partial_x.
```


对 $`G=h-rx`$，设严格正的基态为 $`u_0(x)`$，则 $`d\mu=u_0^2d\mu_H`$，而 $`L_\mu`$ 就是 $`G-E_0`$ 的基态变换。因此 (3) 等于真实 gap。光滑正基态下 $`u_1/u_0`$ 可在加权二次型范数中由多项式逼近，故 $`\lambda_k\downarrow\Delta`$。若该比值在一个复邻域解析，则可有几何逼近；不能单凭前三个数据宣布统一的收敛速率。

在完整格点，闭包仅为


```math
\overline{\{f(W_p)\Omega\}},
```


它通常是真实物理 Hilbert 空间的真子空间。所以通常只能保证
$`\lambda_k\downarrow\lambda_{\rm local}\ge\Delta`$。要达到等号，需要最低激发方向能被这个单一局部随机变量的函数逼近。增加 $`k`$ 并不能恢复被空间支撑或量子数选择排除的方向。

## 6. 角色基底的稳定性可以严格量化

建议数值上用 $`U_1(W),\ldots,U_k(W)`$ 的中心化基底。它与单项式空间完全相同，但避免高次单项式严重共线。

一个更强的条件数结果是：若


```math
d\mu=q\,d\mu_H,\qquad 0<q_{\min}\le q\le q_{\max},
```


则角色协方差矩阵满足


```math
q_{\min}I\preceq S_{\rm char}\preceq q_{\max}I,
\quad
\kappa_2(S_{\rm char})\le q_{\max}/q_{\min},
```


与 $`k`$ 无关。证明：对 $`f=\sum_{n=1}^k c_n U_n`$，
$`\operatorname{Var}_\mu f=\inf_b\int|f-b|^2d\mu`$；利用 Haar 下 $`U_n`$ 正交且与常数正交即可上下夹住 $`\sum|c_n|^2`$。在 $`r=0`$ 的 Haar 真空中，角色基直接给 $`S=I`$、$`D=\operatorname{diag}(n(n+2))`$。

该稳定性不意味着把独立单项式误差条机械转换成角色误差条没有代价：$`U_n`$ 的系数随次数增长，独立区间会严重放大舍入和矩不确定性。对 SDP 应直接评估角色线性组合并保留矩之间的相关性。

## 7. 截断计算的边界提醒

角色基中 $`W`$ 是半无限邻接矩阵，$`W_{n,n+1}=1/2`$。有限 $`N`$ 维矩阵 $`W_N=P_NWP_N`$ 的高次幂会删除穿过边界后返回的路径，因此一般


```math
(W_N)^s\ne P_NW^sP_N.
```


若使用截断基态系数计算无限物理算符的矩，应先零填充，再在足够大的带状矩阵上做乘法。计算直到 $`m_{2k}`$ 时，填充到 $`N+k`$ 已可容纳所有返回路径；填充到 $`N+2k`$ 更直接稳妥。对于真正的无限基态，还需另行控制被删除的尾部。

## 8. 已执行的独立符号核验

使用 SymPy 精确验证了


```math
[f,[h-rx,g]]\psi=2(1-x^2)f'g'\psi
```


对任意符号函数 $`f,g,\psi`$ 成立；并对 $`n=0,\ldots,10`$ 精确检查


```math
hU_n=n(n+2)U_n,\qquad
xU_n=(U_{n+1}+U_{n-1})/2
```


（$`n=0`$ 时 $`U_{-1}=0`$）。全部通过。这些核验只检查有限符号恒等式；无限维尾部认证应使用主报告中的独立谱估计。

## 9. 认证代码的独立审读

独立审读了 `spectral_cert.py`、`moment_cert.py`、`model.py` 的核心逻辑，未发现认证方向或代数符号错误。

- **无限尾比较。** 尾算符 $`C_N\succeq[N(N+2)-|r|]I=c_NI`$。把它替成 $`c_NI`$ 后，仅第一个尾向量与有限主块耦合，其余尾空间都是 $`c_NI`$。所以低于 $`c_N`$ 的谱由有限 $`(N+1)`$ 维比较矩阵给出，min–max 确保它的本征值在无限算符对应本征值下方。代码主动检查比较本征值上端点严格低于 $`c_N`$。
- **Sturm 端点。** 对不可约 Jacobi 矩阵，内部零主子式的两侧非零值异号，省略内部零不改变计数；末项为零时不计该本征值，正好实现严格小于。零非对角耦合另以对角矩阵直接计数。二分区间方向正确。
- **真空矩盒。** 残差平方包含截断后遗漏的第 $`N`$ 个向量分量 $`(ru_{N-1}/2)^2`$。若 $`\mu<L_1\le E_1`$，则激发投影范数不超过 $`\rho/(L_1-\mu)`$。自伴收缩 $`W^k`$ 的期望差不超过两纯态迹距 $`2\sin\theta`$，故同一个半径覆盖全部次数。平方根向上舍入由整数平方比较再次精确校验。
- **SDP 对偶。** 对 $`F(x)=F_0+\sum x_iF_i\succeq0`$、$`Z\succeq0`$，代码采用 $`+\operatorname{Tr}(ZF_0)`$ 和残差 $`q-A^Ty-E^Tz+\operatorname{Tr}(ZF_i)`$，符号正确。所有残差再在矩盒上精确取支持上界，未把浮点对偶驻点误差当零。
- **Ritz 下包络。** 协方差误差及 $`D-tS`$ 误差用对称矩阵绝对行和界控制算子范数；中点矩阵减误差半径后的严格正定/半正定检查确实推出 $`\lambda_{\min}(D,S)\ge t`$。这只能包围 Ritz 值，代码明确没有把它解释成物理 gap 下界。
- **数值提案。** `model.py` 使用 $`G=h-rW`$，所有 $`W`$ 作用保留新到达的角色级，角色到单项式变换和 Cholesky 广义本征值化简正确。

另外执行了三个定向检查：三维 Jacobi 在内部/末项均有零的 Sturm 情形；二维含非对角元素的 PSD 对偶及非零驻点残差修正；拒绝把处于 $`E_1`$ 的激发向量作为低于 $`E_1`$ 的真空近似。全部通过。

两个接口边界应保留在使用说明中：接口现命名为 `E1_lower`，必须传**绝对第一激发能 $`E_1`$ 的下界**，不是相对 gap 的下界；外部提供给 `verify_sdp_dual` 的 LMI 系数必须是实对称矩阵。交付前已增加 LMI 系数的精确对称性检查；不对称输入会被拒绝。当前真实输入均为对称矩阵。
