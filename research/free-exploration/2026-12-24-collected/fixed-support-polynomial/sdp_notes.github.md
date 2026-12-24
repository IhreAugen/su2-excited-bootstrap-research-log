> GitHub 阅读副本；原始归档和证明内容见 [sdp_notes.md](sdp_notes.md)。仅处理公式分隔符，不改变命题。

# 多项式激发上界：真空矩 SDP 的认证接口

以下是从真空矩允许域到谱隙上界的数学接口及可执行验算器。本轮没有运行原项目的完整格点真空矩 SDP；`moment_cert.py` 验算的是输入允许域所蕴含的结论。其物理前提是允许域确实包含真实真空矩。

## 1. 正确的优化方向和量词

设真实矩为 $`m^*\in\mathcal F`$，其中 $`\mathcal F`$ 是认证的外允许域。
令 $`v=(m_1,\ldots,m_k)^T`$、$`M_{ij}=m_{i+j}`$、$`S=M-vv^T`$。
在协方差的正子空间上定义


```math
\lambda_k(m)=\min_{c\ne0}\frac{c^TD(m)c}{c^TS(m)c}.
```


若探针与唯一真空正交且在能量型定义域，则


```math
\Delta\le\lambda_k(m^*)\le
\sup_{m\in\mathcal F}\lambda_k(m)
\le\inf_c\sup_{m\in\mathcal F}R(c,m).
```


因此可以对一个固定多项式做稳健认证。不能最小化 $`\lambda_k`$ 后把某个可行矩点的结果叫作真实真空上界。先从中心点选出好探针、再把该探针固定下来做严格验算是有效路线；选择探针的阶段无需认证。

不同矩区域可以选不同探针。若有限个区域覆盖 $`\mathcal F`$，且每一片都认证某个探针的商不超过 $`U`$，则整体上界仍是 $`U`$。这一做法可以减少固定单一探针造成的 minimax 损失。

## 2. 推荐接口：固定多项式与一维均值区间

取实系数 $`p(W)=\sum_{i=1}^k c_iW^i`$，定义三个线性矩泛函


```math
\mu=\omega(p),\qquad B=\omega(p^2),\qquad
N=\omega((1-W^2)p'(W)^2).
```


则商为 $`N/(B-\mu^2)`$。候选上界 $`U\ge0`$ 的充分条件是


```math
B-\mu^2>0,\qquad F_U=N-UB+U\mu^2\le0.
```


非线性只出现在一个标量 $`\mu`$。对认证区间 $`\mu\in[a,b]`$，凸函数的割线给


```math
\mu^2\le(a+b)\mu-ab,
```


因此只需用原真空 SDP 对下列**线性目标**求认证上界：


```math
L_U=N-UB+U(a+b)\mu-Uab.
```


若其上界不大于零，并且对同一域证得


```math
B-(a+b)\mu+ab>0,
```


即可认证 $`\Delta\le U`$。这里保留了不同矩之间的所有原有 SDP 相关约束。
将 $`[a,b]`$ 切成若干区间并在原 SDP 中加入相应均值上下界，可以严格缩小损失。每个区间上割线造成的额外目标误差满足


```math
0\le U[(a+b)\mu-ab-\mu^2]\le U(b-a)^2/4.
```


若有方差下界 $`v_*>0`$，对应商的损失最多为 $`U(b-a)^2/(4v_*)`$。因此均值切片数可以根据目标精度直接选择，无需对全部 $`2k`$ 个矩做网格。

`fixed_polynomial_box_certificate` 给出最简有理盒证书。`secant_certificate_lp` 对盒和线性相关约束演示上述完整流程；LP 仅用于寻找乘子，最终上界由有理数复算。对完整真空 SDP，只需替换寻找乘子的步骤，仍用下面的同一个验算器。

## 3. 浮点 SDP 输出如何成为可核验的证书

假设现有真空程序导出的允许域为


```math
\ell\le x\le u,\quad Ax\le b,\quad Ex=d,\quad
F_s(x)=F_{s0}+\sum_j x_jF_{sj}\succeq0.
```


对目标 $`q_0+q^Tx`$，取非负有理向量 $`y`$、任意有理向量 $`z`$、有理 PSD 矩阵 $`Z_s`$。定义准确的站立条件残差


```math
r=q-A^Ty-E^Tz+\sum_s(\operatorname{tr}(Z_sF_{sj}))_j.
```


则对所有允许点有


```math
q_0+q^Tx\le q_0+y^Tb+z^Td+
\sum_s\operatorname{tr}(Z_sF_{s0})+
\sum_j\max(r_j\ell_j,r_ju_j).
```


这不要求浮点求解器的站立条件恰好成立。把乘子舍入为有理数、精确验证 $`y\ge0`$ 和 $`Z_s\succeq0`$，再把残差用认证变量界包住即可。若 PSD 舍入失败，应调整候选乘子并重新验算；不能把小负特征值直接删除后沿用旧目标值。

`verify_sdp_dual` 实现此公式。对偶 PSD 使用精确对称消元：正主元做 Schur 补；零对角要求相应行列为零；负主元或零对角的非零行立即拒绝。任意 solver 仅提供候选乘子，验算器的结论只依赖有理数运算。

输入数据的来源仍须可靠：浮点真空 SDP 的一个 primal 点不是认证区域；浮点求解器打印的 `optimal`、`infeasible` 也不是数学证书。只要最终输入的是严格外包络和准确的线性/PSD 恒等式，上述接口不要求某个特定 SDP 软件。

## 4. 可选接口：矩阵级 lifting 与不可行性

若假设真实谱隙 $`\Delta\ge t`$，必有


```math
D-tS=D-tM+tvv^T\succeq0.
```


因为正号的 $`vv^T`$，这不是通常的 Schur 补 PSD 约束。将一个负的标量块拼进 PSD 矩阵不能消掉这个非凸性。

可引入对称矩阵 $`X`$，先做严格外松弛：


```math
\begin{pmatrix}1&v^T\\v&X\end{pmatrix}\succeq0,
\qquad M-X\succeq0,
\qquad D-t(M-X)\succeq0.
```


对已认证的 $`v_i\in[\ell_i,u_i]`$ 加入


```math
X_{ii}\le(\ell_i+u_i)v_i-\ell_i u_i
```


及四条交叉 McCormick 不等式


```math
\begin{aligned}
X_{ij}&\ge\ell_i v_j+\ell_j v_i-\ell_i\ell_j,\\
X_{ij}&\ge u_i v_j+u_j v_i-u_i u_j,\\
X_{ij}&\le u_i v_j+\ell_j v_i-u_i\ell_j,\\
X_{ij}&\le\ell_i v_j+u_j v_i-\ell_i u_j.
\end{aligned}
```


真实点取 $`X=vv^T`$，必满足这些约束。因此这个 SDP 的**认证不可行**推出 $`\Delta<t`$。可行则只能表示尚未排除该候选值。约束 $`M-X\succeq0`$ 使固定允许域的可行性随 $`t`$ 增大单调，适合二分。没有该约束时，不应默认 lifting 的可行性保持此单调性。

若一个均值盒的宽度为 $`\delta_i`$，则 lifting 满足


```math
0\preceq X-vv^T,\qquad
\|X-vv^T\|\le\operatorname{tr}(X-vv^T)
\le\sum_i\delta_i^2/4.
```


因此细化均值盒可系统缩小松弛；但对 $`k`$ 个均值同时分支的成本可能很大。固定探针的一维切片通常更便宜，适合先接现有代码。若已认证方差方向下界，可将对应线性约束加到 $`M-X`$，避免宽松 lifting 用近零的代理协方差放行很大的 $`t`$。

`verify_sdp_dual` 取目标恒为零时，若认证上界严格为负，便给出不可行性证书。验证残差时必须给包括 $`X`$ 在内的所有变量提供有限外界，或精确消掉未有界变量的残差。本轮提供通用证书验算器，没有把此 lifting 冒称为已运行的完整格点实验。

## 5. 矩阶、条件数与实际成本

次数 $`k`$ 的探针只需要 $`m_0,\ldots,m_{2k}`$，激发广义本征问题大小为 $`k\times k`$。独立实矩至多增加至 $`2k`$ 个；矩阵存储为 $`O(k^2)`$，稠密广义本征求解为 $`O(k^3)`$。这是激发接口的成本，不能当作整个真空 SDP 的复杂度。

对一维支撑 $`[-1,1]`$，可加入 Hankel 矩阵 $`(m_{i+j})_{i,j=0}^k\succeq0`$ 和局域化矩阵 $`(m_{i+j}-m_{i+j+2})_{i,j=0}^{k-1}\succeq0`$。它们分别推出协方差 PSD 与 $`D`$ PSD；如果原真空 SDP 已有相应的 Gram 块，这些约束会是冗余的。它们只表达存在支撑在 $`[-1,1]`$ 的测度，本身不表达真空动力学。

不增大方格空间支撑仍会增加表示阶和字长：探针 $`W^k`$ 包含最高自旋 $`k/2`$，其二次型需要最高自旋 $`k`$ 的矩。这一点决定原真空 SDP 是否已有足够的变量。

角色基 $`U_n(W)`$ 与单项式基是精确的三角基变换，次数 $`k`$ 的变分子空间相同。它改善数值条件，不会单独改善数学上的变分上界。浮点求解时可以用角色基或协方差正交化，再把最终探针转回有理单项式系数验算；这样既使用稳定数值基，又保留独立可读的精确证书。

高次矩误差是否有害不能只看 $`\operatorname{cond}(S)`$。直接解全矩阵特征值时，小的协方差特征值会放大输入误差；固定一个优化后的平滑探针做验证时，实际误差由该探针的系数敏感度决定。在 $`r=1`$ 的单方格样例中，高次优化探针的新增系数很小，因此固定探针盒证书的误差会先落到矩精度平台，而不是随次数迅速爆炸。

以每个非平凡矩绝对误差约 $`\varepsilon`$ 为示例，独立双精度灵敏度试算给出高次固定探针盒上界的误差约 $`30.7\varepsilon`$。该数值不是完整格点结论；主程序已用高精度矩和真实截断包络复算，正式数据见 `results/moment_uncertainty.csv`。原始单项式协方差条件数在 $`k=1,2,3,4,5,6,7,8`$ 约为 $`1,4.30,26.9,138,793,4291,2.44\times10^4,1.35\times10^5`$。

次数选择应同时比较三个量：理想矩的变分误差、输入矩区间造成的认证损失、原真空 SDP 增加这些矩的成本。只画理想矩下的收敛曲线会高估高次扩基的实用收益。

## 6. 附加验算：变分值自身的两侧包络

`certify_ritz_lower_box(t, intervals, degree=k)` 对窄矩盒构造精确中点 $`S_0,D_0`$，并由每个元素的误差得到算符范数半径。若


```math
S_0-\eta_S I\succ0,\qquad
D_0-tS_0-\eta_A I\succeq0,
```


则整个盒上 $`\lambda_k\ge t`$。与固定探针上证书一起可给出 $`\lambda_k`$ 的严格区间。这是**变分上估计本身的下包络**，绝不能解释成物理谱隙的下界。

## 7. 可执行入口

```bash
python moment_cert.py --self-test
```

Python API：

```python
from fractions import Fraction
from moment_cert import fixed_polynomial_box_certificate

moments = [(1, 1), (0, 0), (Fraction(1, 4), Fraction(1, 4))]
certificate = fixed_polynomial_box_certificate([0, 1], moments)
assert certificate['certified'] and certificate['upper'] == 3
```

`coefficients=[c0,...,ck]`；常数项自动移除。区间按 $`m_0,m_1,\ldots,m_{2k}`$ 排列。为表达十进制外包络，传入十进制字符串或 `Fraction`。传入 float 时，验算器把其十进制表示当作选择的有理参数；不会自动声称该浮点数包住了任何未知的精确量。
