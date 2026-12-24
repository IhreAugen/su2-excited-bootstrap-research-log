> GitHub 阅读副本；原始归档和证明内容见 [spectral_notes.md](spectral_notes.md)。仅调整公式排版，保留原命题。

# 单方格无限角色塔：精确截断与真空矩证书

本文说明 `spectral_cert.py` 中的认证。数值模型固定为


```math
H_{nn}=n(n+2),\qquad H_{n,n+1}=H_{n+1,n}=-r/2,\quad n=0,1,\ldots .
```


也就是 $`H=h-rW`$，而不是 $`h-2rW`$。$`W`$ 是半无限链的相邻元 $`1/2`$，是自伴压缩算符，$`\|W\|=1`$。$`h`$ 的对角元趋于无穷，$`-rW`$ 为有界扰动，所以 $`H`$ 自伴、下有界且具离散谱。非零 $`r`$ 的三对角链不可约，基态简单。

## 1. 无限谱的上下界

以 $`P_N`$ 保留 $`n=0,\ldots,N-1`$，分块


```math
H=\begin{pmatrix}A_N&B\\B^*&C_N\end{pmatrix},\qquad
B=-\frac r2|N-1\rangle\langle N|.
```


省略尾部满足


```math
C_N\succeq c_N I,\qquad c_N=N(N+2)-|r|.
```


将 $`C_N`$ 替换成 $`c_N I`$ 得到一个二次型意义下小于 $`H`$ 的比较算符。该比较算符在尾部首向量以外是常数 $`c_N`$，在剩余 $`N+1`$ 维子空间是 Jacobi 矩阵


```math
B_N=\begin{pmatrix}
0&-r/2&&&\\[2pt]
-r/2&3&-r/2&&\\[2pt]
&\ddots&\ddots&\ddots&\\[2pt]
&&-r/2&(N-1)(N+1)&-r/2\\[2pt]
&&&-r/2&c_N
\end{pmatrix}.
```


因此，当目标根在 $`c_N`$ 以下时，min–max 原理给出


```math
\boxed{\lambda_k(B_N)\le E_k(H)\le\lambda_k(A_N).}
```


代码显式检查 $`B_N`$ 第 $`k`$ 根的上端点小于 $`c_N`$。等价的 Schur 补推导是：对 $`z<c_N`$，


```math
A_N-z-\frac{r^2}{4(c_N-z)}P_{N-1}
\preceq A_N-z-B(C_N-z)^{-1}B^*
\preceq A_N-z.
```


故两侧有限矩阵的负惯性数夹住无限 $`H-z`$ 的负惯性数。这不是两个截断结果相同所作的经验推断。

每个有限矩阵根都用有理 Sturm 二分包围。令 $`p_{-1}=0,p_0=1`$，


```math
p_{j+1}(z)=(a_j-z)p_j(z)-(r/2)^2p_{j-1}(z).
```


序列 $`p_0,p_1,\ldots,p_N`$ 忽略零项后的符号变化次数给出严格小于 $`z`$ 的根数。所有对角元、测试点、乘除、大小关系均使用 Python `Fraction`；浮点对角化不参与认证。

若 $`E_0\in[L_0,U_0]`$、$`E_1\in[L_1,U_1]`$，则


```math
\boxed{\Delta\in[L_1-U_0,\ U_1-L_0].}
```


`energy_truncation_upper[k]` 给出 $`\lambda_k(A_N)-E_k(H)`$ 的严格上界，其中还包含至多两次二分误差。`digits` 控制单个有限根区间宽度不超过 $`10^{-\texttt{digits}}`$。显示用十进制近似值不是精确端点，JSON 中分子分母才是精确证书。

## 2. 近似真空的误差与所有矩的统一界

择取任意非零有理向量 $`u\in\mathbb Q^N`$，将其在无限链上零延拓。定义


```math
\nu=u^Tu,\qquad \mu=\frac{u^THu}{\nu},\qquad
\rho^2=\frac{\|(H-\mu)u\|^2}{\nu}.
```


计算残差时必须计入第 $`N`$ 个分量 $`-ru_{N-1}/2`$。代码没有丢掉这一项。$`\nu,\mu,\rho^2`$ 均为精确有理数。

令已证明的第一激发绝对能量下界为 $`L_1`$，并检查 $`\mu<L_1`$。把归一化 $`u`$ 分解到真正基态及其正交补上，可得


```math
\sin^2\theta=1-|\langle\Omega,u/\sqrt\nu\rangle|^2
\le\frac{\rho^2}{(L_1-\mu)^2}.
```


这里用的是第一激发能量 $`E_1`$ 的下界，而不是 gap 的下界。两个纯态的迹距离为 $`2\sin\theta`$，故任意有界自伴算符 $`F`$ 满足


```math
|\langle F\rangle_u-\langle F\rangle_\Omega|
\le2\|F\|\sin\theta.
```


特别地，对任意整数 $`p\ge0`$，$`\|W^p\|\le1`$，所以


```math
\boxed{|m_p(u)-m_p(\Omega)|\le\epsilon,
\qquad \epsilon=\frac{2\rho_+}{L_1-\mu}.}
```


$`\rho_+`$ 是用整数平方根计算的精确有理上界。这个矩误差不随 $`p`$ 增长。实际 $`m_0=1`$ 应设为精确值，其他矩的盒区间可能保守但认证方向正确。

择取 $`u`$ 时使用稳定的反向连分式


```math
R_n=\frac{r/2}{n(n+2)-\widetilde E-(r/2)R_{n+1}},\quad R_N=0,
\quad u_0=1,\quad u_n=u_{n-1}R_n.
```


`Decimal` 只用于选择候选向量，然后把每个十进制值转为精确有理数。候选精度是否足够完全由上面的精确残差判断。

## 3. 一个容易漏掉的截断问题

在零延拓 $`u`$ 上计算矩，要求用无限 $`W`$ 的幂：


```math
\langle u,W^p u\rangle\ne\langle u,(P_NWP_N)^p u\rangle
```


一般不相等。路径可以离开截断空间后返回。`exact_moments` 每次乘 $`W`$ 增添一格，因此保留全部返回路径。最小检查是 Haar 向量 $`u=e_0`$：正确值 $`m_2=1/4,m_4=1/8`$，而仅一维压缩矩阵 $`W_1=0`$ 会给出零。

此外，近似向量不是精确真空，不能把其 moments 直接代入真空双对易子恒等式后称作认证上界。应先使用上述矩区间，再对固定多项式的分子和方差作有理区间运算。

## 4. 本次独立结果

$`r=1`$ 的无限模型为


```math
\begin{aligned}
E_0&=-0.0819418233757022757831629915743958288088783110\ldots,\\[2pt]
E_1&=3.0319219881306569565417709271748660903954727040\ldots,\\[2pt]
\Delta&=3.1138638115063592323249339187492619192043510150\ldots.
\end{aligned}
```


以 80 位有限根二分、90 位候选向量、100 位平方根网格为例：

| N | 无限 gap 区间宽度 | 真空残差上界 $`\rho_+`$ | 全部矩的统一半径 $`\epsilon`$ |
|---:|---:|---:|---:|
| 4 | $`2.16583\times10^{-7}`$ | $`1.66183\times10^{-4}`$ | $`1.06738\times10^{-4}`$ |
| 6 | $`1.36835\times10^{-14}`$ | $`4.92244\times10^{-8}`$ | $`3.16163\times10^{-8}`$ |
| 8 | $`6.80466\times10^{-23}`$ | $`4.05820\times10^{-12}`$ | $`2.60654\times10^{-12}`$ |
| 12 | $`8.41782\times10^{-42}`$ | $`1.86068\times10^{-21}`$ | $`1.19510\times10^{-21}`$ |
| 16 | $`6.10588\times10^{-63}`$ | $`6.20498\times10^{-32}`$ | $`3.98539\times10^{-32}`$ |
| 24 | $`1.88524\times10^{-80}`$ | $`2.80691\times10^{-55}`$ | $`1.80285\times10^{-55}`$ |
| 32 | $`1.75182\times10^{-80}`$ | $`6.15269\times10^{-81}`$ | $`3.95181\times10^{-81}`$ |

这些是供阅读的舍入数；精确上界应从代码返回的有理数读取。N=24、32 的 gap 区间在这组参数下由二分精度主导，不是尾部误差达到 $`10^{-80}`$。90 位向量下 N=32 的矩误差已经大于尾分量误差的平方，因为角度界是残差的一次量。

再把有限根二分精度提高到 180 位，可以将实际尾部影响与二分分辨率分开。向上舍入后的严格上限是：

| N | $`\lambda_0(A_N)-E_0`$ 上限 | $`\lambda_1(A_N)-E_1`$ 上限 | 无限 gap 包络宽度上限 |
|---:|---:|---:|---:|
| 24 | $`1.26449\times10^{-112}`$ | $`6.46408\times10^{-110}`$ | $`6.47673\times10^{-110}`$ |
| 32 | $`3.48232\times10^{-164}`$ | $`1.89141\times10^{-161}`$ | $`1.89489\times10^{-161}`$ |

这些更高精度谱证书在本环境分别耗时约 4.33 秒和 8.36 秒。使用 `--digits 180` 可复现。

## 5. 可执行接口

```bash
python spectral_cert.py --N 24 --digits 80 --vector-digits 90 --moments 24 --self-check --output spectral_certificate.json
```

无需第三方库。程序约一秒完成 N=24 谱证书（时间依环境改变）；矩阶数和整数长度增加会提高算术成本。

```python
from fractions import Fraction
from spectral_cert import certify_spectrum, rational_ground_vector, certify_moments

spec = certify_spectrum(N=24, r=Fraction(1), digits=80, kmax=1)
u = rational_ground_vector(N=24, r=Fraction(1), digits=90)
cert = certify_moments(
    u, r=Fraction(1), E1_lower=spec['energies'][1][0],
    max_order=24, sqrt_digits=100,
)
# spec['gap']                         : (exact Fraction lower, upper)
# spec['energies'][0 or 1]             : absolute E0 or E1 interval
# spec['finite_energies'][0 or 1]      : N-dimensional finite eigenvalue interval
# spec['energy_truncation_upper'][k]   : finite eigenvalue minus true Ek upper bound
# cert['moments'][p]                  : exact expectation in rational zero-extended u
# cert['radius']                      : same certified absolute error for each p>=1
# cert['residual_squared']            : exact rational residual squared
```
