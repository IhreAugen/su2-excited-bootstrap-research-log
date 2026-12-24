> GitHub 阅读副本；原始归档和证明内容见 [SDP_EXPORT.md](SDP_EXPORT.md)。仅处理公式分隔符，不改变命题。

# 接入现有真空矩 SDP

## 1. 本次实际核对的现有工程

核对了当前 `KS_SU2_Hamiltonian.nb` 的第 0 版。该文件写明 `momentCount=44019`，并使用


```math
t=\lambda^2/8,\qquad \varepsilon_0=\frac4\lambda(1-w+t\tau).
```


这里沿用 notebook 明确写出的 `epsilon0=a E0/Np`，`w=<Tr U_p/2>`，`tau=(sum_e C_e)/Np` 为每个方格分摊的电 Casimir。就这一归一化而言，去掉常数后


```math
aH=\frac\lambda2\left(\sum_e C_e-\frac8{\lambda^2}\sum_pW_p\right)+\mathrm{const},
\qquad r=\frac8{\lambda^2},\quad a\Delta_H=\frac\lambda2\Delta_G.
```


因此这里 `r=1` 与该 notebook 参数的对应是 `lambda=sqrt(8)`。这只转换归一化，不把单方格动力学当成完整格点动力学。

还核对了 `rawAt[t]` 中 `equations / ground / extra` 的原坐标描述，以及对偶回转中的 `unsvec -> congruenceDual -> legacyDiagonalDual`。本轮没有读取其全部外部 data/solver 二进制资产，也没有运行 44019 矩的新 SDP。仅凭 notebook 不确定 `W^2,...,W^24` 的实际坐标编号，不能编造编号或声称高阶矩已存在。

## 2. 最小改动应在目标层

在工程的规范化算符字典中定位 `W_p^j`，或通过 SU(2) 迹恒等式、角色递推得到其线性坐标：


```math
m_j=b_{j0}+\sum_\alpha b_{j\alpha}x_\alpha,\qquad j=1,\ldots,2k.
```


常数和所有 `b` 保留准确有理数。先检测这些坐标是否都在现有字典；缺失的阶数需要扩充同支撑的矩闭合，不能简单赋零。由这些映射生成 `mu=omega(p)`、`B=omega(p^2)`、`N=omega((1-W^2)p'^2)` 的线性目标。

对固定有理试探系数及均值区间 `[a,b]`，将


```math
N-UB+U(a+b)\mu-Uab
```


作为原 SDP 的新最大化目标。只需要更换目标和添加均值上下界；原有 Gauss、迹关系、平稳性、基态正性约束可继续使用。目标值的认证上界不大于零、方差下界严格为正，即证明 `gap <= U`。这一路径不需要先形成非线性矩阵 `S(m)` 再强行宣称它是 LMI。

## 3. 输入矩盒的 JSON

所有严格数据用整数、十进制字符串或 `numerator/denominator` 字符串；不要把 IEEE 求解器打印值当成已认证区间。

```json
{
  "kind": "fixed_polynomial",
  "coefficients": ["0", "1", "-0.13", "0.018"],
  "moment_intervals": [
    ["1", "1"],
    ["...m1 lower...", "...m1 upper..."],
    ["...m2 lower...", "...m2 upper..."],
    ["...m3 lower...", "...m3 upper..."],
    ["...m4 lower...", "...m4 upper..."],
    ["...m5 lower...", "...m5 upper..."],
    ["...m6 lower...", "...m6 upper..."]
  ]
}
```

上面是字段说明，省略号不是可运行数值。`examples/moments_k3.json` 是完整可执行的已认证单方格样例。

## 4. 通用 SDP 对偶接口

统一写成


```math
x\in[\ell,u],\quad Ax\le b,\quad Ex=e,
\quad F_s(x)=F_{s0}+\sum_i x_iF_{si}\succeq0.
```


对最大化 `q^T x + q0`，给定 `y>=0`、自由 `z`、有理 PSD `Z_s`，定义


```math
R=q-A^Ty-E^Tz+\bigl(\sum_s\operatorname{tr}(Z_sF_{si})\bigr)_i.
```


则精确上界为


```math
q_0+y^Tb+z^Te+\sum_s\operatorname{tr}(Z_sF_{s0})
+\sum_i\max(R_i\ell_i,R_iu_i).
```


`verify_sdp_dual` 用有理消元验证 `Z_s` 的 PSD，并把 `R` 的残差明确计入。无需假装浮点站立条件恰好为零。

```python
from moment_cert import verify_sdp_dual

certificate = verify_sdp_dual(
    objective=q,
    intervals=all_variable_intervals,
    constant=q0,
    A_ub=A, b_ub=b, y=y,
    A_eq=E, b_eq=e, z=z,
    lmi_blocks=F,     # 每个 block 是 [F0,F1,...,Fn]
    dual_psd=Z,       # 每个 block 一个有理对称 PSD 矩阵
)
```

外部电场矩等无界变量如果在残差中有非零系数，必须提供独立认证的有限区间；或者精确修复该坐标的残差为零。不能仅因为 Wilson 矩有 `[-1,1]` 界，就把其他变量也填成 `[-1,1]`。

对于现有的 44019 变量工程，直接枚举全部稠密 `Fi` 会浪费内存。本包另外提供 `sparse_dual.py`：仅保存稀疏目标、稀疏线性约束和 LMI 的非零上三角普通矩阵元；非对角迹积乘 2，避免和 `svec` 约定混淆。`bounds` 可省略最终残差严格为零的变量，因此无需给无界电场矩编造界。可直接运行：

```bash
python sparse_dual.py --self-test
python sparse_dual.py sparse_dual_example.json
```

自测包含与稠密 2×2 非对角实例逐项一致，以及 44019 变量的单项稀疏消去。后者仅测试索引和存储接口，不是完整格点 SDP 求解。实际 PSD 对偶矩阵仍须精确核验；可从有理 Gram 因子 `Z=R R^T` 构造候选，再用站立条件残差预算吸收有理化造成的变化。

对于现有 notebook，要先把对偶从 `svec` 和预条件坐标还原到同一个原矩坐标系，再导出 `F` 与 `Z`。不要遗漏非对角的 `sqrt(2)` 权重；若存在数值 facial reduction，须证明删去的是合法零空间，或在完整原坐标中核验。原系数含非有理量时必须另做区间认证，本接口不把浮点系数自动变成原问题的精确系数。

## 5. 矩阵级版本

令 `M_ij=m_(i+j)`、`v_i=m_i`、引入 `X` 近似 `vv^T`。在每个 `v` 盒内加入


```math
\begin{pmatrix}1&v^T\\v&X\end{pmatrix}\succeq0,
\quad X_{ii}\le(a_i+b_i)v_i-a_ib_i,
\quad M-X\succeq0,
\quad D-t(M-X)\succeq0,
```


以及交叉乘积的 McCormick 外包络。固定 `t` 后这些都是凸约束。若真实 gap 至少为 `t`，真实矩与 `X=vv^T` 必须可行。每个盒均有认证不可行证书，即排除 `gap>=t`。可用上面的对偶接口对恒零目标证明严格负上界，从而核验不可行性。

这条路线保留全部探针，但分支维度比固定多项式的单均值分支大。先跑固定 `p` 的线性目标是成本较小的接入方案；若单一探针的鲁棒损失显著，再比较矩阵路线。
