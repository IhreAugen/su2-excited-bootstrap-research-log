# 完整有限全格 Ky Fan 后端与独立周期实例

整个目录仅依赖 Python 标准库。所有决定证书是否通过的判断都是显式异常，在优化模式下执行。几何可取有限有向图及不重复边的有向闭合面，命令入口支持方形和立方周期格。截断是对每条边的两倍自旋标签作限制 $0\le n_e\le N$。以下实例的能量均按 $G=H/\kappa$ 归一化，$W_p=\tfrac12\operatorname{tr}U_p$。

## 复现

从本目录运行

```sh
python -O benchmark.py --torus2
python -O independent.py
python -O run_torus.py --d 2 --L 2 --N 1 --r 1/200 --steps 19
```

`torus_2d_L2_certificate.json` 存储完整有理稀疏 Gram 矩阵和 Hamiltonian，另存面序、试探向量和对偶系数。用 `export_certificate.py` 可重新生成。独立程序逐项验证证书及另外两种收缩结果。日志见 `periodic.json`、`benchmark.jsonl` 和 `cli.json`。后端整数/分数都保持精确。

## 从原图算符到有理矩阵

在 $V_n=\operatorname{Sym}^{n}\mathbb C^2$ 取单项式基 $v_i=e_0^{n-i}e_1^i$，其范数平方为 $1/\binom ni$。在矩阵元 $D^n_{ij}$ 的系数空间中，每个源顶点作用 $X^t$、每个靶顶点作用 $-X$，来自 $D(u_s g u_t^{-1})$ 的微分。边行列两端分别参加对应顶点的 Gauss 约束。先限定 $H$ 总权为零，再精确消去 $E,F$ 的联立方程。紧连通群 $SU(2)$ 的不变性等价于这三个复化生成元湮灭。顶点的群是直积，故所选标签的全物理空间是这些局部不变子空间的张量积。把所有标签直和即得到该窗口的全部物理空间，包括非平凡绕行扇区和交织子重数。给定图的 spin-network 完备性与 Baez 的有限图论述一致。[Baez, Spin Network States in Gauge Theory](https://arxiv.org/abs/gr-qc/9411007)

Schur 正交性在上述基中给出每个矩阵元的 Haar 范数平方 $\binom ni/[(n+1)\binom nj]$。电项按标签乘以 $\sum_e n_e(n_e+2)/4$。Wilson 乘法由 $V_n\otimes V_1=V_{n+1}\oplus V_{n-1}$ 得到。总指标 $m=i+a$ 的内部二维权空间中，以 $(v_m\otimes e_0,v_{m-1}\otimes e_1)$ 为行，以两个不可约成分为列，变基为

$$
S_m=\begin{pmatrix}(n+1-m)/(n+1)&-1\\m/(n+1)&1\end{pmatrix},\qquad
S_m^{-1}=\begin{pmatrix}1&1\\-m/(n+1)&(n+1-m)/(n+1)\end{pmatrix}.
$$

第一列来自对称张量嵌入，第二列来自反对称行列式。两端单权空间只保留高标签。逐边使用 $S_mD_{n\pm1}S_l^{-1}$，对 Wilson 路径的基本指标闭合求迹；逆向边用 $U^{-1}=\operatorname{adj}U$。窗口丢去 $n'>N$ 的输出，这一步产生的恰是 $P_N G P_N$。用 $H,G_m$ 分别表示有理 Hamiltonian 和 Gram，检验 $G_m>0$ 且 $H=H^t$。精确有理对称合同消元（含无对角主元时的二阶主元）给出 $H-tG_m$ 的惯性，二分包围前两个广义特征值。完整 SDP 为 $\min\operatorname{Tr}(A\Gamma)$，$0\le\Gamma\le I,\operatorname{Tr}\Gamma=2$。在能量本征基中，$\Gamma$ 的对角元取值于 $[0,1]$ 且总和为二，因此最小值为前两本征值之和。这里并列核对 Ky Fan 变分原理。[Fan, Maximum Properties and Inequalities for the Eigenvalues of Completely Continuous Operators](https://pmc.ncbi.nlm.nih.gov/articles/PMC1063464/)

## 实际认证实例

取二维 $L=2$ 周期正方格，八条独立有向边，四个四边形面。每个方向长度二的绕行回路均保留。$N=1,r=1/200,\Lambda=3/2$。完整物理窗维数 63，稀疏 Hamiltonian 有 734 个非零元。真实第一激发在此几何可以来自绕行回路，零耦合第一激发能是 $3/2$。

| 量 | 精确或近似值 |
|---|---:|
| $\ell_A$ | $-159/13107200$ |
| $s_A$ | $9830243/6553600$ |
| $U$ | $-3/360001$ |
| $\epsilon_0$ | $12830525280249/63504887403100000$ |
| $\epsilon_1$ | $11275289640162/1863075150756875$ |
| $d_0$ | $0.000205837392938\ldots$ |
| 低分支 | $1.493738692454788\ldots$ |
| 高分支 | $1.499588325214124\ldots$ |
| $B_L$ | $6891923013880687639840895770267779707/4613874601155709235121659102003200000$ |

令 $F=\sum_pW_p$，$\phi=(1+rF/3)/\|1+rF/3\|$。直接 Haar 积分给 $\|F\|^2=1,\ \langle F^3\rangle=0$，且 $TF=3F$。后一奇矩也可用每条边的中心对称性验证，三个面（可重复）的模二边界在此环面非零。因此 $\|1+rF/3\|^2=1+r^2/9$，其原变分能为表中 $U$。存盘对偶为 $y=3932129/2621440,\ z=4915201/3276800,\ Z=zP_\phi$。两套独立的全物理基底均证明

$$
H-yG_m+z\,G_m v v^t G_m/(v^tG_m v)>0
$$

的惯性是 $(0,0,63)$，$v$ 是 $\phi$ 的未经归一化系数。由 $0\le\Gamma\le I$ 得 $\operatorname{Tr}(Z\Gamma)\le z$，从而 $s_A=2y-z$。$H-\ell_A G_m$ 的惯性也是 $(0,0,63)$。全部等式有理残差为零。二分 19 步给出的端点见日志，第一激发包围的上端有三个严格较小本征值，保留了重数。此处用广义矩阵铅笔的精确惯性来解 SDP 并提取可行下界，记录不包含浮点原始/对偶求解器指标。

### 有限窗到完整电表示

对本环面可用更直接的全补空间界。记 $Q=1-P_N$，$v_*=4r$。补空间至少有一边 $n\ge2$，故 $QGQ\ge(2-v_*)Q$；$\|QGP_N\|\le v_*$。这些是在完整物理空间的界。对原能量不高于 $E_0+D$ 的谱投影 $\Pi$，$E_0\le U$，若 $b=2-v_*-U-D>0$，取 $X=Q\Pi|_{\mathrm{Ran}\Pi}$。有 $(QGQ)X-X(G|_{\mathrm{Ran}\Pi})=-QGP_N P_N\Pi$。移去共同标量之后积分 Sylvester 解，两个半群范数乘积上界为 $e^{-bt}$，给出 $\|X\|\le t_D=v_*/b$。$D=0,\Lambda$ 两者均满足 $0<t_D<1$。取 $D=0$ 或在 $\Delta\le\Lambda$ 分支取 $D=\Lambda$，$P_N$ 在所需低能空间为单射。对其中单位向量 $f$，$K=G-E_0$，有 $\|QKf\|\le t_DD$，且

$$
\langle P_N f,KP_N f\rangle
=\langle f,K f\rangle-\langle Q f,K f\rangle-\langle P_N f,KQ f\rangle.
$$

用 $\langle f,Kf\rangle\le D'$（目标两级时取 $D'=\Delta\le D$），两项绝对值分别不超过 $Dt_D^2,v_*t_D$。归一化损失不超过 $D't_D^2/(1-t_D^2)$。因此压缩上移界 $\epsilon_D=(2D t_D^2+v_* t_D)/(1-t_D^2)$ 覆盖该整个低能子空间。$D=0,\Lambda$ 得 $\epsilon_0,\epsilon_1$。于是若 $\Delta\le\Lambda$，$\Delta\ge s_A-2U-\epsilon_0-\epsilon_1$；若 $\Delta>\Lambda$，从 $d_0=U-\ell_A+\epsilon_0\ge0$ 得 $\Delta>\Lambda-2d_0$。取较小值为表中 $B_L$。可单独从 $\Delta>\Lambda$ 采用更紧的 $\Lambda$，此处使用任务指定接口。

### 独立性与尝试记录

1. 单开放方格分别取 $N=1,2,3$，所得 $2,3,4$ 阶矩阵与角色基底中的对角 $n(n+2)$、近邻非对角 $-r/2$ 逐项相等；$G_m=I$。动机是检验电场归一化、矩阵元内积、逆向边和多个标签间的系数。
2. 两顶点四平行同向边的 $N=1$ 测试产生全物理维数 $1+6+4=11$。全部四边半整数扇区在每端各有两个交织子，其张量积维数为 4，Gram 正定。能检出仅保留单个耦合通道的错误。
3. 直接环面检查先用基本 Haar 积分 $\int\overline U_{ij} U_{ab}=\delta_{ia}\delta_{jb}/2$、$\int U_{ij} U_{ab}=\epsilon_{ia}\epsilon_{jb}/2$，逐项重建 3969 个矩阵入口；随后用各顶点的非交叉不变配对独立生成第二个基底。后者以同向指标的 $\epsilon$ 和异向指标的 $\delta$ 收缩，独立算出完全相同的惯性计数。四个端点按由低到高的负惯性为 $0,1,1,3$。第一次试验错误地要求最后恰为二，改用含重数的正确判据 $n_-\ge2$。
4. 第一次全补空间误差取 $\Lambda=8/5$，得到的正下界约 $1.489$，低于设置的 $1.49$ 检验线。改用 $3/2$ 减小低分支压缩损失，两个分支均严证。此参数来自尝试，不是已知 gap 输入，两分支覆盖任何真实谱隙。机器日志保存最终运行的有理量。
5. 三维 $L=6$、$N=1$ 单层标签便有 $2^{648}$ 个。默认预算提前报告工作量，未执行其稠密组装。一般图上该后端枚举 $(N+1)^{|E|}$ 组标签，在物理基底维数 $D$ 得到后需 $O(D^2)$ 稠密存储，单次稠密惯性至多 $O(D^3)$ 有理算术运算，分数位数另计。$D\le[(N+1)(N+2)(2N+3)/6]^{|E|}$。必要时可调整命令行预算。二维周期实例独立检验数值后端，三维无限格结论使用主报告中的解析构造。
