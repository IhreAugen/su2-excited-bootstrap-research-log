# 六阶漂移的独立重建与有限观测误差

[初稿固定版本](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/c88e0b57ffed718763ff2aee206e26662e1de747/paper/no-band-counting-2026-12-27) · [研究计划](../RESEARCH_PLAN.md) · [证明状态](../docs/PROOF_STATUS.md) · [复现](../REPLAY.md)

原均匀三维周期格，$`L\ge6`$，$`N=3L^3`$，$`G=H/\kappa=\sum_e(-\Delta_e/4)-r\sum_p\operatorname{Tr}(U_{\partial p})/2`$。每边为单位三球，取无外荷物理空间。三个问题可以分别核验。

## 六阶计算能否从另一条路得到

[波函数、字符投影和逐块比较](free-exploration/2026-12-27-independent/CERTIFICATE.md)从独立面耦合的真空方程重新生成 8365 行。与旧表逐行比较，全部有理代价一致。对旧程序重建出的 210478 个形式块，210308 个非零块的自旋标记、未舍入 Haar 平方积分与顶点维数因子一致。其余 170 个是 53 行中显式保留的零块。

[初稿定理 1](../paper/no-band-counting-2026-12-27/README.md)的 $`27/500`$ 得到复核。使用逐行有理上界求同一尾项条件的小根，在 $`0\le r\le2/9`$ 得到

```math
m_L\ge0.056678325232.
```

[逐项算术](free-exploration/2026-12-27-independent/evidence/budget.txt)还把这组尾项条件的临界参数夹在 $`0.222353125409`$ 和 $`0.222353125410`$ 之间。它描述估计的适用范围。$`0.223`$ 与 $`0.25`$ 仍失败。

## 慢模式会在观测记录中留下多少信号

[两窗推导](free-exploration/2026-12-27-independent/OBSERVATION.md)取 $`\lambda=m_L`$ 或全偶去真空谱底 $`\delta_L`$，按相应群平均构造记录矩阵。若每个字给定后的端点最大相关至多 $`\gamma\lt1`$，则

```math
z^2\frac{(z-\gamma)_+}{1-\gamma}\le\rho\le z^2,
\qquad z=e^{-R\lambda}.
```

三次根反推在一般二态可逆过程上可取等。原稀疏方案仍适用，平面间距参数要取整数。若全边都可见，另给出不经过隐藏块的短窗构造。$`r=1,L=6`$ 时每窗只需 43 个内部读数时刻，原始字数仍超过 $`10^{362232}`$。

## 只看一个时刻需要多少分辨率

[单时刻对照](free-exploration/2026-12-27-independent/SNAPSHOT.md)在每条边使用 $`8k^3`$ 个字母，$`k=\lceil64\max(1,r)\sqrt N\rceil`$。每份记录取一个时刻，间隔为固定 $`T\gt0`$，给出

```math
\lambda\ge\frac{1-\rho_T}{T+128/k^2}.
```

由此可分清两条路线的代价。单时刻方案的精度随体积提高。两窗允许固定精度和有界的隐藏分量。它们都缺少对真实记录矩阵范数的独立控制，均匀 $`r=1`$ 的体积一致正隙仍然开放。

## 相关工作与参数对照

- [Borgs，定理 3.4 与式 (3.22)](https://doi.org/10.1007/BF01225259)在连续时间格点理论的充分强耦合区给出极限虚时间聚类。[Wichmann 等，式 (1)–(2)](https://arxiv.org/pdf/hep-lat/0112015#page=2)已有对数真空和除去真空因子的激发方程。本文所核验的步骤是对任意物理激发的逐边融合估计与六阶余项。
- [Bhattacharjee 等，预印本 v2 第 40 定理](https://www.preprints.org/frontend/manuscript/45164ff2d060ed374e9d7894f6574814/download_pub#page=142)取 $`H=(2/B)h+\kappa'\sum_p(1-W_p)`$。换成此处的单位，$`r=B\kappa'/2`$，其陈述为 $`0\lt r\lt10^{-6}/24`$ 时 $`1/96\le m_L\le5`$，$`L\ge4`$。[rStation 技术稿 3](https://rstation.ai/problems/yang_mills/papers/3)采用 $`r=8/g^4`$，其强耦合下界换算为 $`3-11600r`$。这里对照两份非期刊文稿的定理陈述，未用作证明前提。
- [Noé 与 Nüske](https://arxiv.org/abs/1211.7103)研究慢过程的变分逼近。[Kovács 与 Tomboulis，式 (18)、(22)](https://arxiv.org/pdf/hep-lat/0108017#page=8)利用固定边界的局部扭转比控制 Wilson 环。原稿的两窗下界需要给定记录后的定量条件混合，奇层不等式则作用于连续时间的整个奇通量物理空间。

## 从空目录复算

Python 3.10 以上，只用标准库。在仓库根目录运行

```sh
D=research/free-exploration/2026-12-27-independent
python3 -BS "$D/replay.py"
python3 -BS "$D/replay.py" --full
```

[入口](free-exploration/2026-12-27-independent/replay.py)默认在临时目录解压存档，重算代价、几何、算术、压力对照和小例子。可用 `--rebuild` 重新生成独立表并作拆边对照。`--full` 还重新执行旧生成器，逐块比较。所有核验均显式抛出异常，关闭 Python 的 `assert` 也不会跳过。单进程，无第三方求解器。早期小样本读回 JSON 数组曾遇到 `TypeError: unhashable type: 'list'`，已在 `solve.as_tuple` 递归还原元组，之后从头计算。块数差异、几何反例及两个预算失败均留在 [evidence](free-exploration/2026-12-27-independent/evidence/)。

[独立表与检查耗时](free-exploration/2026-12-27-independent/evidence/run.txt)为本机实测。初稿、旧表和历史失败记录均保持原样。
