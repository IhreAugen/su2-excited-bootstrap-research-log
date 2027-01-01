# 第二篇　基本面激发如何形成完整的三支低能带

**[英文论文 PDF · 11 页](article.pdf) · [LaTeX](article.tex) · [离线计算包](supplement.zip) · [输入清单](inputs.json) · [重放记录](verification.txt) · [正文核对](check_tables.txt)**

*Three low-energy bands of the SU(2) lattice gauge Hamiltonian in three space dimensions*

取固定格距、无外荷、全部中心通量，有限周期立方格边长 $`L\ge8`$。第 2 至 3 节先从自由能量 3 的面空间构造不变子空间，再把任意低态在其补空间的分量压到零。第 4 至 6 节用两探针的位置系数和 Gram 矩阵处理无限体积极限、谱型和最低点。第 7 节列出有限尺寸误差与能隙包围。

| 耦合 | 结论 |
| --- | --- |
| $`0\le r\le0.15`$ | $`(0,3.04]`$ 内每个有限动量恰有三态，周期真空极限的对应谱子空间有三个分量 |
| $`0\lt r\le0.1226`$ | 极限中该谱段纯绝对连续 |
| $`0\lt r\le0.1017`$ | 有限格最低激发是简单的零动量立方标量，极限谱底等于这支在零点的值 |

在 $`r=0.1017`$，$`2.9982171035392855\le m_L\le2.9982454282774032`$。单一动量点本身在无限体积没有得到可归一化本征态。

### 复算与版本

在本目录使用 Python 3.11 或更新版本的标准库。已用 Python 3.13.8 在独立临时目录重放。保留 `article.tex`、`verify.py`、`inputs.json`、`supplement.zip` 和对应的核对程序，执行

```sh
python3 -BOS verify.py
python3 -BOS check_tables.py | diff -u check_tables.txt -
```

`verify.py` 先校验压缩包的成员和 SHA-256，再解包到临时目录，从存档的有限输入重算并与原记录逐字节比较。可在含固定提交的 Git 仓库用 `python3 -BOS verify.py --build-from ../.. --archive /tmp/paper-II-rebuilt.zip` 从 Git 对象重建，目标路径须为新文件。重建不修改工作树。用 `tectonic article.tex` 或 XeLaTeX 编译正文。

输入版本为 `0d7eb8f05fe191480937b45cf4ba23903cff9e7d`。本次逐项复算位置矩阵的 21 条卷积恒等式、十二步传播的不等式、两种全阶递推及四组正文区间。[表格核对](check_tables.py)另行汇总 8,365 行真空账本。两套递推共享有限输入。十四次插入中有两次标记，位移核到十二阶。全部几何词的重新枚举不在这次重放内，见[原始入口](../../research/free-exploration/2026-12-26-boundary/pole/README.md)、[定源列](../../research/free-exploration/2026-12-26-boundary/pole/ROOTED.md)和[失败参数](../../research/free-exploration/2026-12-26-boundary/pole/next-endpoints.txt)。

下文保留原分稿，末节列出的是成稿前的核查安排。更高成本的几何独立重建仍待进行。

---

## 中文分稿存档　其原题为「第二篇　从基本面到完整的三支低能带」

[三篇的分工](../README.md) · [原稿第 10 页](../no-band-counting-2026-12-27/manuscript.pdf) · [带计算总表](../../research/free-exploration/2026-12-26-boundary/pole/README.md)

**分稿，尚未独立送审。** 第一篇问整个物理谱能离开真空多远。这里问的是靠近自由阈值 3 的所有态怎样随动量变化。每个格点有三个面方向，这是三支色散的来源。相互作用打开以后，还需要证明没有额外的态落进同一能窗。

## 1　要分开证明的三个结论

取三维周期立方格、无外荷 Gauss 子空间、完整边表示。记 $`G=h-rW`$，$`h=\sum_e C_e`$，$`W_p=\operatorname{Tr}U_p/2`$。下面按[已有全阶推导](../../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)组织。有限格取 $`L\ge8`$，无限格取周期真空局域极限的物理 GNS 表示。

| 范围 | 需要证明的命题 | 决定性材料 |
| --- | --- | --- |
| $`0\le r\le0.15`$ | 每个允许动量在 $`(0,3.04]`$ 内按重数恰有三态，偏离 3 至多 $`0.025(r/0.15)^2`$ | 图方程的收敛和补空间排除 |
| $`0\lt r\le0.1226`$ | 相应无限体积谱段纯绝对连续 | 联合谱的完备性及排除平带 |
| $`0\lt r\le0.1017`$ | 有限格最低能态是零动量的简单立方标量，极限谱底由这一支给出 | 所有非零动量的长波差分及其余项 |

在 $`r=0`$ 时自由带是平带，因此后两行不含零点。端点 $`0.1017`$ 的区间为 $`[2.9982171035392855,2.9982454282774032]`$，见[有理结果](../../research/free-exploration/2026-12-26-boundary/pole/refined.txt)。表中各行的范围不可互换。

## 2　从不变子空间得到三条候选分支

在 Haar 常数的商空间写 $`T=h-B`$、$`B=2\Pi\Gamma(F,\cdot)`$，其中 $`F=\Pi\log\Omega`$。本文的 $`B`$ 是线性漂移。以 $`P`$ 投到自由基本面，$`Q=\Pi-P`$。令 $`Y_0 e_p=W_p`$，寻找 $`Y=Y_0+Z`$、$`QZ=Z`$ 和面指标矩阵 $`S`$，使 $`TY=Y(3-S)`$。两边投影得到

```math
Y_0 S=P B Y,\qquad (h-3)Z=Q B Y-ZS .
```

在零耦合 $`Z=S=0`$，逐阶右端只含已知项，$`(h-3)|_Q`$ 可逆。绝对收敛后 $`PY=Y_0`$ 保证列独立。每个动量有三个方向，所以可得三维不变子空间。物理内积要通过真空变换带回，只有在保留 Gram 矩阵时才能谈正交。磁探针测得的位移 $`D`$ 与 $`S`$ 满足 $`D(I+J)=(I+J)S`$，还要控制换基的逆。见[图方程及换基](../../research/free-exploration/2026-12-26-boundary/pole/GRAPH.md)。

三个估计各有分工。[五阶定源列](../../research/free-exploration/2026-12-26-boundary/pole/ROOTED.md)保留初期几次作用内的抵消，[一次返回](../../research/free-exploration/2026-12-26-boundary/pole/RETURN.md)控制高壳回到面空间的代价，[十二步传播](../../research/free-exploration/2026-12-26-boundary/pole/POWERS.md)控制长串连续的基本面插入。随后用[两个无穷和的封闭估计](../../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)把逐阶构造变成真算符。

## 3　为什么不能漏态

设 $`Tu=\lambda u`$，写 $`u=Ya+w`$，其中 $`a=Y_0^{-1}Pu`$、$`Qw=w`$。沿图空间投影 $`I-YY_0^{-1}P`$ 消去 $`Ya`$，得

```math
(h-\lambda)w=QBw-ZY_0^{-1}PBw .
```

先吸收线性传播，再用高阶卷积和换基界。[余向量估计](../../research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)第 5 节给出 $`0\lt\lambda\le3.04`$ 时 $`\lVert hw\rVert_v\le c\lVert hw\rVert_v`$，其中 $`c\lt0.890`$，故 $`w=0`$。这一步和三维子空间的构造合用，才能把至少三态改成恰有三态。此处的数值依赖旧预算，不能以第一篇更大的下界替换该检验。

## 4　从有限动量到无限体积谱型

先在极限中证明三类磁探针张成全部低能子空间，并控制其 Gram 算符的逆。随后把位移表示成动量上的矩阵乘法。单个有限体积本征向量没有给出这一完备性结论。[联合谱证明](../../research/free-exploration/2026-12-26-boundary/pole/BAND.md)第 1 至 3 节处理这两步，第 4 节用分离动量排除平带。[长波比较](../../research/free-exploration/2026-12-26-boundary/pole/BOUND.md)进一步要求余项也带有动量差的平方因子，才可把任意接近零的动量和零点比较。无限格点单个动量的极小值给出谱底，不能直接当作可归一化本征态。

## 5　送审前的独立检查

现有[位置表和重建入口](../../research/free-exploration/2026-12-26-boundary/pole/README.md)中，十四次插入含两次探针标记，位置矩阵只到十二阶。两套预解式程序共用几何面词，下一次核验要从几何生成和空间轨道开始。还需逐项检查谱子空间在局域极限中的完备性和动量交叉集上的测度论证。已有预算在 [0.1227 和 0.1018](../../research/free-exploration/2026-12-26-boundary/pole/next-endpoints.txt) 分别未通过，只说明现有比较不足。

[局域奇矩路线](../../research/free-exploration/2026-12-25-local-gap/PROOF.md)提供低阶交叉检验，宜放附录。它所需的态数输入必须独立于要检验的下界。
