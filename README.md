# SU(2) excited-spectrum bootstrap research log

固定格距 SU(2) Hamiltonian 激发谱 Bootstrap 的研究整理与复现包。主线是 **三空间维、完整电表示、无外荷 Gauss 物理空间**中的体积一致谱隙；另保留一个二维小环面的完整矩阵验证例。

- **[研究计划与当前结果](RESEARCH_PLAN.md)**：先读这里，了解问题、方法、实际结果和下一步。
- [本轮结论与未解问题](research/2026-12-26-boundary.md) · [完整的十八条双副本链](research/free-exploration/2026-12-26-boundary/replica/README.md)
- [线性读数的剩余协方差](research/free-exploration/2026-12-26-boundary/replica/RESIDUAL.md) · [原始表独立汇总](research/free-exploration/2026-12-26-boundary/replica/row_audit.txt)
- [虚时间符号耗散](research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md) · [先积分相邻两张平面的局部核比](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)
- [局部桥的端点重叠及自由窗口常数](research/free-exploration/2026-12-26-boundary/signs/LOCAL_BRIDGE.md) · [双副本深度与自由对照](research/free-exploration/2026-12-26-boundary/replica/README.md)
- [无需预设中性隙的连续未命中判据](research/free-exploration/2026-12-26-boundary/signs/PERSISTENCE.md) · [开链和闭环的比值](research/free-exploration/2026-12-26-boundary/signs/LOOPS.md)
- [全格单边热浴与连续动能](research/free-exploration/2026-12-26-boundary/signs/REVERSE.md) · [双副本锚点加密](research/free-exploration/2026-12-26-boundary/replica/README.md)
- [局部逆核的衰减](research/free-exploration/2026-12-26-boundary/signs/GREEN.md) · [逐外场比较的反例](research/free-exploration/2026-12-26-boundary/signs/MASS.md)
- [时空协变梯度的低能尾与局域试探态](research/free-exploration/2026-12-26-boundary/signs/TAIL.md)
- [多尺度树路](research/free-exploration/2026-12-26-boundary/signs/MULTISCALE.md) · [看过历史后选方向](research/free-exploration/2026-12-26-boundary/signs/ALIGNMENT.md)
- [短窗排除树输运磁化](research/free-exploration/2026-12-26-boundary/signs/TREE.md) · [时间加倍与固定接触表](research/free-exploration/2026-12-26-boundary/replica/README.md)
- [非负静态权](research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md) · [预留符号与受限奇更新](research/free-exploration/2026-12-26-boundary/signs/RESERVE.md) · [有限切片反例及其概率](research/free-exploration/2026-12-26-boundary/signs/CYLINDER.md)
- [共同切向历史下的双副本数据](research/free-exploration/2026-12-26-boundary/replica/README.md) · [可测读数的解析界](research/free-exploration/2026-12-26-boundary/replica/OBSERVABLES.md)
- [同一份外部中的全层判据](research/free-exploration/2026-12-26-boundary/signs/PRODUCT.md) · [相对中心取向与夹层投影](research/free-exploration/2026-12-26-boundary/signs/STITCH.md)
- [最低接触强度下的时间线](research/free-exploration/2026-12-26-boundary/signs/COLUMN.md) · [十条有限窗符号图链](research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)
- [长时重抽与静态奇函数费用](research/free-exploration/2026-12-26-boundary/signs/LONG.md) · [许多弱读数的反例](research/free-exploration/2026-12-26-boundary/signs/AMPLIFY.md)
- [平行移动与横向传播](research/free-exploration/2026-12-26-boundary/rotor/TRANSPORT.md) · [逐对站点的时空衰减](research/free-exploration/2026-12-26-boundary/rotor/MOVING_WALK.md)
- [中性低谱与异常磁面](research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md) · [固定远端的路径估计](research/free-exploration/2026-12-26-boundary/reveal/DISTANT.md)
- [单通量的二元检验](research/free-exploration/2026-12-26-boundary/signs/MODES.md) · [真实外场反演](research/free-exploration/2026-12-26-boundary/signs/LABEL.md) · [任意外部的对数时间障碍](research/free-exploration/2026-12-26-boundary/signs/UNIFORM.md)
- [有向高斯观测](research/free-exploration/2026-12-26-boundary/signs/GAUSS.md) · [全观测与分位数判据](research/free-exploration/2026-12-26-boundary/signs/ENDPOINT.md) · [细网格正删减失效](research/free-exploration/2026-12-26-boundary/signs/SLAB.md)
- [截面上的磁能与动能](research/free-exploration/2026-12-26-boundary/rotor/README.md) · [单通量面积界](research/free-exploration/2026-12-26-boundary/rotor/STATIC.md) · [全物理空间和任意正耦合](research/free-exploration/2026-12-26-boundary/rotor/VOLUME.md)
- [保留磁能的符号图](research/free-exploration/2026-12-26-boundary/signs/README.md) · [单份图在任意窗长下的连通障碍](research/free-exploration/2026-12-26-boundary/signs/STAR.md)
- [截面选择与磁能损失](research/free-exploration/2026-12-26-boundary/patch/README.md) · [低能密度的镜面检验](research/free-exploration/2026-12-26-boundary/patch/PAIR.md)
- [不要求正负部等重的全物理隙下界](research/free-exploration/2026-12-26-boundary/heat/FULL.md) · [球面 Fisher 耗散](research/free-exploration/2026-12-26-boundary/heat/SPHERE.md)
- [时变外场下的双层奇相关](research/free-exploration/2026-12-26-boundary/heat/BRIDGE.md) · [改进的时间表](research/free-exploration/2026-12-26-boundary/heat/SPEED.md)
- [单通量正负部的热平均](research/free-exploration/2026-12-26-boundary/heat/README.md) · [微分后的 Gauss 约束](research/free-exploration/2026-12-26-boundary/heat/DISSIPATION.md)
- [逐条揭示链路历史](research/free-exploration/2026-12-26-boundary/reveal/RANDOM.md) · [真实真空中的坏块反例](research/free-exploration/2026-12-26-boundary/reveal/RARE.md)
- [有限读数和对数时间检验](research/free-exploration/2026-12-26-boundary/reveal/README.md) · [同通量第二个态](research/free-exploration/2026-12-26-boundary/reveal/SECOND.md) · [三个方向的符号](research/free-exploration/2026-12-26-boundary/reveal/SIGNS.md)
- [开口截面与虚时间插入](research/free-exploration/2026-12-26-boundary/disorder/README.md) · [平直切面的纠缠下界](research/free-exploration/2026-12-26-boundary/disorder/SLAB.md) · [弱耦合的连续群平均](research/free-exploration/2026-12-26-boundary/disorder/FOREST.md)
- [12 月 27 日单通量下界](research/free-exploration/2026-12-26-boundary/membrane/README.md) · [电自旋路径](research/free-exploration/2026-12-26-boundary/electric/README.md) · [三支低能谱和位置复核](research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)
- [虚时间跨界与耦合一的检验](research/2026-12-26-boundary.md) · [长圈轨迹与最低通量谱权](research/free-exploration/2026-12-26-boundary/holonomy/README.md) · [三取向与压力响应](research/free-exploration/2026-12-26-boundary/diagonal/README.md) · [原格上的非线性带荷历史](research/free-exploration/2026-12-26-boundary/gauge/README.md) · [所有剩余弱面同时加入](research/free-exploration/2026-12-26-boundary/stack/README.md) · [穿界层定理](research/free-exploration/2026-12-26-boundary/curtain/README.md) · [任意多处接触的条件](research/free-exploration/2026-12-26-boundary/curtain/MANY.md) · [低能谱与磁极点](research/free-exploration/2026-12-26-boundary/pole/README.md)
- [12 月 26 日免计数下界与弱耦合检验](research/2026-12-26-gap.md) · [均匀格六阶证明](research/free-exploration/2026-12-26-gap/DRIFT.md) · [虚时间判据](research/free-exploration/2026-12-26-gap/TIME.md) · [非均匀格拼接](research/free-exploration/2026-12-26-gap/TILES.md)
- [12 月 25 日局域奇矩审查](research/2026-12-25-local-gap.md)和[完整修订证明](research/free-exploration/2026-12-25-local-gap/PROOF.md)。
- [结果与证据状态](docs/RESULTS.md)：完整二维证书、三维受限对偶、解析谱区间和失败实例。
- [证明依赖与复核范围](docs/PROOF_STATUS.md)：区分有限有理核验、解析证明稿和未完成计算。
- [历史日志](HISTORY.md)：保留路线选择、失败原因和版本演化。
- [复跑说明](REPLAY.md)：一条命令运行关键检查，另一条重放完整有限核验。
- [精确证书账本](results/finite_certificates.json)、[二维完整矩阵证书](legacy/full_backend/torus_2d_L2_certificate.json)与[验证源码](reproduce/)。
- [两能级证书接口](docs/CERTIFICATE_INTERFACE.md)与[真空矩给出的激发上界](docs/MOMENT_GAP_UPPER_BOUND.md)。
- [2026-11-19 论文式 note](paper/research-note-2026-11-19.pdf)及[可编辑 LaTeX](legacy/note_20261119/source/note.tex)。旧稿原样保存，当前结果状态以本页和研究总览为入口。
- [文献关系](docs/LITERATURE.md)、[2026-12-10 整理日志](research/2026-12-10-release-audit.md)和[上传说明](PUBLISH.md)。

## 已经实际算到什么

三维均匀模型在 $`0\le r\le2/9`$ 的全谱下界为 $`\Delta_L/\kappa\ge27/500`$，无需已知低带态数。均匀弱耦合目前有显式有限体积界，体积一致性仍待解决。[新模块复算](REPLAY.md)需单独运行。

在 $`r=1`$，若仅保留穿过单个切面的全部磁项，物理隙至少为 0.85。在三维原格保留全部面，已给出非零中心通量的[有限格面积下界](research/free-exploration/2026-12-26-boundary/membrane/FRAME.md)，并证明[近直线通量路径在低能态中很少见](research/free-exploration/2026-12-26-boundary/electric/PATHS.md)。全谱的体积一致下界仍待证明。

在 $`L\ge8`$ 时，[三支谱的构造](research/free-exploration/2026-12-26-boundary/pole/RENEWAL.md)已推进到 $`r=0.15`$，无平带与纯绝对连续性到 0.1226，零动量标量最低到 0.1017。位置计算包含两个带标记的磁探针，已对[7001 组有理输出](research/free-exploration/2026-12-26-boundary/pole/CHECKS.md)逐项复核。

二维周期格的完整 63 维物理电窗口已有有理矩阵、两能级对偶及独立重建，恢复完整电表示后的下界约为 **1.49373869245**。三维保存了两变量受限对偶的正结果与负结果，以及 Gauss 约束下的低阶连通系数和余项预算。三维大体积的完整矩阵尚未展开。

全体积正 gap、无限体积 GNS 谱识别及可计算性规则在 note 中有解析证明稿；有限程序验证其中的系数和预算，不代替这些分析论证。本文研究固定格距，不包含连续极限的 Yang–Mills 质量隙结论。

## 快速复现

Python 3.11 或更新版本。以下正式入口只用标准库：

```sh
python -O -B -S reproduce/verify_all.py
python -O -B -S reproduce/verify_all.py --full
```

默认检查归档完整性、有限证书数据、单方格上界恒等式、两个 note 核验器和完整二维环面的独立重建。`--full` 追加历史 20 项重放和完整基底基准。程序在临时副本运行，原始研究文件保持原样。

## 阅读与维护

`legacy/` 保存恢复后的历史源文件和原始数据，`archive/` 保留原交付包。历史 TeX 公式可在[论文式 note 的 PDF](paper/research-note-2026-11-19.pdf)中阅读。新结果进入 `research/YYYY-MM-DD-*.md`，同时更新 `RESEARCH_PLAN.md`、结果表和复跑记录。对已有结论的修订要指出受影响的命题与证据，并保留旧记录。

初次整理于 2026-12-10，更新至 **2026-12-25**。本次核查了三维局域奇矩的上下界及三阶消元下界。在 $`r=1/16`$，前一条路线给出 $`2.9938146860\le m\le3.0048543258`$。详见[审查记录](research/2026-12-25-local-gap.md)。新模块有单独的复跑入口。

```sh
python3 -O -B -S research/free-exploration/2026-12-25-local-gap/replay.py
```

## 历史文档公式显示

[适合 GitHub 在线阅读的公式修订副本](docs/RENDERED_REPORTS.md)。原始归档和校验数据保持不变。

## 2026-12-24 补充研究记录

[本次独立探索/协作研究归档](research/free-exploration/2026-12-24-collected/README.md)：固定方格扩基、动量分辨原型、体积能隙及矩形四静态源的整理与复跑，以及有限转移矩阵负回归；不将有外荷或单方格结论视为全谱定理。
[GitHub 数学公式阅读副本](research/free-exploration/2026-12-24-collected/GITHUB_MATH.md)。
