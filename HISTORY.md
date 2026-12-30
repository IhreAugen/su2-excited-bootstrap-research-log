# 研究历史与尝试记录

[研究导读](docs/RESEARCH_GUIDE.md) · [主题索引](docs/TOPIC_INDEX.md) · [研究计划](RESEARCH_PLAN.md) · [当前结果](docs/RESULTS.md) · [复现](REPLAY.md)

以下按可核实的版本和逻辑先后组织。`stage15` 是阶段名，不把它自动解释成日期；未单独保存实验日期的项目不补造日期。旧原件按原字节归档。

## 阶段主线

| 阶段 | 为什么做 | 得到什么 | 原件 |
| --- | --- | --- | --- |
| 早期条件块与重叠块 | 从有限局部谱尝试拼出体积一致下界 | 后文保留为母算符 gap 的辅助输入；本包未恢复早期全部原件 | [note 末节回顾](legacy/note_20261119/source/infinite.tex) |
| 2026-11-14 三空间维全格谱方案 | 同时控制 Gauss 物理低壳、完整补空间和总能误差 | Fourier 真空、Schur 比较、全局秩一对偶及预算 | [三维原报告](legacy/研究报告.md) |
| 无限格点与可计算性 | 统一有限体积下界还不足以识别同一 GNS 的谱上端 | 谱流、局部谱测度、开动量盒和通用系数规则 | [无限格报告](legacy/infinite_su2/研究报告.md) |
| 完整有限后端 | 独立检查物理基底、交织子重数、矩阵和电窗恢复 | 二维 63 维完整周期例及第二基底核验 | [后端说明](legacy/full_backend/README.md) |
| 四阶连通计算 | 分辨非零耦合的质量位移及动量依赖 | 精确四阶系数、几何分类和余项预算 | [连通计算](legacy/novelty_fourth/四阶连通计算.md) |
| Gauss 返回改进 | 原六阶误差大于四阶效应，扫描精度无法补救 | 有符号返回、Haar 维数与入射计数压低主控常数 | [阶段尝试](legacy/stage15/本轮尝试记录.md) |
| 2026-11-19 论文式 note | 按依赖链整理分散证明、代码和证书 | 论文、TeX、尾矩补篇和两组受限对偶复算 | [note](paper/research-note-2026-11-19.pdf) |
| Lin 文献对照 | 让真空矩 bootstrap 对激发谱提供直接计算增益 | 明确 Rayleigh 上界与全格下界的互补接口 | [单方格接口](docs/MOMENT_GAP_UPPER_BOUND.md) |
| 2026-12-10 GitHub 整理 | 形成可阅读、可复跑、可维护的研究仓库 | 本轮新复跑、准确账本、结果分级和发布包 | [整理日志](research/2026-12-10-release-audit.md) |

## 尝试、失败位置与适用范围

| 尝试 | 动机 | 原记录中的结果与限制 |
| --- | --- | --- |
| 旧全空间无符号余项 | 建立四阶效应的基线 | 比较点的六阶预算约 $`3900646`$，不能分辨目标符号；加密动量网格不解决范数损失 |
| Gauss 入射边与无叶支撑计数 | 排除不可实现返回 | 全阶返回收费先改善至 $`1/6`$，再至 $`1/9`$ |
| 同时保留两侧 Haar 维数 | 恢复丢失的 Fourier 衰减 | 全阶收费进一步至 $`1/12`$ |
| 精算首阶返回 | 使用通道能量分母和表示维数 | 首阶至 $`1/64`$；在 $`r=1/2500`$ 采用保守余项常数 $`592303`$ |
| 直接计算有符号六阶 | 判断是否必须完整枚举才能改进 | 已核对单、双面通道；完整六阶系数未完成 |
| 位移加权误差 | 无权误差会淹没小动量涨幅 | 获得全动量比较；四阶符号预算在 $`1/1800`$ 通过，在 $`1/1100`$ 失败 |
| 偶环面奇阶消失外推 | 希望简化全部体积 | 奇周期不能直接用棋盘二着色；改用稳定簇半径和高阶余项 |
| 二维惯性重数判据 | 隔离前两级 | 曾误要求最后上端恰有两个负本征值；修正为允许重数的至少两个 |
| 二维窗口从 $`8/5`$ 改为 $`3/2`$ | 减小低分支压缩损失 | 下界从约 $`1.48985`$ 改为 $`1.49373869`$；两分支始终保留 |
| 三维低阶受限对偶 | 测试原真空试探和账本 | 小耦合有正值；$`r=1/64`$ 的 $`L=6,8`$ 为负，瓶颈在真空投影控制 |
| 三维完整矩阵穷举 | 测试最小电窗是否可直接运行 | $`L=6,N=1`$ 已有 $`2^{648}`$ 标签，在资源预检退出 |
| 只传零动量最低态 | 尝试证明 GNS 谱上界 | 单态局部权重随体积消失；改用开动量盒的正谱权重 |
| 通用高阶精度搜索 | 检查可计算性规则的实用范围 | 低阶见证运行成功；更高精度遇到预算时返回 `incomplete` |
| 单方格真空矩上界 | 用局部关联直接控制相对激发能 | 早期报告已有解析输入；独立矩 SDP 优化仍是下一步 |

对应原始记录集中在 [stage15 尝试](legacy/stage15/本轮尝试记录.md)、[完整后端](legacy/full_backend/README.md)、[无限格报告](legacy/infinite_su2/研究报告.md)和[受限搜索失败](legacy/linked_supplement/oracle_incomplete.json)。不同阶段的返回常数和参数域不能混用。

## 本轮纠正的总结口径

1. 整个项目已经生成过完整物理矩阵；未展开的是三维大体积的完整矩阵。二维后端验证例必须保留在成果清单。
2. 单方格 Rayleigh 上界是已有路线的重新提炼。新增待做任务是认证其真空矩输入，不以重新讲解计算新结果。
3. 精确六阶余项常数不等于完整六阶展开系数。
4. 有限脚本通过不替代统一解析估计与 GNS 连接；后者保留证明稿和具体依赖供审读。

## 2026-12-24 阶段补录

[本次独立探索/协作研究归档](research/free-exploration/2026-12-24-collected/README.md)：固定方格扩基、动量分辨原型、体积能隙及矩形四静态源的整理与复跑，以及有限转移矩阵负回归；不将有外荷或单方格结论视为全谱定理。

## 2026-12-25　局域奇矩与三阶消元

[十二项审查与反例](research/2026-12-25-local-gap.md) · [修订证明](research/free-exploration/2026-12-25-local-gap/PROOF.md) · [本轮完整复跑](logs/2026-12-25/full.json)

独立重建了自由壳、二阶简并微扰和遗漏低态的反例。修正了整列支撑与单项支撑的混用，补足无限格点动力学和两块预算的区间论证。旧三阶消元漏算低块的结果保持撤回。六行主控的 120 个字段逐项相符，首次复核时的浮点误差和三个预算失败案例均留档。新高阶计算暂停于几何枚举。

## 2026-12-26　从低带计数转向全谱估计

[研究记录](research/2026-12-26-gap.md) · [全谱漂移](research/free-exploration/2026-12-26-gap/DRIFT.md) · [虚时间](research/free-exploration/2026-12-26-gap/TIME.md) · [共边块](research/free-exploration/2026-12-26-gap/TILES.md)

保留 12 月 25 日的窄窗与消元记录。将真空多重面簇推进到六阶，单独计入六周期绕行，体积一致正下界延伸到 $`r=2/9`$。从精确真空反推原范数的必要条件，转而检验任意耦合的热核比较和非均匀块拼接。均匀大参数仍缺带外部边界的局部方差界。保留六阶和时空盒的负对照。

## 2026-12-26　沿虚时间路线控制跨界关联

[研究记录](research/2026-12-26-boundary.md) · [计算入口](research/free-exploration/2026-12-26-boundary/replay.py)

从均匀格 $`r=1`$ 的跨面关联开始。逐邻居取最坏边界的行和在[两边](research/free-exploration/2026-12-26-boundary/WIRES.md)和[六边](research/free-exploration/2026-12-26-boundary/stars/README.md)检验中失败。改为保留整段外部历史，得到单面条件方差和带荷路径估计。展开法控制了一批任意阶的支撑，仍缺少普遍的绝对求和。

[整张穿界层](research/free-exploration/2026-12-26-boundary/curtain/README.md)用横档旋转和私边衰减先得四度物理隙 0.55，再用逐顶点共轭不变性提高到 0.85。把它接回原格时，未选连接的重叠段一度少计双荷，旧预算作废。[重算](research/free-exploration/2026-12-26-boundary/curtain/BRIDGE.md)保留两套可行常数及错误输出。原格只在写明的接触、圈数和重数条件下得到了累积量界。

[压力](research/free-exploration/2026-12-26-boundary/bulk/FOURTEEN.md)和[磁响应](research/free-exploration/2026-12-26-boundary/pole/README.md)用两套坐标逐词核对。零动量标量能量和[绕行线单位长度能量](research/free-exploration/2026-12-26-boundary/string/README.md)均算到十二阶。小耦合另用不变图空间排除低带外的态，再比较动量。对 $`r=1`$ 均匀格仍只保留部分结果。

## 2026-12-26　对接触位置求和，保留多点累积量

[任意位置](research/free-exploration/2026-12-26-boundary/curtain/PARTNERS.md) · [双荷](research/free-exploration/2026-12-26-boundary/curtain/TWO_CHARGES.md) · [空间指数](research/free-exploration/2026-12-26-boundary/curtain/TILT.md) · [接回原格](research/free-exploration/2026-12-26-boundary/curtain/MANY.md)

将正矩阵逆按简单路径展开，对所有位置求和。分开保留共同方格和两根动能后，三度双荷费用从 0.74 提到 0.92。普通位置的首次区间放大失败，改用二阶导数控制。四边版剩余 0.008475 的积分余量。[数值积分](research/free-exploration/2026-12-26-boundary/curtain/quadrature.txt)另比较粗核、证明所用核和原核。

多点采用张量积中同时去真空投影的切口来保时间指数，再以小复源控制最远两点的协方差。指数可以与阶数无关，前因子仍增长。重数为二且接触稀疏时，已容许同层多个开边和整张平行面。[分拆测试](research/free-exploration/2026-12-26-boundary/curtain/incidence.py)修正了初版置换循环的错误计数。三维均匀模型在 $`r=1`$ 的全谱结论未变。

### 2026-12-26　穿界层之间的全部磁面

[分层全格](research/free-exploration/2026-12-26-boundary/stack/README.md)在给定横档角速度下使用两端确定的移动坐标。局部对数方程不再限制插入次数，控制两个角速度导数后恢复端态关联。单个偶激发接收四奇输入时，首次估价少计了四个可能的输出位置，修正为[两部分之和](research/free-exploration/2026-12-26-boundary/stack/EXPONENTIAL.md)。对隔层穿界面取一、其余面取 0.001 的模型，物理隙下界 0.22 通过，0.25 的同半径试算失败。[检查与失败记录](research/free-exploration/2026-12-26-boundary/stack/CHECKS.md)保留可复算的不等式和对照。

### 2026-12-26　原均匀模型的任意带荷历史

[共同 Brownian 转动](research/free-exploration/2026-12-26-boundary/gauge/ROTATION.md)保留全部外部与夹角路径，再用[带噪观测](research/free-exploration/2026-12-26-boundary/gauge/CHANNEL.md)估计二分角和单边条件方差。由此去掉带顶点荷观测在同侧跨时刻相乘的限制。整体中性时，后窗单一自旋可用基本表示的估计。不同自旋相消使同一估计失效，改用[热核倒数积分](research/free-exploration/2026-12-26-boundary/gauge/mixed.txt)，另有[独立浮点积分](research/free-exploration/2026-12-26-boundary/gauge/independent.txt)。

### 2026-12-26　原格长圈和通量最低态的可见度

[连续观测](research/free-exploration/2026-12-26-boundary/holonomy/FILTER.md)需要同时保留混合导数及前缀和观测共用的噪声，省掉任一项的版本都在[有理例子](research/free-exploration/2026-12-26-boundary/holonomy/jets.txt)中失败。多个字逐条按轨迹条件化，避免重复支付圈数。另从[短时间桥](research/free-exploration/2026-12-26-boundary/holonomy/BRIDGE.md)着手估计整个低能谱权，和[变形后能量](research/free-exploration/2026-12-26-boundary/holonomy/WINDING.md)比较。固定参数时首次能证明低于 $`0.743L`$ 的周长为 58。直线探针读出的最低态权重指数消失，故不能假设它有体积无关的正重叠下界。

### 2026-12-26　对角反射和闭合面的线性响应

[分层的两侧权重](research/free-exploration/2026-12-26-boundary/diagonal/AXIS.md)保留了各取向的交叉项。只用一侧权重时有 [2198 个整数反例](research/free-exploration/2026-12-26-boundary/diagonal/CHECKS.md)。普通环面上的对角平面不分隔空间，改用[双覆盖上的反射](research/free-exploration/2026-12-26-boundary/diagonal/MIRROR.md)证明压力密度比较。[在局域极限中求导](research/free-exploration/2026-12-26-boundary/diagonal/LIMIT.md)给出几乎所有正耦合处的线性控制。有限盒 Hessian 的一致有界性仍待证。

## 2026-12-27　从截面翻转到电通量路径

在真实均匀格上用[虚时间路径变换](research/free-exploration/2026-12-26-boundary/membrane/ROTATE.md)翻转整层。先用三个等耦合星把面积系数从 $`4\sqrt2`$ 降到 3.99，再由[定向压力](research/free-exploration/2026-12-26-boundary/membrane/STAR.md)和[顶点标架](research/free-exploration/2026-12-26-boundary/membrane/FRAME.md)降到 3.17145。改变量包括能同时使用的截面数。给两个端点的信息过多，即使[自由点](research/free-exploration/2026-12-26-boundary/membrane/SIGN.md)也几乎能辨认整层翻转，于是改用分开两个时刻的条件奇相关。

[任选边集](research/free-exploration/2026-12-26-boundary/electric/README.md)的电能支撑由空间反射得到，随虚时间提高电标记权重，允许面和路径大量重叠。沿每个截面记第一次经过的位置能控制近直绕行，转弯稀少的长路径也能控制。直接按每步五种选择求和发散。

### 2026-12-27　低能带与位置计算

为复核[分位置极点](research/free-exploration/2026-12-26-boundary/pole/CHECKS.md)，在普通坐标逆中用四条奇边的必要条件限制 Laurent 范围，同时保留宽范围实现。中断后重算两个未完成分片。总插入十四阶的 6051 组与反向传播字节相同。固定一输入面的五阶列另经两条路线核对。新主控保留连续十二步的电能约束。修正了独立检查中把未缩放项误乘半径比的问题。0.1018 的排序和 0.1227 的无平带比较仍未通过。

### 2026-12-27　开口截面、连续规范旋转与方格检查

将[删面代价](research/free-exploration/2026-12-26-boundary/disorder/DELETE.md)放到同一插入的两侧，利用中心翻转与边界磁势反对易，获得低谱压缩的指数界。由边界标签分块和对[连续规范群平均](research/free-exploration/2026-12-26-boundary/disorder/FOREST.md)得到两种独立的纠缠下界。[孤立方格的中心交错和](research/free-exploration/2026-12-26-boundary/disorder/SQUARE.md)在 $`r=10^4`$ 初算为负，原误差不足以判号。保留初算并提高精度，加入完整残差、下界矩阵惯性检验和一维方程的独立渐近证明。

### 2026-12-27　有限读数与通量第二能量

为避免探针重叠随体积消失，把输入改为[稀疏网格上的定时读数](research/free-exploration/2026-12-26-boundary/reveal/README.md)，得到了对数时间的等价判据。四态试验中带噪读数的平均预测虽好，最坏字仍未通过条件门槛。原模型用给定每个字后的逐组耦合另证收缩。另由保留大值的中性函数证明通量第二态下界和假想失隙时的三符号极限。最大相关仍待控制。

[固定耦合推广](research/free-exploration/2026-12-26-boundary/reveal/SCALE.md)把隐藏组的时间步调整为 $`1/\max(1,\sqrt r)`$。自由模型两团端权给出对数窗长的限制。另按 GitHub 返回的数学源码去掉两处行尾转义。

逐条揭示时，本想直接用最大分量预测力的指数矩控制方差。由[有序层内的有限方形](research/free-exploration/2026-12-26-boundary/reveal/RARE.md)与局部转动，证实这条统一矩路线在原格上失效。保留允许按体积增长的尾条件、随机切口和小分量修正。

### 2026-12-27　从端点翻转到热平均

[双层尝试](research/free-exploration/2026-12-26-boundary/heat/BASE.md)先控制任意时变外场，又在静态问题中以两份平方密度替代点到点路径。将它用回原格，发现对 Gauss 约束[先逐边求导](research/free-exploration/2026-12-26-boundary/heat/DISSIPATION.md)，可以避免一阶比较中一些重复开销。保留四次 Fisher 项后，沿同一个截面从末时刻倒推。定向星输入不变，面积系数历经 3.17145、1.583、1.443、[1.33260](research/free-exploration/2026-12-26-boundary/heat/ACTION.md)。整层热平均的面积损失尚在。

### 2026-12-27　时变热桥

静态层隙不能直接移到时变夹层。[条件密度的连续性方程](research/free-exploration/2026-12-26-boundary/heat/BRIDGE.md)保留热平均时损失的流速平方，再用 Hessian 的迹控制起步。只保留中间顶点时，[逐行耗散系数](research/free-exploration/2026-12-26-boundary/heat/SPEED.md)相应改为 $`16/13`$。15 时间单位的端权比面积系数从 4.6 经过 3.02 降至 2.25。

### 2026-12-27　从单通量到中性激发

对[一般本征函数](research/free-exploration/2026-12-26-boundary/heat/FULL.md)，正负部的范数无需相同。分别热平均到 Haar，耗散同时使用 Hessian 的迹和无迹部分。对 $`r=1`$ 的全物理隙，原体积指数系数 25.2 降至 1.605。对弱耦合，系数随 $`\sqrt r`$ 的比较也保留。独立重建了这次使用的压力矩阵。

### 2026-12-27　保留跨面磁能

按[磁势下尾](research/free-exploration/2026-12-26-boundary/patch/WALL.md)追踪整个传播，确认强制清空固定层的热平均有面积障碍。[独立随机的弯曲截面](research/free-exploration/2026-12-26-boundary/patch/LOCAL.md)也可按粗标签排除若干类逐支比较。为用镜面正性专门检验一对低能密度，将[密度差](research/free-exploration/2026-12-26-boundary/patch/PAIR.md)调成正比于 $`\Omega\psi`$。小图只留一对横边时，不足以发现把必要条件错误加强为掩码本身含截面的问题。增加到两对横边后得到反例。

GitHub 返回的[镜面对应式](research/free-exploration/2026-12-26-boundary/patch/PAIR.md)把行尾的单个空格转义加倍。将箭头两侧改为显式数学间距，重新核对实际返回内容。

### 2026-12-27　保留磁能的符号条件律

对[有限接触投影](research/free-exploration/2026-12-26-boundary/signs/GRAPH.md)推导无外场条件律、单份和双份翻转比较。随后用[真空中平面穿越](research/free-exploration/2026-12-26-boundary/signs/STAR.md)否定单份图在 $`b\ge2`$ 时具有足够小分量的设想。任意窗长的上界均已纳入，长窗无需公共端点。保留小分量的条件推导，以便比较改变读数方式后的图。

### 2026-12-27　直接控制条件密度的磁能

建立带平行移动的方格[条件动能支撑](research/free-exploration/2026-12-26-boundary/rotor/MAGNETIC.md)，保留全部自旋。结合带权微分 Gauss 和加速起步的热桥，单通量、时变截面和全格三套估计分别更新。[复现说明](research/free-exploration/2026-12-26-boundary/rotor/README.md)保留被拒绝的配方参数、网格试算问题及独立核对。原热平均和压力证书继续保留。

## 2026-12-27　从正权表转向有符号的坐标响应

核验并接入独立推导的[接触稀释](research/free-exploration/2026-12-26-boundary/signs/THIN.md)和[逐渐观测](research/free-exploration/2026-12-26-boundary/signs/GAUSS.md)。前者给出短窗横向界。随后从相邻表的七份高斯增量算出联合响应，在原周期格分色并在开方格做穿越，证明[充分细网格的割重障碍](research/free-exploration/2026-12-26-boundary/signs/SLAB.md)。逐项小概率估计起初只覆盖 $`2^{-40}`$，保留共用噪声的交叉项后放宽到 $`1/128`$。另用[单站桥的交叉比](research/free-exploration/2026-12-26-boundary/signs/ENDPOINT.md)对全强度给出显式窗端误差，推得只需边缘矩的判据。大分量不说明物理隙趋零。

## 2026-12-27　异常方向和对数时间下的取向辨认

接入[局部重抽与二元检验](research/free-exploration/2026-12-26-boundary/signs/MODES.md)，补强冻结层的三方向转动估计以及边缘矩的反向比较。从任意外部的 $`\log\log n`$ 范围出发，先用真实两侧面元的不匹配作[高阶球谐反演](research/free-exploration/2026-12-26-boundary/signs/LABEL.md)，再用极分解与[奇数次数外推](research/free-exploration/2026-12-26-boundary/signs/UNIFORM.md)推到所有连续外部的 $`a\log n`$ 范围。记录首次矩阵检查中对权块实性的错误假设和修法。两点枚举表明只靠投影结构无法改小顺序重抽比较中的常数 4。

## 2026-12-27　从异常磁面的概率到带任意端点的算子估计

核对[中性筛查](research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)的读面顺序、熵、低谱截断、两份条件历史及分割树。另以[远端单侧条件](research/free-exploration/2026-12-26-boundary/reveal/DISTANT.md)重证较长窗口估计，给出重复访问界。若同时固定左右端再要求全段异常概率很小，直接让一个端点在异常区便会失败。

## 2026-12-27　恢复计算与横向传播

按保留文件核对暂停的四组进程与输出前缀后原地恢复。另接续[平行移动的分部积分](research/free-exploration/2026-12-26-boundary/rotor/TRANSPORT.md)，补出全部球谐和单侧外场证明。用[时间有序乘积](research/free-exploration/2026-12-26-boundary/rotor/MOVING_WALK.md)控制同场二阶矩。若逐条行走先取绝对值，正交转动只剩标量行走，无法得到相同衰减。

## 2026-12-27　检验共同符号的信息来源

复核[长时标签](research/free-exploration/2026-12-26-boundary/signs/LONG.md)，明确互信息增长针对半程，补充分格的连续版本和固定中心窗外历史的选路界。用放大后截断的物理试探把静态费用的平方损失去掉。构造[固定强度的三球分块例子](research/free-exploration/2026-12-26-boundary/signs/AMPLIFY.md)，说明长时判别饱和未必给出单一慢函数。

## 2026-12-27　最低接触强度和单份图计算

由[接触测量](research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)分开统计内部连通与端点影响。十条正式链和两个测试批次全部留存。核对暂停前缀、独立热核、原接口的七组输出和有限符号表。另以三次指定接触取得任意初值的密度下界，结合重置后的[命中更新式](research/free-exploration/2026-12-26-boundary/signs/COLUMN.md)证明对数窗障碍。

## 2026-12-27　切向历史与法向截面的相容性

加入[条件重抽证明](research/free-exploration/2026-12-26-boundary/signs/STITCH.md)和[全层乘积](research/free-exploration/2026-12-26-boundary/signs/PRODUCT.md)。前者保留给定接触记录后改变的条件律，并在固定纵线乘积时证明整块投影衰减。后者用正半定规划的乘积性质和预解算符得到单通量比较，给出随机快层的严格区分例。补充端点图删键的适用范围。

## 2026-12-27　切向历史条件副本

发布[初批双副本数据](research/free-exploration/2026-12-26-boundary/replica/README.md)、连续时间粒子更新源码、共同初值的解析偏差、非对角 Green 核矩证明、失败记录与校验。核对六组先导输出、独立字符矩、各行壳层及暂停前缀。固定表两项奇核保留原值，排除常规统计。

## 2026-12-27　最优权符号和切向历史

证明[非负权](research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md)和独立的谱函数比较，收紧全层代价的常数。加入[预留层更新及标量磁化证明](research/free-exploration/2026-12-26-boundary/signs/RESERVE.md)，将[反例](research/free-exploration/2026-12-26-boundary/signs/CYLINDER.md)扩到任意有限个切向时间片，单列构造事件的概率和未知物理态平方权下的代价。

## 2026-12-27　树路径短窗界与两条对照链

[按深度揭示树路](research/free-exploration/2026-12-26-boundary/signs/TREE.md)将宏观信号排除扩到非线性单路径读数，用短时桥密度比把完整过去行放回条件。另将[加长时间与固定表的原始数据](research/free-exploration/2026-12-26-boundary/replica/data/controls/raw.sha256)并入聚合复核，正式记录累计 127488 行。

## 2026-12-27　从树路到全历史的方向选择

[逐尺度揭示](research/free-exploration/2026-12-26-boundary/signs/MULTISCALE.md)取消固定阈值，保留真实低能平方权。[逐块选轴](research/free-exploration/2026-12-26-boundary/signs/ALIGNMENT.md)允许使用所有切向场，限制沿单位方向的持续强对齐。补上[有限压缩权逼近](research/free-exploration/2026-12-26-boundary/signs/WEIGHTS.md)的定量误差。

## 2026-12-27　集中振幅使整体下界失效

[时空局部盒](research/free-exploration/2026-12-26-boundary/signs/TAIL.md)逐单位时段提取接近完全对齐的键，先固定盒外路径和端点后再控制小本征值。反向用球内存活和分离试探场得到同阶概率指数。

## 2026-12-27　局部逆核与球面约束

[按好区域的长度加权](research/free-exploration/2026-12-26-boundary/signs/GREEN.md)证明固定端点下的局部响应衰减。[改变快速周期的符号比例](research/free-exploration/2026-12-26-boundary/signs/MASS.md)后，给出了逐历史比较失败的显式构造。

## 2026-12-27　反向热浴与第十四条生产链

[降低高电谱动能和双重交换子](research/free-exploration/2026-12-26-boundary/signs/REVERSE.md)给出全格反向比较，另附非局域检验例。[锚点加密](research/free-exploration/2026-12-26-boundary/replica/data/mesh/raw.sha256)增加 9216 行，累计 136704 行。

## 2026-12-27　用虚时间上的连续未命中检验低能集中

[持续概率](research/free-exploration/2026-12-26-boundary/signs/PERSISTENCE.md)区分均值和多次检验，把中性问题缩小到低动能函数是否集中于未命中区域。[开链闭环比较](research/free-exploration/2026-12-26-boundary/signs/LOOPS.md)给出有限时长充分条件，定量控制切向截窗、远端自由化和三球分格。

## 2026-12-27　局部端点重叠和两条对照链

[固定法向端点](research/free-exploration/2026-12-26-boundary/signs/LOCAL_BRIDGE.md)后，把奇函数的均值损失与层内热浴分开。借助条件方差单调性，放回真实真空时不付额外桥密度因子。[两条对照](research/free-exploration/2026-12-26-boundary/replica/data/depth/raw.sha256)使正式记录累计 147648 行。

## 2026-12-27　虚时间有向传播的两种检验

[初态二元检验](research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md)将待控量改为真实开链上的累计耗散。[局部块的奇偶核](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)保留内部切向路径的抵消。记录首版人工测试核破坏反号对称的失败，保留为负例。

## 2026-12-27　补齐边长八的第二条链及独立复算

[续跑文件](research/free-exploration/2026-12-26-boundary/replica/data/second8/raw.sha256)与日志通过暂停前缀核验。正式生产累计 159936 行。[另一套汇总](research/free-exploration/2026-12-26-boundary/replica/row_audit.py)复核 1037 组均值和标准误，保留首版误读字节数的失败记录。

## 2026-12-27　续跑队列全部结束

四组暂停任务在核对后原地恢复。接触图的 `s10t8b` 和双副本的 `6b, 8b, deep6` 已核验暂停前缀，保留原始字节。新增的[粒子数对照](research/free-exploration/2026-12-26-boundary/replica/data/particles/raw.sha256)结束后，正式记录累计为接触图 160128 行、双副本 168000 行。两条先导轨迹从源码重建，原始记录和日志均逐字节吻合。研究计划及[阶段结论](research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md)已将物理下界的未决输入与有限窗诊断分开。

## 2026-12-27　按物理问题重排研究入口

以 `8cce120` 为整理基线。新增[从两能级证书到虚时间的导读](docs/RESEARCH_GUIDE.md)和[主题索引](docs/TOPIC_INDEX.md)。首页提炼当前结论，原始研究页、证书、反例与数值记录保留原位。计划区分直接控制全谱与分别处理两扇区的验收条件，结果表标明 11 月六阶余项和后来标量极点系数的关系。

在基线独立副本按[分项入口](REPLAY.md)重放早期核心 7 项、奇矩 6 组共 120 个字段、漂移预算及交叉检查、7 个虚时间和低带模块的选定检查。有限核验通过。本次只整理已有成果，未增加新的物理能隙声明。

## 2026-12-27　从研究记录整理成论文初稿

以 [1526b73](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/1526b739adfcd759ad6ce26a150f8f085565f369) 为材料基线。新增[无需低能带计数的下界与虚时间判据](paper/no-band-counting-2026-12-27/README.md)。用同一真空变换串联生成元估计和两窗相关，分离有限证书、低带定位与全谱下界。附录给出六阶连通计算和条件桥的证明，另附独立求和程序与有理输出。原始研究文件、失败记录和 11 月稿保留原位。均匀耦合一处的体积一致正隙仍然开放。

## 2026-12-27　六阶独立重建和观测误差

以 [c88e0b5](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/c88e0b57ffed718763ff2aee206e26662e1de747) 为基线。新增[波函数重建、逐块比较和两种观测界](research/2026-12-27-independent.md)，保留初稿和原始表。原表中 53 行的块数差异全部由 170 个零块解释。原模型 $`0\le r\le2/9`$ 的下界提高到 $`0.056678325232`$。两窗结论加强到三次根，引入单时刻对照。$`r=1`$ 的跨窗衰减尚未证明。

## 2026-12-28　分离论文与证明记录

[论文分支](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper)保留综合稿并拆为三篇。第一篇的独立正文、两种六阶计算和离线复算包见 [fe75067](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/commit/fe750673c9a233c81d5e2c9846e66572bafe07cb)。第二、三篇为分稿。

[研究主线](research/2026-12-28-periodic.md)转向完整周期热迹。在四向加倍间保留三个中间盒，放宽初始缺陷的充分条件。原格压力差的首项可由开带与闭带相减得到。仍缺 $`r=1`$ 的热迹比值。重启递推中超过适用范围的输入已改为显式失败，保留相邻失败点。

[截断误差](research/free-exploration/2026-12-28-periodic/THERMAL.md)将试验比值限制在有限电表示内。先分别检查单边热迹和整个低能投影，再用外荷下界识别一定体积内的运动学压缩真空。$`L=T=6`$ 时保留至自旋 3 的预算不足，至 $`7/2`$ 通过误差检验，未将误差检验当作热迹比值通过。

[回到跨界关联](research/free-exploration/2026-12-28-periodic/networks/README.md)。从原块树和双插入网两条独立估计出发，把两类接触及重复出现的回路作同一递推。补计边长 6 的直方管，纠正交长卷积的系数次序并用另一种积分逐项核对。原有立方体和单网的结果保留。

[小周期绕行与反号穿线](research/free-exploration/2026-12-28-periodic/periods/README.md)。独立几何复查 366036 个平移类，按奇数总阶修正实坐标算法的左右分割，两套有限能量输出完全相同。单层平面定为一个连续高度积分，证明面积率存在并给出有理区间。

[绕行第二项](research/free-exploration/2026-12-28-periodic/defect/README.md)。先对空间层的非真空子空间作四阶展开，再取时间极限。自旋投影与球面热算子核对 510 种局部次序。新积分重建边长 3 到 6 的已有分数，另给 7、8 的新值。相对修正随周长线性增长，首项不能提供固定耦合的体积一致相对近似。

[全周期负号与首个有限周长修正](research/free-exploration/2026-12-28-periodic/frequency/README.md)。先按外端点合并内部事件，保留 Hilbert–Schmidt 范数中的交叉项。普通三次幂的残差过大，改用六次试探多项式。保留 67 个指数模态、六个有理函数、零频及非零频率的核对。通过平方迹和 Beta 积分把 $`L=9`$ 的比较延伸至全部大周期。

[横向换边和多次插入](research/free-exploration/2026-12-28-periodic/hopping/README.md)。在两个周期之间先消开链，再作分段求和。固定小正耦合时，两方向的简并解除，横向移动使指数率的首次修正由负变正。两套电算法独立于分段公式核对 12 个弯折环，走法数核对到 24 步。在耦合为一处，对保留的短段给出逐周期上界及指数率区间。

[从固定加倍到任意伸长](research/free-exploration/2026-12-28-periodic/ratios/README.md)。以两权重的极值分布替代一般伸长中的粗界，用多个已走过的盒校验后续方向。保留 13 组条件、整数与 Arb 两份核验、失败步长及破坏证书的测试。最小的候选只需 $`3\to4`$ 两个盒。

[加入四条绕路及热态熵](research/free-exploration/2026-12-28-periodic/entropy/README.md)。删去一条边后的带荷迹与整格迹之间可以量化差额。结合无外荷单态重数和独立面符号，原先在 $`L=T=6`$ 上预算不足的 $`2j\lt7`$ 截断已能用于两组判据。固定同一候选列分别移除三项改进，保留负余量。

[边长四的试探能量](research/free-exploration/2026-12-28-periodic/face/README.md)。保留单面振幅的九个有理系数，通过二维层的短环分量和余项平方和估计三维周期积分。用 Catalan 矩和占据数重算全部关键输入，附四个破坏试探系数的检查。

[排除一个过粗的试探态](research/free-exploration/2026-12-28-periodic/hinges/README.md)。将 32 个条件独立链路按唯一的相邻面对连接，精确消去变分一次项中的干扰。保留两种条件矩证明、全部导数重叠计数和三组未达标步长。给定面乘积态即便积分没有误差也过不了已设定的检验。

[相邻盒检验通过至 7/20](research/free-exploration/2026-12-28-periodic/overlap/README.md)。将压力系数和双变量重叠表用作有限向量的矩阵元，借小盒算子下界控制残差。两种逐词算法重算到十三阶，全部 1237 组一致。另核实 2187 种通量线与方格的乘积、两组 154 阶有理矩阵和两种热迹尾界。$`T=57`$ 通过，固定其余参数时 53 和 62 失败。在均匀格上首次把相邻盒判据推到完整体积一致结论 $`L\ge3,\ m_L\ge1/380`$。

[双盒下界提高到 0.368](research/free-exploration/2026-12-28-periodic/boost/README.md)。对低电能环态加入一次磁像，逐个核对二次磁乘的奇边集合，保留 324 个共有集合的交叉项。改用带截距的逆电能估计。在新目录重算两种十三阶系数表，另核对 74 项带检查器的输出、154 阶局部支撑线、16 条路径和 597 个有限周期。保留初选压力余量、步数及热迹时间失败点。

### 2026-12-28　[用一条短边启动四个方向](research/free-exploration/2026-12-28-periodic/thin/README.md)

逐坐标比较将上估物理热迹的空间盒由 27 个格点缩到 18 个。保留 11 份从周期 3 起覆盖的路径、两份检查器和六个失败样本。

### 2026-12-28　[短盒的 2370 列和高能余空间](research/free-exploration/2026-12-28-periodic/projections/README.md)

补齐长度 2、3 的中心通量，证明平移算子在常数正交补和中性压缩子空间的两条界。保留两份精确收缩源码、非零投影表、逐行占优权重和五项拒绝试验。

### 2026-12-28　[全体积的耦合端点 0.406](research/free-exploration/2026-12-28-periodic/slab/README.md)

四阶和六阶两个试探态配合短边热迹，给出每个周期 $`L\ge3`$ 的八组下界。重算 1,621 个轨道、412 组积分，保留首版 Schur 修正的失败、完整复算及 448 位区间检验。

### 2026-12-28　[逐边谐波相乘](research/free-exploration/2026-12-28-periodic/spinors/README.md)与[三周期奇项](research/free-exploration/2026-12-28-periodic/odd3/README.md)

给出投影的反对称微分公式。新旧算法在 412 组短盒内积和 19 组十四阶压力上相同。独立遍历四类奇同调的所有支撑，重算边长三的十五阶系数，保留完整词、轨道、分数与编译入口。

### 2026-12-28　[置换空间轴的前驱比较](research/free-exploration/2026-12-28-periodic/rotations/README.md)

用旧盒最短空间边作前驱，单独选取时间比。保持同一大盒真空信息，误差预算从 0.006 提高到 0.008145，保留原表、14 条新路径及两路核验。

### 2026-12-28　[五阶短盒给出 0.4735](research/free-exploration/2026-12-28-periodic/fifth/README.md)

补齐十二、十三阶的两路内积。保留首次余量选择失败，给出重验后的 16 行原门槛和 9 行旋转门槛。最宽区间覆盖 $`0\le r\le0.4735`$，此前端点 0.406 的下界升至 $`3/20`$。

### 2026-12-28　[跨面关联与两盒误差](research/free-exploration/2026-12-28-periodic/bridges/README.md)

写出等分、非等分切割的交换公式。把乘积试探密度和条件互信息接到短边判据，保留正定核反例及自由全物理空间的检验。

### 2026-12-28　[无截距的动能比较](research/free-exploration/2026-12-28-periodic/slope/README.md)

在短盒中性压缩上重选图列及权重，给出五个端点和插值证明。区分负对角元与有限步搜索失败。短盒十三阶全表又经第三种收缩复算，3032 行均与归档相同，两种原始实现各通过 38 行地址及未定义行为检查。

### 2026-12-28　[按整组链路自旋估计，体积一致隙越过 0.5](research/free-exploration/2026-12-28-periodic/half/README.md)

新增[方格块范数和高区估计](research/free-exploration/2026-12-28-periodic/recouple/README.md)。两组程序独立计算角点、自由计数、正权重不等式、两盒多项式及传播费用。利用新的算子下界，沿用五阶和六阶试探空间，在 $`r\le1/2`$ 得 $`6/335`$，在 $`r\le0.505`$ 得 $`27/14600`$。同时保留两行预算不足的参数。

### 2026-12-28　[十四阶立方盒内积和全时间限制](research/free-exploration/2026-12-28-periodic/fullgram/README.md)

新增 8584 个连通词，两种原始积分逐字节一致。用十五阶奇次项补齐磁矩阵，计算 40 个有限空间 Ritz 区间。由直绕行环证明非正交试探态对热迹的下界，再对全部时间排除三组受限证书。真实热迹之比仍另需检验。

### 2026-12-28　[把真空能差和热激发分开估计](research/free-exploration/2026-12-28-periodic/separate/README.md)

原来因传播费用不足而失败的 0.506 和 0.507 两行通过了新的双时间检验。前一阶段的参数、失败结果和代码均保留。对 $`L\ge3`$，在 $`r\le0.5`$ 的下界由 $`6/335`$ 提至 $`71/1340`$，在 $`r\le0.507`$ 得 $`9/1510`$。

### 2026-12-28　[按电能配对并利用谱的两端](research/free-exploration/2026-12-28-periodic/kinetic/README.md)

[端点配对与迹响应](research/free-exploration/2026-12-28-periodic/pairing/README.md)给出十阶热幂系数和逆动能矩。弦界利用磁项相反符号的算子下界，配合大盒七阶数据，把体积一致下界推至 $`r=0.528`$。0.529 起四行未过预算。

### 2026-12-28　[周期真空的约化态与两带关联](research/free-exploration/2026-12-28-periodic/limit/README.md)

周期极限不必抽子列。空间反射保持时间次序，用有界算符单位球上的估计直接控制局部迹范数。有限群双向求和检出错误使用伴随的差异。补上极限谱、纯性和压力响应证明。

### 2026-12-28　[短盒六阶与体积一致下界至 0.576](research/free-exploration/2026-12-28-periodic/sixth/README.md)

确认短盒 22341 个十四阶词和 161 个十五阶词。三套程序逐项核查 3013 个词的电能分布。补上逆动能矩的第六行列，保留旧的五阶参数，重新验证 35 组参数和 5 组主动破坏测试。

### 2026-12-28　[顶点化简与原表逐字节比较](research/free-exploration/2026-12-28-periodic/straight/README.md)

保留旧求解器，在临时副本中加入 Plücker 关系。核对局部仿射展开、两种配对的整张十二阶表、75 个十四阶真空系数及坏输入。一般等价性由逐边次数守恒和行列式展开证明。

### 2026-12-28　[电能至九的短盒证书与全体积区间至 0.58465](research/free-exploration/2026-12-28-periodic/filters/README.md)

完整保留六阶试探与双时间判据。提高显式处理的电能分界，按能量消元并以未消元原图复核，给出中性扇区分段动能界。在 0.576 的统一下界由 $`3/2480`$ 提到 $`71/1960`$。最宽区间上 $`L\ge5698`$ 的局部迹误差在给定支撑条件下至多 $`8e^{-L/600}`$。保留 8 组提议失败和 3 组传播预算未通过的结果。

### 2026-12-28　[十四阶分层余项与全体积区间至 0.60085](research/free-exploration/2026-12-28-periodic/tiers/README.md)

把热迹中电能 3 至 9 的一段分为三段，逐电能估计中性压缩的逆算子。保留原余项在零端失败的多项式、只用粗计数的费用及未通过的三个端点。到 0.58465 的下界从 $`1/1440`$ 提高到 $`10/189`$，新增到 0.6 的 $`2/275`$ 和到 0.60085 的 $`3/4460`$。

### 2026-12-28　[分时输入、全体积区间至 0.60395 与七阶空间限制](research/free-exploration/2026-12-28-periodic/anchors/README.md)

不用同一个标量同时负担立方盒激发和空间缺陷。到 0.6 的下界从 $`2/275`$ 提到 $`200/10683`$。另以短盒第七列加强大盒试探空间的排除结果。[记录并改正](research/free-exploration/2026-12-28-periodic/anchors/geometry_guard.txt)一次把短盒长方向绕行重数写成 9 的错误。初始热迹由短盒推导时，七阶空间在 $`[0.758,1]`$ 无法通过当前判据。若独立控制立方盒真实激发热迹，排除区间为 $`[0.793,1]`$。

### 2026-12-28　[逐轨道两组正权和同层标量的严格分离](research/free-exploration/2026-12-28-periodic/profiles/README.md)

在同一电能层内按标号轨道选择不同的乘子，用两组整数取代对有变号项的两个逆矩阵分别取界。单一短盒到 0.69794，体积一致到 0.6124。高能热尾按占用数奇偶拆分。保留 [12 组超支](research/free-exploration/2026-12-28-periodic/profiles/application.txt)、两组第 104 行失败以及[无效逆差的反例](research/free-exploration/2026-12-28-periodic/profiles/ROWS.md)。

### 2026-12-28　[跨界符号、极分解和真空压力](research/free-exploration/2026-12-28-periodic/cube2/README.md)

在 $`(2,2,2)`$ 计算 9,698 个词，逐顶点保留三种不对易配对，在大偶盒保留孤立方环和矩形环的正贡献。$`r=1`$ 的体积一致压力上界从 0.12444 降至 0.0836548。用反对称导数的反射符号和两个通道的总二阶矩，将一类跨界关联上界从 0.87684353 降至 0.62269493。保留[原始数据与失败记录](research/free-exploration/2026-12-28-periodic/cube2/verification.txt)。

### 2026-12-28　[完整辅助盒的单位耦合正隙与立方体积一致推广](research/free-exploration/2026-12-28-periodic/lever/README.md)

用 $`207/200`$ 的最短周期压力控制所有高自旋。$`(2,3,3)`$ 的短盒到 1 给出 $`3/200`$。分离九个最低非零电态，调整余项的耦合多项式后，全体积和物理 GNS 隙到 0.66069 给出 $`5/4026`$。上一端点 0.6124 的下界由 $`15/21284`$ 提到 $`320/2103`$。留存[全部复算与失败记录](research/free-exploration/2026-12-28-periodic/lever/verification.txt)。

### 2026-12-28　[半周期平移及两层计数](research/free-exploration/2026-12-28-periodic/shear/README.md)

先试多方向和多步合并，选定的 0.009 试算仍然失败。将空间接缝沿时间平移半圈，利用奇频率成对和在加倍盒上的时间传递，将初始费用推进到 0.01505。短盒补算 $`37\le4h\le60`$ 的精确自由维数，沿用七阶矩阵。到 0.69154 有全体积及物理 GNS 下界 $`2/1765`$，0.69155 这一行的晚时刻超支。

### 2026-12-28　[新路径下的七阶限制](research/free-exploration/2026-12-28-periodic/shear/CEILING.md)

把两盒真空能差和直绕行线的热权重分别下界，允许自由选择两次时间、晚时刻倍数及立方盒试探系数。由短盒输入时，六阶在 0.7038 起、七阶在 0.8025 起一直到 1 都不能通过这组判据。另修复双周期有符号比较中一条长公式的显示。

### 2026-12-28　[原模型全体积下界到 0.7015](research/free-exploration/2026-12-28-periodic/variance/README.md)

在短盒去常数空间中引入第二个试探向量，利用七阶磁能矩阵元控制余项。对高电能层用磁能方差缩减热权重，另加 18、26 两个分界。原参数的余项多项式在原点附近失败，改形状后全区间通过。0.70 的同路对照只在同时改动能量和热迹时通过。25373 个七阶词的第二种配对全部完成。

### 2026-12-28　[体积一致下界到 0.7055](research/free-exploration/2026-12-28-periodic/tangent/README.md)

在 233 盒上按两个方格方向分别去掉低轨道。压缩高能态用谱切线和四阶矩，保留有限时间中高电能基矢同低谱的重叠。原算子支撑按耦合放大，真空压力的包络补入在右端消失的四次项。12 行有理时间余量均由独立区间程序复核。

### 2026-12-28　[十七阶绕行项](research/free-exploration/2026-12-28-periodic/eighth/SEVENTEEN.md)

保留短盒和立方盒原始几何、输入、积分和两套汇总程序。两盒共享 1388 个相同的有向词，另外 277 个立方盒词单独计算。三种损坏数据均被核验拒绝。

### 2026-12-28　[扭转探针的体积一致谱隙](research/free-exploration/2026-12-28-periodic/twist/README.md)

将耦合上端从 0.7055 推至 0.7072，给出 $`m_L\ge15/11192`$ 以及周期真空物理 GNS 下界。保留未通过的三组参数、去掉分组的对照与混合绕行反例。十六阶独立计算按已完成批次封存。

### 2026-12-29　[同时测量磁偶和磁奇的时间偏差](research/free-exploration/2026-12-28-periodic/balance/README.md)

保留原十六阶断点，从单独副本恢复。七阶资料结合分通量压缩及两个带半时移的观测，得到 $`0\le r\le0.71`$ 时的体积一致物理谱隙 $`33/10984`$。记录错误归一化、首条割线失败、重数守恒检验及[重跑入口](research/free-exploration/2026-12-28-periodic/balance/replay.py)。论文分支沿用此前版本。

### 2026-12-29　[提高单个短盒在单位耦合的能隙下界](research/free-exploration/2026-12-28-periodic/window52/README.md)

将二周期中性图的分界由 44 移到 52，保留逐顶点角点投影并按能层配置余项。耦合 1.06 的每面压力上界为 0.09459。短盒在 $`0\le r\le1`$ 上的下界从 0.015 提高到 0.0634。计入真空移位损失后，正隙延至 1.023。[核验记录](research/free-exploration/2026-12-28-periodic/window52/verification.txt)包括独立几何、原始高能轨道、两种多项式符号检验和失败试探。体积一致端点仍为 0.71。

### 2026-12-29　[第八列、共用积分和磁扭转权重](research/free-exploration/2026-12-28-periodic/eighth/PREFIX.md)

用七阶逐词表加增量的方式恢复右次数至 8、总次数至 15 的积分，重算 B 新增的 460 个词，按两盒各自重数合并。逐列磁奇偶与平移接缝给出的十六、十七阶绕行记录一致。[复算记录](research/free-exploration/2026-12-28-periodic/eighth/verification_prefix.txt)区分重算的积分与由原始输出还原的部分。

### 2026-12-29　[短向电通量与第四矩](research/free-exploration/2026-12-28-periodic/trace60/README.md)

加入独立的双层计数、两次面乘的回返估计和依本征值选斜率的[证明](research/free-exploration/2026-12-28-periodic/trace60/MOMENT.md)。在原联合接缝路径上得到 $`0\le r\le143/200`$ 的体积一致正隙 $`2/625`$。保留[重建记录和失效对照](research/free-exploration/2026-12-28-periodic/trace60/verification.txt)。未使用十六阶数据。

### 2026-12-29　[绕行热迹和磁接缝比较的限制](research/free-exploration/2026-12-28-periodic/seamcost/README.md)

将立方盒能量上限与早时刻热权重下限放在一起检验。单缝保留横向六线估计，延伸原来的未扭转绕行论证。比较四种输入，给出[七阶有理排除证书](research/free-exploration/2026-12-28-periodic/seamcost/vectors7.csv)及独立的行列式和区间计算。

### 2026-12-29　[不预先限定初始预算和衰减率](research/free-exploration/2026-12-28-periodic/seamcost/BUDGET.md)

将割线给出的增量反馈到下一次热迹比较。用有理计算及独立的熵函数极值检查覆盖所有时间和四类几何。直绕行线的 Gram 特征值按是否达到 4 分情形，证明九条线在指数参数 $`13/4`$ 起就给出完整的迹下界。此前向量逐行保留，新增七阶 `rate9` 与 `free` 的证书。

### 2026-12-29　[用末列分层改进短盒压力](research/free-exploration/2026-12-28-periodic/trace60/COLUMN.md)

保留第七、八列按电能的交叉内积，在原辅助向量上加入逐层修正。投影范数和磁能作用可从原始积分恢复。以七阶立方盒试探获得 $`0\le r\le179/250`$ 的体积一致下界 $`2/625`$。保留原参数、[固定向量对照](research/free-exploration/2026-12-28-periodic/trace60/residual716.txt)和[分层重建](research/free-exploration/2026-12-28-periodic/eighth/wave7.txt)。

### 2026-12-29　[十六阶电能分布与八阶矩阵](research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)

从主组 177/512 个热积分分片续算至全部 512 片，另核对立方盒补充组的 48 片。保留按流、模 16 余数、权重及电能求和的分块证书，带号词逐一给出导数值。重建四组试探矩阵。另行启动的直接压力不计入这次核验。

### 2026-12-29　[八阶试探的正隙区间](research/free-exploration/2026-12-28-periodic/trace60/EIGHTH.md)

从 $`r=0`$ 和 $`0.7`$ 的算子弦作同一权重组合。用第八列控制跨边界压力差，把双缝预算占比降至 $`0.45`$。结合 63 次伸长和四向加倍，对全体周期和周期极限得到 $`0\le r\le0.774`$ 的 $`3/800`$ 下界。保留[原图](research/free-exploration/2026-12-28-periodic/trace60/raw774.txt)、[分层平方对照](research/free-exploration/2026-12-28-periodic/trace60/residual774.txt)与[热迹对照](research/free-exploration/2026-12-28-periodic/trace60/controls774.txt)。

### 2026-12-29　[十一条单轴伸长内的必要条件](research/free-exploration/2026-12-28-periodic/seamcost/EIGHT.md)

利用最后翻倍的几何约束，在 $`3,4,5,6`$ 之后再验两步，得到 $`s/x\lt1/110`$。保留原七阶记录和[未能判定的尝试](research/free-exploration/2026-12-28-periodic/seamcost/verification8.txt)。八阶矩阵给出对全部立方盒系数和全部虚时间的排除区间，$`r=1`$ 的物理能隙仍开放。

### 2026-12-29　[按区间重分配压力预算](research/free-exploration/2026-12-28-periodic/trace60/WINDOW.md)

保留原先覆盖到 $`0.774`$ 的证明。改变重叠点、两时刻和空间路径后，$`0\le r\le0.77`$ 时下界为 $`1/80`$，$`0\le r\le0.774`$ 时为 $`1/150`$，$`0\le r\le0.775`$ 时为 $`1/875`$。在新的起点 $`0.7055`$ 重算全部有限层，并验证无限尾的同一第四矩系数。记录[未通过的时间选择和固定参数对照](research/free-exploration/2026-12-28-periodic/trace60/verification_window.txt)。

### 2026-12-30　[补齐两盒十七阶几何的逐文件比较](research/free-exploration/2026-12-28-periodic/eighth/PREFIX.md)

组合复算入口原先只在十六阶比较新生成的文件，十七阶几何比较有单独入口。现在 `--full` 一次核对两个次数的共 16 个文件，并重做磁符号比较。四种单字节改动都被拒绝。较早的 [0.715、0.716、0.774 三份证书及其上游检查](research/free-exploration/2026-12-28-periodic/trace60/verification_window.txt)也已复跑。

### 2026-12-30　[完成十六阶直接压力与分层求导的全量比较](research/free-exploration/2026-12-28-periodic/eighth/SIXTEEN.md)

从原断点补齐 335 片分层积分、507 片短盒直接压力和 44 片立方盒新增词直接压力。重建两盒几何和磁权重，核对全部 214232 个词、两盒汇总及三种磁接缝。保留[热核先完成时的记录](research/free-exploration/2026-12-28-periodic/eighth/verification16.txt)与[本次全量记录](research/free-exploration/2026-12-28-periodic/eighth/full16.txt)。已证区间止于 $`0.775`$，$`r=1`$ 的体积一致正隙仍开放。

### 2026-12-30　[三种磁接缝下的短盒高序号热迹](research/2026-12-30-shortheat.md)

复查试探阶数的极限和旧热迹估计的时间限制。保持原空间路径，在 $`r=1`$ 用局部角动量和自由谱三棱柱积分控制高序号部分。保留[未通过的分界和条件对照](research/free-exploration/2026-12-28-periodic/shortheat/verification.txt)。

### 2026-12-30　[按真实激发能控制短盒尾和](research/free-exploration/2026-12-28-periodic/shortheat/ENERGY.md)

在规范投影下对 34 张可依次消去的面作均衡覆盖。用立方体二部图和对角点对传递两次核验，得到 $`\log Z_{\rm rel}(9/8)\lt25.28`$。时间 5 与 6 的尾和分别从激发能 9.50 与 7.55 起小于 $`10^{-5}`$。

### 2026-12-30　[消去奇边并在两种翻转子空间估计热迹](research/free-exploration/2026-12-28-periodic/shortheat/SURFACE.md)

按面积核对 $`2^{20}`$ 个闭合面集。在固定顶点半迹绝对值后估计符号相关性，将面积权重化为一个点的插入。短盒 $`\log Z_{\rm rel}(9/8)`$ 上界由 25.28 降到 21.16，时间 5 和 6 的能量分界分别降到 8.44、6.71。

### 2026-12-30　[用四条自由桥控制单方格的连续时间矩](research/free-exploration/2026-12-28-periodic/shortheat/RING.md)

保留高自旋跨截断反馈，重建 1162 组带顶点表示的矩阵，核对 2324 个系数。$`\log Z_{\rm rel}(3/2)\lt13.686`$。时间 5 与 6 在完整空间分别从第 180 亿与第 18.5 亿个序号起，尾和小于 $`10^{-5}`$。

### 2026-12-30　[辅助时间与耦合能否解决整个问题](research/free-exploration/2026-12-28-periodic/shortheat/LIMIT.md)

[五个辅助参数点](research/free-exploration/2026-12-28-periodic/shortheat/TILT.md)共核对 11620 个系数。保留时间 50 的较差对照。以诱导树和八阶压缩向量证得逐方格 Hölder 配一个常数的估计式严格大于 $`0.4 e^{0.99(6-u)}`$，原路径在 $`T\le6`$ 因此失败。未改变空间递推。

### 2026-12-30　[保留共同输出的相对符号](research/free-exploration/2026-12-28-periodic/shortheat/COHERENCE.md)

核对 1773 个共同输出块和四种磁号配置，重建完整的 36 窗口。零通量使用压力的常数列，短向奇通量使用带扭转的九条直线。得到[18 组谱下界](research/free-exploration/2026-12-28-periodic/shortheat/SECTORS.md)和两路热迹核验，三种磁缝的共同充分时间降至 98 和 107。

### 2026-12-30　[在八个顶点上同时积分六个面](research/free-exploration/2026-12-28-periodic/shortheat/CUBE.md)

对边中线和对角线反射控制精确的混色排列。用 13 和 14 节点、两种整数张量收缩检查一百个立方体积分上界。保留五组同参数对照，新增四组辅助时间。高能尾分界降到 6.68 与 5.20。

### 2026-12-31　[边端转角与森林计数](research/free-exploration/2026-12-28-periodic/shortheat/PHASE.md)

将角度差按森林分组，保留逐顶点掩码。两路重算五张有反馈的三列特征标表，完整迹上界降到 619、410，能量尾分界变为 6.03 和 4.66。无穷余项和原空间递推保留。

### 2026-12-31　[利用绕行线和自由谱排除两个整体比较](research/free-exploration/2026-12-28-periodic/shortheat/BRIDGE.md)

更新绕行线的 Gram 本征值估计。利用能量 4 处的凸函数分解，证明两部分热迹下界可以相加。三路重建自由谱计数，并以有理切线和直接区间细分排除辅助耦合不高于 0.83 的两种比较。

### 2026-12-31　[全偶立方体的两张支撑平面](research/free-exploration/2026-12-28-periodic/shortheat/BARRIER.md)

用正系数诱导树给出下界，保留三表示单态和无限参数域。两条算法核验全偶面一项造成的限制，适用于已发布的顶点转角改进。单独控制高能尾仍然有效。

### 2026-12-31　[把短盒两项充分时间降至 66](research/free-exploration/2026-12-28-periodic/shortheat/EXTEND.md)

在二周期立方盒以 $`q\le60`$ 验证两套辅助压力。在短盒用窗口 36 做单独对照，再扩大到 41。分别核验高行消元、原图严格舍入、共同输出矩阵和两种热迹计算。保留旧配对参数失效记录。[任意压力参数下的首层限制](research/free-exploration/2026-12-28-periodic/shortheat/WALL.md)给出当前低秩求和所需的电能起点。

### 2026-12-31　[保留短盒高区内部跃迁](research/free-exploration/2026-12-28-periodic/shortheat/STRIP.md)

分离区间 $`q=42,44,\ldots,52`$ 和对应的奇电量区间。以局部角点收缩和压力算子的平方控制无限余区，并明确计入接回低区的成本。两组热迹目标的共同充分时间从 66 降至 65。记录两维反例和第二种高行检验。

### 2026-12-31　[多顶点配对与辅助基态](research/free-exploration/2026-12-28-periodic/shortheat/VERTEX.md)

在二周期盒上保留每组顶点的投影乘积，用括号基和升算符核两路证明压力上界。对短盒逐序号比较后扣去辅助基态，时间 5、6 的上界从 619、410 降到 195、129。同一套低能谱下界的共同充分时间从 65 降到 64。

### 2026-12-31　[把多顶点投影用于短盒激发态](research/free-exploration/2026-12-28-periodic/shortheat/MULTIPLET.md)

保留六层带内比较和共享输出的相对符号，在另一批跃迁上加入角动量投影。18 个子空间共 235,089 次低行检验，覆盖完整电谱。三种缝下满足两项热迹门槛的共同充分时间从 64 降至 36。

### 2026-12-31　[中性扇区的投影与双绕行](research/free-exploration/2026-12-28-periodic/shortheat/NEUTRAL.md)

给出不依赖高区窗口的去常数压缩反例。改删单方格的带符号和，并在余维 54、72 引入新压缩。完整迹目标的共同时间保持 34，正通量部分降至 35。

### 2026-12-31　[高区梯度和单方格配对](research/free-exploration/2026-12-28-periodic/shortheat/STAR.md)

将虚时间 5、5.5、6 的短盒激发迹上界降至 138、115、102。用真实正交条件消去配对矩阵的一个负方向。时间 28 通过完整迹门槛，29 通过正通量门槛。保留原 63 步空间递推。

### 2026-12-31　[六扇区谱界与真空能](research/free-exploration/2026-12-28-periodic/shortheat/BANDS.md)

将短盒低区扩大到 $`q\le44`$，逐扇区处理全部 33,995,592 条有向跃迁。旧定标失败，归一化后得到两路有理证书。完整激发迹和正通量激发迹的充分时间从 28、29 降到 22、25。用第八列计算七阶试探的分层残差，得到三种磁缝的真空能上界。[两层检验](research/free-exploration/2026-12-28-periodic/shortheat/TWO_LEVELS.md)排除了保持当前秩计费、只依赖全部标量压力线和六层界在时间 6 通过正通量门槛的办法。

### 2026-12-31　[按输出动能约束跨层跃迁](research/free-exploration/2026-12-28-periodic/shortheat/CURVATURE.md)

把中性二周期盒的显式动能界从 60 提到 68，取得 $`P_C(1.19)\le0.120682`$。梯度平方的算符界排除了两层反例。对所有允许的输出层保留交叉项，六层小矩阵的两路有理检查各覆盖 600 个正主元。新热迹总量在时间 5 和 5.5 处收紧，时间 6 沿用旧总量。用时间 4.5 的总量接回旧谱，整数充分时间暂未变化。

### 2026-12-31　[双对易子改进下的六扇区谱界](research/free-exploration/2026-12-28-periodic/shortheat/COUPLED.md)

核对低区 20 组证书。固定其余参数，把六层改进关掉时，十组的标量余额加权平均为负。热迹共同充分时间由 25 降到 23。保留中性对照失败记录和明确的余项分解。

### 2026-12-31　[逐闭合面分配与短轴中心投影](research/free-exploration/2026-12-28-periodic/shortheat/COLOURS.md)

用八片森林为每个闭合面集分配角度。两条短轴平行边的中心投影在空集项上给出额外改进。13 点与 14 点求积逐一复查五组参数。完整、正通量的共同充分时间由 21、23 分别下降到 20、22。

### 2026-12-31　[十六点覆盖与中心符号的抵消](research/free-exploration/2026-12-28-periodic/shortheat/PATCH16.md)

更换顶点积分的覆盖，保留原八森林角度分配。固定四个顶点表示时用 Stahl 的 BMV 定理，得到两种路径四次矩的非负特征标系数。正通量插入项保留部分符号抵消。全激发迹和正通量迹共同充分时间由 20、22 降到 19、21。

### 2026-12-31　[六步回路与磁势梯度](research/free-exploration/2026-12-28-periodic/shortheat/STAPLES.md)

独立构造 324 个六步回路，其中 36 个含重复边。只在唯一经过的边端上分部积分，以六阶顶点矩阵控制磁势梯度。保留旧常数的固定乘子失败对照和有理四元数检查。

### 2026-12-31　[总电通量奇偶与早期热迹](research/free-exploration/2026-12-28-periodic/shortheat/CENTRE.md)

用三个中心对合的乘积限制奇组预算，保留真空扣除。重算四边外荷表和两种十六点收缩，按两组速率和单组速率分别核验 3.8、4.2 两个起算时间。

### 2026-12-31　[二周期盒的全部电通量和九个谱下界](research/free-exploration/2026-12-28-periodic/shortheat/SMALLBOX.md)

解除二周期图的零通量筛选，保留顶点约束。双路检查 654,000 行和 6,235,726 个严格正主元，保存无角度试算、五种故障注入及 9 份整数见证。全格递推和论文分支不变。

### 2026-12-31　[从二周期盒估计原短盒的有限时间热迹](research/free-exploration/2026-12-28-periodic/shortheat/LIFT.md)

复核全部 1,024 个闭合面集，给出 22 类积分费用、两套求积和带中心插入的传递不等式。完整、正通量共同充分整数时间从 21 降至 18。记录整盒幂次比较在时间 6 单由真空界引入的误差。

### 2026-12-31　[二周期盒八种磁扭转的真空能](research/free-exploration/2026-12-28-periodic/shortheat/MAGNETIC.md)

重建 11,349 个联通形状和 2,776,934 个嵌入的磁号。在七阶分层重叠上分别以逐层收缩、动能生成函数的两次导数验证真空余项。

### 2026-12-31　[两次空间伸长的联合中心投影](research/free-exploration/2026-12-28-periodic/shortheat/CHARACTERS.md)

保留两次伸长中的三种中心作用。由子群平均和凹上包络控制正号块，再按能量下界分配有限质量。两套程序核对 512 个输入、三个真空上界及两组相邻时间点。时间 6 的完整迹和正通量迹上界为 0.706111 和 0.672840。

### 2026-12-31　[精确辅助迹仍留下的误差](research/free-exploration/2026-12-28-periodic/shortheat/FLOOR.md)

从两个空间方向的正 Fourier 系数证明子群平均比较，保留时间奇块并以四条绕行线约束质量，得到五个指数的凸下界。两个实现核对支撑参数与连续时间限制。固定公式下的排除不能用于否定物理短盒达到目标。

### 2026-12-31　[磁平移的成对谱与电中心联合求和](research/free-exploration/2026-12-28-periodic/shortheat/ROTORS.md)

从带号传递层的平移整周关系得到实偶重数。按反对称形式的像、线性包与联合插入计费，对非正系数扣除绕行下界。两路计算核对 30 个直接上界、三个真空端点及相邻时间点。

### 2026-12-31　[二周期盒的方格配对与中性激发](research/free-exploration/2026-12-28-periodic/shortheat/HINGE.md)

按真实标号复算 888 个有向乘积。把常数放回压缩空间，两个中性谱界各提前一位。保留未缩放和删去极因子收益的失败试算，按正确比例缩放后用两路证书核验。原短盒的完整迹和正通量迹分别在 12.595 和 14.728 达标。

### 2026-12-31　[精确辅助迹在联合求和中的限制](research/free-exploration/2026-12-28-periodic/shortheat/THRESHOLD.md)

对磁平移重数和多个电插入共同计算的前缀，取确定的子群下界，显式检查总质量截顶。用有理切线和 Arb 枚举核对所有起算时间的限制。

### 2026-12-31　[按闭合面同调类合并磁缝](research/free-exploration/2026-12-28-periodic/shortheat/HOMOLOGY.md)

把 1024 个面集按切口交数及完整绕行平面分别分类。在伸长后统一对八个顶点取最大，用两种前缀算法核对。

### 2026-12-31　[末列分层对真空归一化的限制](research/free-exploration/2026-12-28-periodic/shortheat/LASTLAYER.md)

从已有连通表重建末列，给出三个短盒及一个立方盒下界，用九阶消元和 134 列投影方差独立检验短盒试探上限。保留大系数的失败提案。
