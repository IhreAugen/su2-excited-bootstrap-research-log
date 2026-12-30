# 复跑说明

[扩大短盒电能窗口](research/free-exploration/2026-12-28-periodic/shortheat/EXTEND.md)的独立入口为 `cd research/free-exploration/2026-12-28-periodic/shortheat` 后运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay_lift.py`。默认重建原图、最高权、精确行和热迹。可用 `--keep FRESH_DIR` 存图，以后用 `--cache DIR` 校验摘要后复用。

[短盒高区六层](research/free-exploration/2026-12-28-periodic/shortheat/STRIP.md)在同一目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay_strip.py`。没有参数时包含上一轮重建。追加 `--cache DIR` 复用上一步的 A41 图，13 组新权重仍逐次生成。

[多顶点投影](research/free-exploration/2026-12-28-periodic/shortheat/VERTEX.md)在同一目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO vertex/replay.py`，再运行同环境的 `vertex/times.py` 检查接回旧低谱的时间。

[短盒的多顶点谱下界](research/free-exploration/2026-12-28-periodic/shortheat/MULTIPLET.md)在同一目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO multiplet/replay.py`。可加 `--raw DIR/A41` 复用低谱窗口图，仍重建角点。

[去常数上限与中性分层](research/free-exploration/2026-12-28-periodic/shortheat/NEUTRAL.md)运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO neutral/replay.py`。可加 `--cache DIR` 复用上一步用 `--keep DIR` 保存的输入。

[末列分层对真空归一化的限制](research/free-exploration/2026-12-28-periodic/shortheat/LASTLAYER.md)的 `lastlayer/replay.py` 核实有理试探、全 Gram 方差、支撑区间和热迹。

[按闭合面同调类合并磁缝](research/free-exploration/2026-12-28-periodic/shortheat/HOMOLOGY.md)用 `homology/replay.py` 重算面集的两种分类及两套热迹。上游积分见 `lift/replay.py`。

[精确辅助迹在联合求和中的限制](research/free-exploration/2026-12-28-periodic/shortheat/THRESHOLD.md)的 `threshold/replay.py` 核对两路选线计算、相邻质量分配和全部起算点的限制。

[二周期盒的方格配对与中性激发](research/free-exploration/2026-12-28-periodic/shortheat/HINGE.md)可用 `hinge/replay.py --thermal` 单独复核热迹，完整入口再核验六份原始文件、两路角矩阵和配对。

[磁平移的成对谱与电中心联合求和](research/free-exploration/2026-12-28-periodic/shortheat/ROTORS.md)　在 `shortheat` 目录执行 `uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO rotors/replay.py`。

[精确辅助迹仍留下的误差](research/free-exploration/2026-12-28-periodic/shortheat/FLOOR.md)　在 `shortheat` 目录执行 `uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO floor/replay.py`。

[两次空间伸长的联合中心投影](research/free-exploration/2026-12-28-periodic/shortheat/CHARACTERS.md)　在 `shortheat` 目录执行 `uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO characters/replay.py`。

[二周期盒八种磁扭转的真空能](research/free-exploration/2026-12-28-periodic/shortheat/MAGNETIC.md)执行 `uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO magnetic/replay.py`，工作目录为 shortheat。该入口重用 cube2 的字积分，独立重算有号嵌入和余项。

[从二周期盒估计原短盒的有限时间热迹](research/free-exploration/2026-12-28-periodic/shortheat/LIFT.md)在 shortheat 中执行 `uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO lift/replay.py`。谱比较单独执行 smallbox/replay.py 与 coupled/replay.py。

[二周期盒的全部电通量和九个谱下界](research/free-exploration/2026-12-28-periodic/shortheat/SMALLBOX.md)在 shortheat 中用 `uv run --no-project --isolated --with python-flint==0.9.0 python3 -BO smallbox/replay.py`。加 `--mini` 只看小算例和五种故障注入。

[总电通量奇偶与早期热迹](research/free-exploration/2026-12-28-periodic/shortheat/CENTRE.md)在该文所在目录运行 `uv run --with python-flint==0.9.0 python3 -BO centre/replay.py`。

[六步回路与磁势梯度](research/free-exploration/2026-12-28-periodic/shortheat/STAPLES.md)进入该文所在目录，运行 `uv run --with python-flint==0.9.0 python3 -BO staples/replay.py`。

[十六点覆盖与中心符号的抵消](research/free-exploration/2026-12-28-periodic/shortheat/PATCH16.md)在短盒目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO patch16/replay.py`。两套收缩共用下面的角度分配。第二路使用已由上游 Arb 程序重建的四边系数。

[逐闭合面分配与短轴中心投影](research/free-exploration/2026-12-28-periodic/shortheat/COLOURS.md)在短盒目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO colours/replay.py --discover`。去掉 `--discover` 使用已存的顶点次序与森林，仍逐项验证全部几何约束和两组积分。压力和谱证书另见后两项。

[双对易子改进下的六扇区谱界](research/free-exploration/2026-12-28-periodic/shortheat/COUPLED.md)在短盒目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO coupled/replay.py`。可复用上一版 A 盒原图。压力和积分证明另见下面的复现项。

[双对易子与二周期压力](research/free-exploration/2026-12-28-periodic/shortheat/CURVATURE.md)在同一目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO response/replay.py`。重建动能至 68 的中性立方体图和多顶点清单会耗时。只复查两份六层证书和五个起算时刻，可加 `--only summary`，采用已证压力、积分与低谱作为输入。

[六扇区谱界、真空能和两层矩阵](research/free-exploration/2026-12-28-periodic/shortheat/BANDS.md)在同一目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO bands/replay.py`。默认串行重建全图、抽取六份分图并独立恢复原图。`--keep` 可保留原料，`--reuse` 可复用。依赖上一组的压力和总量界。

[梯度约束与去单方格方向](research/free-exploration/2026-12-28-periodic/shortheat/STAR.md)在同一目录运行 `uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO star/replay.py`。可指定 `--cube DIR_C --box DIR_A` 复用 vertex 和 multiplet 的原始数据。

[研究导读](docs/RESEARCH_GUIDE.md) · [主题索引](docs/TOPIC_INDEX.md) · [研究计划](RESEARCH_PLAN.md) · [结果](docs/RESULTS.md) · [本轮独立重放](logs/2026-12-10/reproduction_review.json)

[短盒热迹](research/2026-12-30-shortheat.md)可进入 [shortheat](research/free-exploration/2026-12-28-periodic/shortheat/README.md) 执行 `python3 -BOS replay.py`。[分通量复算](research/free-exploration/2026-12-28-periodic/shortheat/SECTORS.md)用 `--sectors --tilt`。带最高权重建和有理特征多项式验证的命令用 `--sectors --alternate --full`。重算[两张切平面及五组参数](research/free-exploration/2026-12-28-periodic/shortheat/TILT.md)用 `--tilt`，全量交叉重算用 `--alternate --full`。只求[整段时间路径](research/free-exploration/2026-12-28-periodic/shortheat/RING.md)时加 `--ring`，会调用 C++17 固定点核验。另有带 FLINT 与 Arb 的对照入口。

[六面联合积分](research/free-exploration/2026-12-28-periodic/shortheat/CUBE.md)使用 `--cube --full`，另一条用 `--alternate --cube --full`。不加 `--full` 时交叉复核直接读存档。 [边端转角](research/free-exploration/2026-12-28-periodic/shortheat/PHASE.md)加 `--phase`，可单独使用，或与 `--cube` 和 `--sectors` 合用。 [单常数比较的两条限制](research/free-exploration/2026-12-28-periodic/shortheat/BRIDGE.md)用 `--bridge`，可加 `--alternate`。 [全偶面的全参数检验](research/free-exploration/2026-12-28-periodic/shortheat/BARRIER.md)用 `--barrier`。

## 按结论选择复跑范围

以下命令从仓库根目录运行，彼此独立。历史证书入口不自动执行后来的研究目录。选定的模块重算有限输入并比较存档，不能代替解析证明。

```sh
D=research/free-exploration
# 更强的分段结果。775 自动复核 770 和 774s，原 774 入口仍给出 3/800。
python3 -BOS $D/2026-12-28-periodic/trace60/replay.py --case 774s
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/trace60/replay.py --case 774s --alternate
python3 -BOS $D/2026-12-28-periodic/trace60/replay.py --case 775
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/trace60/replay.py --case 775 --alternate
# 只查新增的速率及八阶试探空间
python3 -BOS $D/2026-12-28-periodic/seamcost/eleven.py
python3 -BOS $D/2026-12-28-periodic/seamcost/barrier.py 8
# 七阶及八阶合并核验，已包含前两项
python3 -BOS $D/2026-12-28-periodic/seamcost/replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/seamcost/replay.py --alternate
python3 -BOS $D/2026-12-28-periodic/trace60/replay.py --case 774
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/trace60/replay.py --case 774 --alternate
python3 -BOS $D/2026-12-28-periodic/trace60/replay.py --case 716
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/trace60/replay.py --case 716 --alternate
python3 -BOS $D/2026-12-28-periodic/trace60/replay.py
python3 -BO $D/2026-12-28-periodic/trace60/replay.py --geometry --raw --design
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/trace60/replay.py --alternate
python3 -BS $D/2026-12-28-periodic/window52/replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -B $D/2026-12-28-periodic/window52/replay.py --alternate
python3 -BS $D/2026-12-28-periodic/window52/replay.py --full --channels
python3 -BOS $D/2026-12-28-periodic/balance/replay.py
python3 -BO $D/2026-12-28-periodic/balance/replay.py --raw --design
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/balance/replay.py --alternate
python3 -BOS $D/2026-12-28-periodic/twist/replay.py
python3 -BO $D/2026-12-28-periodic/twist/replay.py --design --groups
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/twist/replay.py --alternate --upstream
python3 -BOS $D/2026-12-28-periodic/eighth/replay16.py
# 从空目录重建几何，与已存输入、带号词和磁权重比较
python3 -BOS $D/2026-12-28-periodic/eighth/replay_prefix.py --full
# 若有四组原始分片，把 RAW16 指向工作目录
if [ -n "${RAW16:-}" ]; then
  python3 -BOS $D/2026-12-28-periodic/eighth/fraction16.py "$RAW16"
  uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/eighth/replay16.py --raw "$RAW16"
fi
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/eighth/rebuild_wave.py 8
python3 -BS $D/2026-12-28-periodic/eighth/replay_prefix.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -B $D/2026-12-28-periodic/eighth/replay_prefix.py --prefix
python3 -BOS $D/2026-12-28-periodic/eighth/replay17.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/eighth/replay17.py --flint --groups --sanitize
python3 -BOS $D/2026-12-28-periodic/tangent/replay.py
python3 -BO $D/2026-12-28-periodic/tangent/replay.py --design
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/tangent/replay.py --alternate --upstream
python3 -BOS $D/2026-12-28-periodic/variance/replay.py
python3 -BO $D/2026-12-28-periodic/variance/replay.py --design
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/variance/replay.py --alternate --upstream
python3 -BO $D/2026-12-28-periodic/shear/replay.py --census --design
python3 -BO $D/2026-12-28-periodic/shear/replay.py --vectors
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/shear/replay.py --alternate --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/lever/replay.py --alternate --design --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/cube2/replay.py --alternate --geometry --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/profiles/replay.py --alternate --design --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/anchors/replay.py --alternate --design --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/tiers/replay.py --alternate --upstream --sanitize
# 两种端点积分从头重算 25373 个词可用 tiers/replay.py --full
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/filters/replay.py --alternate --upstream
python3 -BOS $D/2026-12-28-periodic/filters/replay.py --full
python3 -BOS $D/2026-12-28-periodic/straight/replay.py --full --sanitize
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/sixth/replay.py --alternate --upstream --design
python3 -BOS $D/2026-12-28-periodic/longer/replay.py --geometry --sanitize
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/pairing/replay.py --order 6 --alternate --sanitize
python3 -BOS $D/2026-12-28-periodic/limit/replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/pairing/replay.py --alternate --full --sanitize
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/kinetic/replay.py --alternate --design --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/separate/replay.py --alternate
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/fullgram/replay.py --alternate
# 立方盒 9821 个词的两种积分重算可另加 --full --sanitize
python3 -BOS $D/2026-12-28-periodic/recouple/replay.py --full --sanitize
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/half/replay.py --alternate --design
python3 -BOS $D/2026-12-28-periodic/slope/replay.py
python3 -BOS $D/2026-12-28-periodic/bridges/checks.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/fifth/replay.py --alternate
# 从几何重算十三阶另加 --full --sanitize
python3 -BOS $D/2026-12-28-periodic/rotations/integer.py
python3 -BOS $D/2026-12-28-periodic/rotations/negative.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO $D/2026-12-28-periodic/rotations/balls.py
python3 -BOS $D/2026-12-28-periodic/spinors/replay.py --full --sanitize
python3 -BOS $D/2026-12-28-periodic/odd3/replay.py --full --sanitize
# r <= 0.406 的八行证书。加 --upstream 还会核对重叠与投影两套上游输入
python3 -BOS "$D/2026-12-28-periodic/slab/replay.py"
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/slab/replay.py" --full --sanitize

# 短周期的 2370 列和完整热尾。默认从存档投影重建，可加 --full --sanitize
python3 -BOS "$D/2026-12-28-periodic/projections/replay.py"

# 单短边的条件判据与六项拒绝测试
python3 -BOS "$D/2026-12-28-periodic/thin/paths.py"
python3 -BOS "$D/2026-12-28-periodic/thin/negative.py"
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/thin/audit.py"

# r <= 0.368 的十六行加强界。完整重算使用同一张重叠表
python3 -BOS "$D/2026-12-28-periodic/boost/replay.py"
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/boost/replay.py" --full --sanitize
# r <= 7/20 的体积一致隙。快速复跑及从头重建重叠表和六边星矩阵
python3 -BOS "$D/2026-12-28-periodic/overlap/replay.py"
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/overlap/replay.py" --full --sanitize

# 全周期频率证书，完整重建需 python-flint
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/frequency/replay.py" --full
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/hopping/replay.py" --full
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/ratios/replay.py" --full
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO "$D/2026-12-28-periodic/entropy/replay.py" --full
# 边长 4 的试探能量及普通迹多项式复算
python3 -BOS "$D/2026-12-28-periodic/face/replay.py"

# 相邻面能量修正。加 --full 同时检查三组前提
python3 -BOS "$D/2026-12-28-periodic/hinges/replay.py"

# 三种绕行修正与零频谱区间。加 --full 重算到边长 8
python3 -BOS "$D/2026-12-28-periodic/defect/replay.py"
# 周期表的存档检查与面积率。完整计算在 rebuild.py 后加 --full --sanitize
python3 -BOS "$D/2026-12-28-periodic/periods/rebuild.py" "$(mktemp -d)"
python3 -BOS "$D/2026-12-28-periodic/periods/rate.py"
# 混合网的全部有理数、单链路列和角圈反例
python3 -BOS "$D/2026-12-28-periodic/networks/replay.py"
# 四向热迹、高自旋截断、绕行首项。第二条还会独立重算边长 5、6 的波函数
python3 -BOS "$D/2026-12-28-periodic/replay.py"
python3 -BOS "$D/2026-12-28-periodic/replay.py" --full
# 六阶独立表、几何、预算和观测判据的小例子。第二条从空目录逐块重建
python3 -BS "$D/2026-12-27-independent/replay.py"
python3 -BS "$D/2026-12-27-independent/replay.py" --full
# 论文附录 A 的逐行求和、余项和附录 B 的算术常数
python3 -BS paper/no-band-counting-2026-12-27/check_bounds.py
# 两能级证书、二维矩阵与历史原件
python3 -BOS reproduce/verify_all.py
# 奇矩和消元的六组参数
python3 -BOS "$D/2026-12-25-local-gap/replay.py"
# 六阶漂移的账本核验及另一套有限检查
python3 -BOS "$D/2026-12-26-gap/verify.py"
python3 -BOS "$D/2026-12-26-gap/crosscheck.py"
# 低带、探针、通量排序、中性筛查、热平均、符号判据和双副本
python3 -BOS "$D/2026-12-26-boundary/replay.py" --only pole probe flux reveal rotor signs replica --numerical
```

[第一篇正文及证书](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/papers/paper/01-uniform-physical-gap)在 `papers` 分支。解压 `supplement.zip` 后在解压目录运行 `python3 -BOS verify.py --full`，从头重算两套六阶自旋表。

[随文复现说明](paper/no-band-counting-2026-12-27/README.md)给出完整重建六阶表、逐字节比较输出和编译 PDF 的命令。

最后一条还会运行数值对照，需要 NumPy、SciPy 和 mpmath。移除 `--numerical` 可以只核对所选模块的标准库部分。原始轨迹重建、六阶枚举重建和完整位置表复算见后文对应的分项命令。

## 1. 环境与入口

使用 Python 3.11 或更新版本。正式复核入口仅依赖 Python 标准库及随包附带模块，不需要安装 SDP 求解器。完整历史资源重放使用 POSIX 的 `wait4`，支持 Linux/macOS；Windows 请在 WSL 中运行。

在仓库根目录运行：

```sh
python -O -B -S reproduce/verify_all.py
```

它检查原始快照哈希，创建临时副本，然后运行：

1. 单方格双对易子的一般次数多项式恒等式、自由端与三个有限反例。
2. 从原始分数重建 16 行有限证书账本，保留 4 行未得到正下界的结果。
3. 两组三维受限对偶的独立重算。
4. note 中新增的有限几何、四阶系数和误差预算检查。
5. 完整二维 63 维物理矩阵的独立 Haar/配对基底验证。
6. 早期三维受限对偶的重新计算。
7. 更早的 9 组固定参数秩一见证及其原始有限预算。

复算在临时目录进行，结果写入 `run_outputs/latest/`。每项都有 stdout、stderr、退出码、用时和可用的进程峰值 RSS。关键检查均用显式异常，`-O` 不会移除。

完整模式追加历史 20 项重放和包含完整二维矩阵装配的基准：

```sh
python -O -B -S reproduce/verify_all.py --full
```

本轮历史 20 项重放约 113 秒，其中完整局部六阶规范计算占主要时间。运行时间依硬件而变；这不是三维大体积矩阵 SDP 的求解时间。

## 2. 本轮实际复核结果

| 工作 | 结果 | 时间/资源 |
| --- | --- | --- |
| 原交付包的 manifest | 24 个条目长度和哈希一致 | 原 ZIP SHA-256 保存在 [provenance](results/provenance.json) |
| 三个历史归档恢复 | PASS | 0.081 秒 |
| note 两组受限对偶 | PASS | 0.126 秒 |
| note 新增有限输入 | PASS | 0.394 秒 |
| 20 项有限重放 | 全部 PASS | 113.407 秒；最高进程 RSS 75440 KiB |
| 完整二维独立重建 | PASS | 1.947 秒；RSS 17184 KiB |
| 单面、交织子重数、三维枚举预检 | PASS | 五项基准；预检按资源上限退出属于预期结果 |

这张表是独立恢复原归档时的实测。统一发布入口的验收记录另外放在 [release_core.json](logs/2026-12-10/release_core.json)，避免把历史和新运行混成一条数据。

当前统一入口的完整模式也已运行通过：[release_full.json](logs/2026-12-10/release_full.json)。它包含 9 个顶层作业，其中历史重放展开为 20 项；本次总用时约 131.287 秒，最高顶层作业记录的进程 RSS 为 113784 KiB。

GitHub 首次发布前，在 macOS arm64、Python 3.13.8 下再次运行完整模式。9 个顶层作业全部通过，历史重放的 20 项均通过，用时 47.82 秒。复跑前后核对了 215 个历史文件的哈希。

二维重建有独立的矩阵积分和物理基底检查，但与主后端共用惯性算法。20 项重放不包含全部可能分析命题；具体列表保存在 JSON 中。

## 3. 数据、依赖与修改规则

- `legacy/` 是恢复后的历史快照，其每个文件的哈希在 [legacy_manifest.json](results/legacy_manifest.json) 中。
- `results/finite_certificates.json` 保留准确分数。Markdown 的小数仅用于阅读。
- `legacy/src/lp_audit.py` 是旧的可选浮点 LP 审计，需要 SciPy；不在以上正式入口里。因此不能把整份历史档案的所有脚本都说成零第三方依赖。
- 旧脚本有的会写同目录数据，所以统一入口始终复制到临时目录执行。
- 若要修改算法，保留旧快照并建立新版本；同步更新数据、结果状态和研究计划。不要只更新显示的小数。

要重建当前结果表，可以运行：

```sh
python -O -B -S reproduce/build_result_tables.py
python -O -B -S reproduce/build_result_tables.py --check
```

文档与目录的检查入口：

```sh
python -O -B -S reproduce/check_release.py
```

## 4. 验证成功意味着什么

它确认列明的有理恒等式、矩阵入口、有限正性、几何、尾部扣除和预算与存盘记录一致。它不自动证明有根 Fourier 范数的所有估计、无限体积动力学、GNS 谱识别或任意精度终止性。这些证明稿按 [PROOF_STATUS](docs/PROOF_STATUS.md) 的依赖逐项阅读。

原始 note 和嵌套研究包仍在 [archive](archive/)，便于比对来源；正常复现无需手动解开多层压缩包。

## 2026-12-24 补充复跑

[本次独立探索/协作研究归档](research/free-exploration/2026-12-24-collected/README.md)：固定方格扩基、动量分辨原型、体积能隙及矩形四静态源的整理与复跑，以及有限转移矩阵负回归；不将有外荷或单方格结论视为全谱定理。

## 2026-12-25　局域奇矩的独立复算

在仓库根目录运行，Python 3.11 以上，仅使用标准库。

```sh
python3 -O -B -S research/free-exploration/2026-12-25-local-gap/replay.py
```

新入口先运行 [recheck.py](research/free-exploration/2026-12-25-local-gap/recheck.py)，再比较原版 verify.py 的输出、交接时精确 JSON 的摘要和[本次分数](research/free-exploration/2026-12-25-local-gap/check.json)。它另核对[原预算](research/free-exploration/2026-12-25-local-gap/results.txt)、[局域积分](research/free-exploration/2026-12-25-local-gap/cluster-results.txt)、[负对照](research/free-exploration/2026-12-25-local-gap/audit-results.txt)及[已有几何枚举](research/free-exploration/2026-12-25-local-gap/geometry.json)。单独执行 recheck.py 可向标准输出重建 check.json。失败初稿的浮点输出只作历史对照，程序不读取。

本次在 Python 3.13.8、macOS arm64 上运行，[核心模式](logs/2026-12-25/core.json)通过 7 项，[完整模式](logs/2026-12-25/full.json)通过 9 项，含历史重放 20 项。上述新入口单独执行，见[审查记录](research/2026-12-25-local-gap.md)。

## 2026-12-26　六阶、双面块和虚时间估计

```sh
D=research/free-exploration/2026-12-26-gap
python3 -O -B -S "$D/verify.py"
python3 -O -B -S "$D/crosscheck.py"
python3 -O -B -S "$D/verify.py" --full
```

[快速模式](research/free-exploration/2026-12-26-gap/results.txt)重算四阶并读入六阶账本。[完整模式](research/free-exploration/2026-12-26-gap/full.txt)重新构造 8365 条记录并比较分数，耗时数分钟。两份日志后面均附第二条命令的输出。程序从同级 12 月 25 日模块导入几何定义。两项预期失败的耦合点和一个盒估计失败保留在日志中。详见[研究记录](research/2026-12-26-gap.md)。

另跑[原核心模式](logs/2026-12-26/core.json)、[原完整模式](logs/2026-12-26/full.json)及 12 月 25 日入口。Python 3.13.8，macOS arm64。上述新命令单独运行。

## 2026-12-26　跨界、压力和磁极点

从仓库根目录运行。新入口[按模块复算](research/free-exploration/2026-12-26-boundary/replay.py)，独立于旧版 `verify_all.py`。

```sh
D=research/free-exploration/2026-12-26-boundary
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -BOS "$D/replay.py" --only curtain stack gauge diagonal holonomy pole
python3 -BOS "$D/replay.py"
python3 -BO "$D/replay.py" --full --numerical
```

前两条使用标准库。第一条只查穿界层、分层全格、顶点转动和低带，第二条扩大到各模块保存的有限检查。第三条另重建六阶响应、开曲面与位置表，复算数值诊断，编译 C++17 路径测试并检查样本，默认不重跑长链。浮点文本比较可能随平台变化。本次环境为 macOS arm64，Python 3.13.8、NumPy 2.4.6、SciPy 1.17.1、mpmath 和 Apple clang++。长计算入口如下。

* 十二阶纯 Python 体压力三路重建用 `python3 -BOS "$D/replay.py" --only bulk --bulk`。
* [十四阶体压力](research/free-exploration/2026-12-26-boundary/bulk/FOURTEEN.md)、[直绕行线](research/free-exploration/2026-12-26-boundary/string/README.md)与[标量和位置极点](research/free-exploration/2026-12-26-boundary/pole/README.md)的 C++17 / GMP 重算单列。常规复跑不会从零展开全部 7,001 个频率输入。
* [路径实验](research/free-exploration/2026-12-26-boundary/paths/README.md)附种子、生成方法、批次统计与误差限制。已保存的样本不能用于证明最大相关上界。

[长圈和真实通量谱权](research/free-exploration/2026-12-26-boundary/holonomy/CHECKS.md)用 `python3 -BOS "$D/replay.py" --only holonomy` 比较有理系数、混合导数、共同噪声、周期图与变形绕行线。局部导数的有限差分为浮点诊断。

[闭合面的压力归约](research/free-exploration/2026-12-26-boundary/diagonal/CHECKS.md)用 `python3 -BOS "$D/replay.py" --only diagonal` 复核层权重、对角固定缝、错误单侧公式及角度常数。

[顶点转动与后窗](research/free-exploration/2026-12-26-boundary/gauge/CHECKS.md)单独运行 `python3 -BO "$D/replay.py" --only gauge --numerical`。去掉 `--numerical` 只需标准库，仍会计算混合自旋的定点数区间。

[分层全格](research/free-exploration/2026-12-26-boundary/stack/CHECKS.md)单独运行 `python3 -BOS "$D/replay.py" --only stack`。包含 960 种平面配对、张量系数交叉测试、角响应和末端有理不等式。

多点更新可单独运行 `python3 -BO "$D/replay.py" --only curtain --numerical`。[两类有理区间计算](research/free-exploration/2026-12-26-boundary/curtain/ALL_SIDES.md)、[多接触常数](research/free-exploration/2026-12-26-boundary/curtain/many.txt)与[分拆枚举](research/free-exploration/2026-12-26-boundary/curtain/incidence.txt)均用标准库。[有限网格对照](research/free-exploration/2026-12-26-boundary/curtain/quadrature.py)使用 NumPy。

## 2026-12-27　截面翻转、电尾和低能带

从仓库根目录运行。以下无需第三方库，含定向星的两种有理装配和按位置重新生成的矩阵表。

```bash
D=research/free-exploration/2026-12-26-boundary
python3 -BOS "$D/replay.py" --full --only membrane electric pole
```

本机单线程实测墙钟 144.79 秒，用户 CPU 142.12 秒，峰值驻留字节 562593792。其余步骤分别见[截面标架与定向星](research/free-exploration/2026-12-26-boundary/membrane/README.md)、[四种电能比较](research/free-exploration/2026-12-26-boundary/electric/README.md)、[重建十四阶分位置表](research/free-exploration/2026-12-26-boundary/pole/README.md)及[五阶高壳列](research/free-exploration/2026-12-26-boundary/pole/ROOTED.md)。后两项完整重算使用 C++17 和 GMP。快速入口核对保存的高阶输入所给出的后续计算。

### 2026-12-27　开口截面与边界标签

```bash
cd research/free-exploration/2026-12-26-boundary
python3 -BOS replay.py --only disorder
```

[本次入口](research/free-exploration/2026-12-26-boundary/disorder/README.md)只用标准库和仓库内的星算法。核对星矩阵、正代价、熵常数、几何及极小中心重叠的整数证书。本机单进程后台优先级实测墙钟 20.85 秒，用户 CPU 18.58 秒，峰值驻留 98844672 字节。另在该目录用 `python3 -BOS disorder/square.py --initial` 可重现最初精度不够的交错和。

### 2026-12-27　有限读数与通量第二能量

```bash
cd research/free-exploration/2026-12-26-boundary
python3 -BOS replay.py --only reveal
```

[记录](research/free-exploration/2026-12-26-boundary/reveal/README.md)包括常数、八字符、十二张图、Haar 矩、四态链的全部短记录及最坏噪声例。也重放 [masks.py](research/free-exploration/2026-12-26-boundary/reveal/masks.py) 的随机揭示、直和及切口检查。仅使用 Python 标准库。

### 2026-12-27　热平均

```bash
cd research/free-exploration/2026-12-26-boundary
python3 -BOS replay.py --only heat
```

[重放说明](research/free-exploration/2026-12-26-boundary/heat/README.md)包括两圈周期边枚举、有理时间界和已重跑的定向星输入。仅 heat 两项实测后台单进程墙钟 1.21 秒、用户 CPU 1.11 秒、峰值驻留 21200896 字节。含星输入可另用 `python3 -BOS replay.py --only membrane`。

[时变双层](research/free-exploration/2026-12-26-boundary/heat/SPEED.md)沿用上面的 heat 入口。加 `--numerical` 可另作对数时间网格积分。两圈几何、静态上界、时变有理上界和浮点核对合计实测后台墙钟 3.81 秒，用户 CPU 3.60 秒，峰值驻留 21381120 字节。

[全格下界](research/free-exploration/2026-12-26-boundary/heat/FULL.md)在 heat 入口新增 `full.py` 和 `comparison.py`。原 `pressure/verify.py` 复跑与记录逐字节一致，墙钟 16.50 秒。单独运行 `comparison.py` 的独立装配与整数验正用时 116.88 秒，用户 CPU 114.14 秒，峰值驻留 269205504 字节。

### 2026-12-27　局部斑块和重合

```bash
cd research/free-exploration/2026-12-26-boundary
python3 -BOS replay.py --only patch
```

[有限图及有理核对](research/free-exploration/2026-12-26-boundary/patch/README.md)重放六组掩码、磁势阈值、拼接和加权割。后台实测墙钟 10.53 秒，用户 CPU 10.24 秒，峰值驻留 60932096 字节。

### 2026-12-27　符号图与对偶路径

```bash
cd research/free-exploration/2026-12-26-boundary
python3 -BOS replay.py --only signs
```

[有理核算和矩形枚举](research/free-exploration/2026-12-26-boundary/signs/README.md)两项重放实测后台墙钟 0.45 秒，用户 CPU 0.38 秒，峰值驻留 20955136 字节。解析结论另见[连通性证明](research/free-exploration/2026-12-26-boundary/signs/STAR.md)。

### 2026-12-27　方格磁能与虚时间

```bash
cd research/free-exploration/2026-12-26-boundary
python3 -BOS replay.py --only rotor --numerical
```

[模块](research/free-exploration/2026-12-26-boundary/rotor/README.md)生成 103 条支撑线、独立检查 1904 段、外包静态及双层积分、检验各耦合行和一般正耦合余项。去掉 `--numerical` 可跳过 NumPy 角度比较。五项合计实测后台墙钟 49.84 秒，用户 CPU 49.06 秒，峰值驻留 69664768 字节。

## 2026-12-27　高斯记录与逐表删减

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

本次增加[相邻权表和时间常数](research/free-exploration/2026-12-26-boundary/signs/slab.py)、[小方格的路径及割](research/free-exploration/2026-12-26-boundary/signs/slab_check.py)、[全观测的热核与分位数](research/free-exploration/2026-12-26-boundary/signs/endpoint.py)。分别比对[有理结果](research/free-exploration/2026-12-26-boundary/signs/slab.txt)、[有限枚举](research/free-exploration/2026-12-26-boundary/signs/slab_check.txt)和[核的区间](research/free-exploration/2026-12-26-boundary/signs/endpoint.txt)。含原有两项共五项。连续高斯后验的真实矩尾并未由这些检查算出。

## 2026-12-27　二元取向检验

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

在该组五项基础上新增[实球谐](research/free-exploration/2026-12-26-boundary/signs/label.py)、[张量槽极化](research/free-exploration/2026-12-26-boundary/signs/label_check.py)、[极分解与外推](research/free-exploration/2026-12-26-boundary/signs/extrapolate.py)、[顺序重抽](research/free-exploration/2026-12-26-boundary/signs/scan.py)。记录为[实坐标](research/free-exploration/2026-12-26-boundary/signs/label.txt)、[矩阵](research/free-exploration/2026-12-26-boundary/signs/label_check.txt)、[外推系数](research/free-exploration/2026-12-26-boundary/signs/extrapolate.txt)和[两站枚举](research/free-exploration/2026-12-26-boundary/signs/scan.txt)。程序只核验有限代数和反例，未用取样估计替代任意体积证明。

## 2026-12-27　中性筛查

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only reveal
```

在原三项上增加[筛查常数及树顺序](research/free-exploration/2026-12-26-boundary/reveal/screen.py)和[非嵌套条件表](research/free-exploration/2026-12-26-boundary/reveal/entropy.py)，对应[有理判定](research/free-exploration/2026-12-26-boundary/reveal/screen.txt)与[联合枚举](research/free-exploration/2026-12-26-boundary/reveal/entropy.txt)。解析证明见[中性筛查](research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md)和[远端条件](research/free-exploration/2026-12-26-boundary/reveal/DISTANT.md)。

## 2026-12-27　平行移动

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only rotor
```

增加[二次式最小值](research/free-exploration/2026-12-26-boundary/rotor/transport.py)、[独立分段证书与 Casimir](research/free-exploration/2026-12-26-boundary/rotor/transport_check.py)、[有序乘积与指数常数](research/free-exploration/2026-12-26-boundary/rotor/moving_walk.py)，原始输出见[支撑表](research/free-exploration/2026-12-26-boundary/rotor/transport.txt)、[二分表](research/free-exploration/2026-12-26-boundary/rotor/transport_check.txt)和[张量积检查](research/free-exploration/2026-12-26-boundary/rotor/moving_walk.txt)。

## 2026-12-27　静态重抽和分块反例

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

增加[三站随机扫描和两站对偶](research/free-exploration/2026-12-26-boundary/signs/scan_long.py)、[三球块的偶矩法及独立投票](research/free-exploration/2026-12-26-boundary/signs/amplify.py)，见[有理矩阵核对](research/free-exploration/2026-12-26-boundary/signs/scan_long.txt)和[分块输出](research/free-exploration/2026-12-26-boundary/signs/amplify.txt)。

## 2026-12-27　最低强度与接触图

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs --numerical
```

[单列常数](research/free-exploration/2026-12-26-boundary/signs/column.py)、[符号权枚举](research/free-exploration/2026-12-26-boundary/signs/lift.py)、[数据汇总](research/free-exploration/2026-12-26-boundary/signs/graph_data.py)和[独立核对](research/free-exploration/2026-12-26-boundary/signs/graph_check.py)。数值重放需 mpmath 和 C++17。默认只校验压缩前摘要与统计表，不重新生成生产链。[全批次命令](research/free-exploration/2026-12-26-boundary/signs/MEASURE.md)含原采样器对照，原核及更新顺序均保留。

## 2026-12-27　夹层和同时检验所有层

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[有限表程序](research/free-exploration/2026-12-26-boundary/signs/product.py)重建热浴核，以有理运算核对全奇表的乘积界、预解损失及保留纵线乘积的夹层更新。解析证明见[条件投影](research/free-exploration/2026-12-26-boundary/signs/STITCH.md)和[多层代价](research/free-exploration/2026-12-26-boundary/signs/PRODUCT.md)。

## 2026-12-27　共同外部下的两份法向层

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only replica --numerical
```

[解析与汇总入口](research/free-exploration/2026-12-26-boundary/replica/README.md)给出每个批次的重建命令。普通重放只用标准库检查原始摘要与分块统计。数值选项加做 mpmath 独立字符矩，不会重跑生产链。

## 2026-12-27　非负权与时间片检验

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[对偶核验](research/free-exploration/2026-12-26-boundary/signs/dual_weights.py)检查奇空间有理主元、互补松弛和负权截断的反例。[周期核验](research/free-exploration/2026-12-26-boundary/signs/cycle.py)计算四元数平均、预留符号、可独立留出的边数及标量红外和余量。

## 2026-12-27　树路后缀和双副本对照

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs replica --numerical
```

[树路核对](research/free-exploration/2026-12-26-boundary/signs/tree_tail.py)检查 12 棵周期树中各组新末段未被更早路径使用，以及 Fourier 和的分数门槛。[双副本重放](research/free-exploration/2026-12-26-boundary/replica/README.md)新增 `long6` 与 `fixed6`。

## 2026-12-27　树路层级与球帽

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[层级核对](research/free-exploration/2026-12-26-boundary/signs/suffix.py)和[球帽常数](research/free-exploration/2026-12-26-boundary/signs/alignment.py)分别核对依赖计数与指数余量。

## 2026-12-27　协变梯度盒估计

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[有理数与小盒检查](research/free-exploration/2026-12-26-boundary/signs/tail.py)包括桥核上界、球帽指数、路径图惯性、周期分盒及外延零边计数。正弦试探的逐边求和是浮点检查。

## 2026-12-27　好盒距离与签名周期

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[有限检查](research/free-exploration/2026-12-26-boundary/signs/green.py)覆盖路径数、时空方格的线性插值、加权双线性恒等式和四元数乘法表。

## 2026-12-27　高电谱和锚点加密

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs replica --numerical
```

[反向比较的有限核对](research/free-exploration/2026-12-26-boundary/signs/reverse.py)检验字符乘法、双重交换子和奇频角矩。[双副本汇总](research/free-exploration/2026-12-26-boundary/replica/analyze.py)增加 `fine6`。

## 2026-12-27　持续概率、端点遗忘和开闭链

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[持续概率例](research/free-exploration/2026-12-26-boundary/signs/persistence.py)用精确分数重放快慢两状态链。[开闭链核对](research/free-exploration/2026-12-26-boundary/signs/loops.py)遍历时变正矩阵并逐路计算带权周期迹和自由端矩阵元。

## 2026-12-27　局部桥与较大深度

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs replica --numerical
```

[局部桥](research/free-exploration/2026-12-26-boundary/signs/local_bridge.py)检查跨缝面数和奇函数等号。[径向求积](research/free-exploration/2026-12-26-boundary/signs/overlap_check.py)对小规模直接乘积分母与 Fourier 表达式作交叉检查。[生产链](research/free-exploration/2026-12-26-boundary/replica/README.md)增加 `deep10` 与 `free12`。

## 2026-12-27　初态耗散和局部核比

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only signs
```

[有限状态微分](research/free-exploration/2026-12-26-boundary/signs/dissipation.py)与[核复合](research/free-exploration/2026-12-26-boundary/signs/patch_ratio.py)分别检验密度比导数和带符号传播。

## 2026-12-27　从壳层和原始分块复算

```bash
python3 -BOS research/free-exploration/2026-12-26-boundary/replay.py --only replica --numerical
```

[十进制复算](research/free-exploration/2026-12-26-boundary/replica/row_audit.py)先从生产链的 CSV 及日志重建主数值、分块误差与配对差，最后读主报告比对。[近邻余项](research/free-exploration/2026-12-26-boundary/replica/RESIDUAL.md)另用配对删块误差。

## 2026-12-27　续算结束后的复核

在仓库根目录运行通用对照或只核验本轮路径程序。

```bash
D=research/free-exploration/2026-12-26-boundary
python3 -BOS "$D/replay.py" --numerical
python3 -BOS "$D/replay.py" --only paths signs replica --numerical --full
```

重建两组[双副本先导轨迹](research/free-exploration/2026-12-26-boundary/replica/data/trial/raw.sha256)，在同一系统和编译环境逐字节比较。

```bash
set -e
cd research/free-exploration/2026-12-26-boundary/replica
out=$(mktemp -d)
python3 -BOS sample.py "$out" short fast1
for file in short.csv short.log fast1.csv fast1.log
do
  gzip -cd "data/trial/$file.gz" | cmp - "$out/$file"
done
```

[原始表独立核对](research/free-exploration/2026-12-26-boundary/replica/row_audit.py)另从各层壳的原始贡献求和，已覆盖 18 条正式链。有限计算核验不代替解析推导。
