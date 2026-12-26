# 固定观测历史下的切片估计

[条件响应的定义](FILTER.md) · [单时刻 Hessian 判据](PLANE.md) · [层间传递](../flow/README.md) · [连续时间更新](../paths/README.md)

检验的是给定历史、给定方向的有限列空间。对 [FILTER 式 (1)](FILTER.md) 中的 $`K`$，限制隐藏变量测试函数只会使真值下降；样本估计另有统计偏差，不能据此给 $`K`$ 作严格上界或下界。三类盒仍缺所有历史的一致上界。

## 1. 连续时间的方向导数

采用乘积 Haar 起点、自由末端，给定一个切向平面的静态历史到中点为止。其余链路连同未来观测平面都在完整磁权下积分。方格插入时刻沿连续时间采样。[输入](event_input.py)固定四阶计算中产生的测试方向，各列按精确 Haar Gram 判别是否增加秩，给定以后不再用链上拟合值选列。较大薄盒的[局部生成](thin_input.py)只在生成探针时用支撑筛选，[四种输入逐字节相等](thin_input.txt)，实际动态没有省略远端面。

对中点的观测变量施加小旋转。向未来沿长度一或二的线性轮廓将旋转降到零，或在整个未来保持不变。对未来积分作相应保 Haar 换元，得到同一初值导数的三种估计。相邻读出点的旋转角之差乘热核的对数导数，每个磁事件另加 $`\partial\log(1+W_p)`$ 乘所在时刻的轮廓。全未来常旋转时热项为零。见[观测器](../paths/slice_observer.hpp)及[梯度检验](score_check.cpp)。在这里针对此静态输入，三条虚单位方向由整体共轭对称等价，故对内积和梯度平方各除三。计分及探针的一阶均值由同一对称性为零。

令 $`b_i`$ 为计分和探针的交叉均值，$`G_{ij}`$ 为两个探针在隐藏变量上的梯度内积均值。输出 `K1`、`K2`、`Kfull` 分别用首列、前两列及全部八列求 $`b^T G^{-1}b`$。全部列为 `f D K6 K9 K12 K14 K16 K17`。联合链在解方程前合并样本矩。另用一条链训练系数 $`v`$，在另一条上计算 $`2v^T b-v^TGv`$，该项误差只反映测试链。以连续 500 个扫描为一批做删一批 jackknife，另列 1000 扫描分批。未对混合误差或所有外部取上界。

| $`r=1`$ 的条件输入 | 每链扫描数 | 全未来计分的八列估计 | 标准误 |
| --- | ---: | ---: | ---: |
| 五平面，横向三，交替出边，中间两链 | 40,000 | 0.086377 | 0.004912 |
| 同盒，平坦出边 | 32,000 | 0.026357 | 0.002196 |
| 五平面，横向三，交替出边，靠外一层两链 | 60,000 | 0.104911 | 0.004889 |
| $`s=4`$ 的薄盒，深度四两链 | 40,000 | 0.071223 | 0.003900 |
| 同盒，深度六两链 | 40,000 | 0.066537 | 0.003809 |

[原组](event_diagnostics.txt)还包含零耦合、半耦合、时间加倍、缩小读出间距和加宽的对照。[附加组](extra/event_diagnostics.txt)改变平面位置、方向及固定边界。[薄盒组](thin/event_diagnostics.txt)用 $`(3s+2)\times(2s+1)^2`$ 的顶点盒，观测方向为 `corner`。每条链先作 1500 次预热。参数、初值和种子由 [event_run.py](event_run.py) 给出。靠外那一组的两个跨链全未来目标分别约 0.09850、0.10989；用六平面充分值 $`k^2=0.09`$ 作试算已显紧张。五平面的小盒和给定方向不足以否定所需尺寸的大盒判据。

## 2. 另一次网格实验

[切片网格程序](snapshot.cpp)用时间分步与中点条件更新，变更网格、未来条件更新的扫描间隔及支撑长度。保留[全部数据摘要](slice_diagnostics.txt)，含梯度、Hessian、分部积分残差、条件滞后及二列解。滞后零的估计与长滞后有差别，时间网格也带来误差。此组不与连续时间链合并。

## 3. 复算

本目录含四套 `*_chains.csv` 和 `*_batches.npz`，可按下列命令重算表格。批次文件保存均值，原始逐扫描压缩流及逐链过程日志未随仓库发布。CSV 中的 SHA-256 识别当次压缩文件，压缩时间戳本身也会改变摘要。

```sh
python3 -BO sample_analysis.py
python3 -BO event_analysis.py
python3 -BO event_analysis.py --out extra
python3 -BO event_analysis.py --out thin
python3 -BO ../paths/regression.py --heat
```

从头采样用 C++17、NumPy、SciPy 和 mpmath。用新目录，避免写入归档。

```sh
w=$(mktemp -d)
python3 -BO sample_run.py "$w/grid" --workers 1
python3 -BO sample_analysis.py --raw "$w/grid" --out "$w/grid-stats"
python3 -BO event_run.py "$w/main"
python3 -BO event_analysis.py --raw "$w/main" --out "$w/main-stats"
python3 -BO event_run.py "$w/extra" near0 near1 rim field near4
python3 -BO event_analysis.py --raw "$w/extra" --out "$w/extra-stats" near0 near1 rim field near4
python3 -BO event_run.py "$w/thin" s2edge s4edge0 s4edge1 s4mid0 s4mid1
python3 -BO event_analysis.py --raw "$w/thin" --out "$w/thin-stats" s2edge s4edge0 s4edge1 s4mid0 s4mid1
```
