# 用虚时间的磁响应确定低能谱

[本轮总览](../../../2026-12-26-boundary.md) · [频率与极点](FREQUENCY.md) · [两套算法](METHODS.md) · [位置矩阵](SPACE.md) · [有理数检验](certificate.txt)

固定格距，三空间维，均匀周期格 $`L\ge8`$，物理 Gauss 空间，$`W=\operatorname{Tr}U/2`$。下文以 $`\kappa`$ 为能量单位。先确定磁探针看见哪些低态，再讨论哪一个最低。

1. [新的全阶证明](RENEWAL.md)用[一次返回](RETURN.md)、[连续十二步](POWERS.md)和[五阶带标记列](ROOTED.md)构造三支动量谱。对 $`0\le r\le0.15`$，切口 $`(0,3.04]`$ 内没有漏态。原先[半径 0.1 的证明](GRAPH.md)在其适用范围保留较高的 $`10/3`$ 切口。
2. [联合谱](BAND.md)按新的预算传到周期真空局域极限的物理 GNS 表示。在 $`0\lt r\le0.1226`$，切口内的谱纯绝对连续。
3. [最低点比较](RENEWAL.md)在 $`0\lt r\le0.1017`$ 把最低能量定位到零动量的立方标量。端点的物理隙为 $`[2.9982171035392855,2.9982454282774032]`$ 内的数。[有理复算](refined.txt)和[另一套递推核验](confirm.txt)覆盖六个参数。[下一组比较](next-endpoints.txt)超过预算，不据此判断谱序。
4. [标量表](scalar.csv)给出位移至 $`r^{12}`$ 的准确系数。代 $`r=1`$ 的[截断和](results.txt)约为 2.69645441718177。此处缺少收敛和尾项控制，也缺少谱序证明。不能据此给出 $`r=1`$ 的正下界。

## 数据与核验

每个运动方程需要两次标记。下表的“阶”指包括两次标记的总插入次数，能量展开阶数少二。输入来自[几何面词](../bulk/README.md)，计算振幅只取几何列。

| 对象 | 保存内容 | 核验 |
| --- | --- | --- |
| 零动量 | [逐词主部](principal.csv.gz)、[极点和](sums.csv)，总插入至 14 阶 | [7001 组主部逐项比对](consensus.txt)、零标记压力、极点重建和高重极点关系 |
| 零频 | [普通坐标输出](origin.dat.gz) | 总插入至 10 阶，157 组逐项对比二次伸缩导数 |
| 位置 | [前 950 组](pairs.dat.gz)、[新增 6051 组](fourteen/)、[矩阵](spatial.csv)、[各阶范数](spatial_norms.csv) | 总插入至 14 阶，扣去两探针后位置矩阵至 12 阶，详见[复核记录](CHECKS.md) |

[独立核验](audit.py)从保存表重建标量关系，另按全立方轨道枚举位置、计算距离和矩阵卷积。[新预算](refined.py)和[第一版预算](certificate.py)都使用有理计算，第一版单独读取[当时的十阶位置表](spatial-ten/spatial_norms.csv)。[早期通过](early.txt)与[早期失败](early-failure.txt)保留作比较。[计时记录](timing.txt)含多进程、暂停和调度变化，不能据其系统墙钟栏换算加速比，单进程小样见[同批比较](profile.txt)。

单侧预解式的十四阶任务先完成 126 个分片后为调整并发中断，未完的分片从头重算。重启保留已完成的分片，合并后按几何编号逐项比较全部 6,051 行。十二阶及以下另有 950 行，也和放宽幂次裁剪的计算逐项相符。两算法共用几何词和迹约定，未独立重建空间分类。

在本目录，快速核验使用 Python 3.11 或以上版本的标准库。

```sh
set -eu
python3 -BOS audit.py
python3 -BOS six.py
python3 -BOS certificate.py
python3 -BOS band.py
python3 -BOS power.py
python3 -BOS power_check.py
python3 -BOS refined.py
python3 -BOS confirm.py
d=$(mktemp -d)
python3 -BOS space.py pairs.dat.gz principal.csv.gz "$d/space" --order 14 --fourteen fourteen
cmp spatial.csv "$d/space/spatial.csv"
cmp spatial_norms.csv "$d/space/spatial_norms.csv"
```

## 从几何重建

C++17 和 GMP 的 C++ 接口。下列命令从本目录运行，在临时目录保存所有中间结果。默认单进程。十四阶需要较长时间。压缩格式可能随 zlib 版本变化，比较解压后的字节。

```sh
set -eu
d=$(mktemp -d)
echo "$d"
for name in response oneside paired
do
  c++ -std=c++17 -O3 -I/opt/homebrew/include "$name.cpp" \
    -L/opt/homebrew/lib -lgmpxx -lgmp -o "$d/$name"
done
for name in response oneside
do
  python3 -BOS run.py "$d/$name" "$d/$name-12" --order 12
  python3 -BOS run.py "$d/$name" "$d/$name-14" --start 14 --order 14
done
cmp "$d/response-12/through12.out" "$d/oneside-12/through12.out"
for f in "$d"/response-14/14-*.out
do
  cmp "$f" "$d/oneside-14/$(basename "$f")"
done
python3 -BOS collect.py "$d/response-12/through12.out" "$d/tables" \
  --order 14 --fourteen "$d/response-14" > "$d/results.txt"
cmp results.txt "$d/results.txt"
for f in scalar.csv sums.csv
do
  cmp "$f" "$d/tables/$f"
done
gzip -dc principal.csv.gz > "$d/published"
gzip -dc "$d/tables/principal.csv.gz" | cmp "$d/published" -
python3 -BOS run.py "$d/oneside" "$d/check" --order 10 --origin 4
gzip -dc origin.dat.gz | cmp "$d/check/through12.out" -
python3 -BOS run.py "$d/paired" "$d/positions" --order 12 --pairs
gzip -dc pairs.dat.gz | cmp "$d/positions/through12.out" -
python3 -BOS run.py "$d/oneside" "$d/review" --order 12 --polar
cmp "$d/positions/through12.out" "$d/review/through12.out"
python3 -BOS run.py "$d/paired" "$d/positions14" --start 14 --order 14 --pairs
python3 -BOS run.py "$d/oneside" "$d/review14" --start 14 --order 14 --polar
for f in "$d"/positions14/14-*.out
do
  cmp "$f" "$d/review14/$(basename "$f")"
  gzip -dc "fourteen/$(basename "$f").gz" | cmp "$f" -
done
```

五阶带标记列的两套完整重算见[列证书](ROOTED.md)。用 `response --pairs` 可不经反向传播复算位置，用 `oneside --pairs` 可改用另一套坐标和频率递推。`response --wide` 放宽 Laurent 阶数裁剪。`run.py` 按几何顺序分片，指定 `--checkpoint 路径` 时，创建该文件会使调度器在当前批完成后退出，尚有工作时返回 75。去掉此参数，以相同的程序、分片大小、输出目录和模式加 `--resume` 重启。续算只核查分片编号，不能识别更换算法，换算法请用新目录。
