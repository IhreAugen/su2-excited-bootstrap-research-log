# 十六阶连通内积与八阶试探矩阵

[第八列和接缝符号](PREFIX.md) · [十七阶末列](SEVENTEEN.md) · [有理数表](sixteen/) · [验证输出](check16.txt) · [矩阵交叉核对](wave8.txt) · [复现程序](replay16.py) · [运行记录](verification16.txt)

[八阶谱隙证书](../trace60/EIGHTH.md)使用下列矩阵并单独验证算子余项。

在 $`A=(2,3,3)`$ 和 $`B=(3,3,3)`$ 上取均匀 $`G=h-rW`$，$`W`$ 为面半迹之和。保留全部中心通量。这里构造的试探向量属于中性扇区。$`A`$ 另算一条和两条磁接缝。$`B`$ 沿用无扭转的周期边界。

## 1　缺少的对角元

令 $`\psi(r)=\sum_i r^i\psi_i`$ 为常数分量固定为 1 的真空解析支，$`p_n=[r^n]\bigl(-\min G\bigr)`$。在 $`r=0`$ 的邻域取系数。固定耦合处只使用有限维的向量，不需要把该点放进级数的收敛圆。

记 $`P_q`$ 为 $`4h=q`$ 的投影，$`M_{ij}(q)=\langle\psi_i,P_q\psi_j\rangle`$，$`C=\log M`$ 指生成函数
```math
 M(x,y,z)=\langle\psi(x),z^{4h}\psi(y)\rangle .
```
在 $`i,j\le 8`$ 的方表中，总次数 15 及以下的积分已给出除 $`(8,8)`$ 外的全部连通项。补上 $`C_{8,8,q}`$，即可恢复 $`M_{8,8}(q)`$，并且
```math
 p_{16}=\sum_q \frac q4 C_{8,8,q}.
```
该式逐词成立，理由见[左右本征方程](SEVENTEEN.md)。这个次数在深度 8 只有一种左右分拆，不能把同一层表求导两次当成两种独立求法。

| 盒 | 轨道 | 带位置多重集 | 有向词 | 非零电能层 | $`\lfloor10^{24}p_{16}\rfloor`$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| [A](sixteen/A16.energy) | 962078 | 258859458 | 205562 | 126 | -4059434577033119009 |
| [B](sixteen/B16.energy) | 716842 | 913231584 | 79051 | 112 | -5817938282400277818 |

[短盒](sixteen/A16.txt)、[立方盒](sixteen/B16.txt)按 $`8,8,q`$ 和有理系数排列。[绕行修正](sixteen/changes16.txt)在每行前增加类别 $`k=1,2`$。按[奇偶投影](PREFIX.md)计数，A 的 $`k=0,1,2`$ 三类嵌入数是 $`250702308,8084880,72270`$，B 只有第一类。在 B 中单一非零投影与偶次数矛盾，两个非零投影至少需要 18 个面。A 的一条接缝从无扭转结果中减去第一类绕行权重及两倍第二类绕行权重。两条接缝只减去两倍第一类绕行权重。这里绕行类的编号从 1 起算。

下表按 $`10^{24}`$ 放大后向下取整。右栏是总压力差的十六阶系数，随接缝翻转变号。

| 磁接缝数 | 短盒负真空能 | 短盒负真空能的 3/2 倍减立方盒负真空能 |
| ---: | ---: | ---: |
| 0 | -4059434577033119009 | -271213583149400696 |
| 1 | -2661580324461311522 | 1825567795708310535 |
| 2 | 337751271327737976 | 6324565189391884782 |

## 2　怎样从逐词积分核算整盒

两盒有 70381 个词相同，按各自的几何重数计入。实际要收缩 214232 个词。[初始几何](layout16.txt)对应两组输入流，`short` 以编号模 512 分片，`extra` 收录立方盒多出的 8670 个词，以编号模 48 分片。编号在两组内分别从零开始。

1. [第一种求和](assemble8.py)按分片读取深度 8 的输出，用共用位置表与两个权重表分别累加，FLINT 保留有理数。[接缝修正](extra8.py)另行处理。
2. [第二种求和](pack16.py)通过带号链路的原始串匹配几何重数，跳过共用位置表。[GMP 程序](regroup16.cpp)逐词算电能导数，将分层系数再按输入流、编号模 16、权重类别和 $`q`$ 累加。`A,B,1,2` 四类权重依次是两盒全部嵌入数和 A 的两个绕行类。`extra` 只有 B 权重。
3. [标准库验证器](check16.py)把[逐词压力](sixteen/short-pressure16.xz)及[补充词压力](sixteen/extra-pressure16.xz)乘以各自权重后求和，逐块比较[分层和](sixteen/blocks16.xz)对电能的导数。最后合并各块，逐字节比较两盒和两个绕行类的表。[分片清单](sixteen/parts16.txt)依次记录输入流、分片号、词数、热核非零项数、输入摘要、热核摘要和压力摘要，均用 SHA-256。
4. [抽样重算](samples16.py)在 11 个主词和 7 个补充词上分别用括号基、坐标单项式收缩，深度 8 与 9 的 $`(8,8)`$ 项按字节相同。深度 9 还给出 $`(7,9)`$，两种分拆的电能导数均须等于直接压力。样本和 6 个格式反例见[检查记录](samples16.txt)。样本检查覆盖这 18 个词。

这次合并的逐词压力取自热核导数。另一路直接压力递推已完成补充组，主组仍在运行。两种方法共享积分内核，但压力递推不读取分层内积。

## 3　从连通表到试探空间

令 $`N_{ij}=\langle\psi_i,\psi_j\rangle`$，$`H_{ij}=\langle\psi_i,h\psi_j\rangle`$，$`W_{ij}=\langle\psi_i,W\psi_j\rangle`$。[主程序](moments8.py)用指数级数的递推恢复分层矩阵，再利用左右本征方程
```math
 \begin{aligned}
 H(x,y)&=xy\frac{p(x)/x-p(y)/y}{x-y}N(x,y),\\ W(x,y)&=\frac{p(x)-p(y)}{x-y}N(x,y).
 \end{aligned}
```
其中 $`p(t)=\sum_{n\ge2}p_nt^n`$。两式来自 $`H-yW=-p(y)N`$ 及交换 $`x,y`$ 的同一等式。差商在形式幂级数中逐项计算，$`W_{8,8}`$ 用到 $`p_{17}`$。

[另一程序](rebuild_wave.py)按 $`C^m/m!`$ 的有限卷积恢复 $`M`$。先求 $`H_{ij}=\sum_q qM_{ij}(q)/4`$，再用
```math
 W_{ij}=H_{i,j+1}+\sum_{\ell=2}^{j+1}p_\ell N_{i,j+1-\ell}
```
和对称性，末元利用[十七阶](seventeen/)的 $`(8,9)`$。两套程序共用同一组连通积分。除比较 $`p,N,H,W`$ 外还比较所有分层矩阵，核验半正定性、总秩及[短盒末列投影](../trace60/COLUMN.md)。这些是有限矩阵的精确计算。对实际能量或任意体积的结论还需算子估计与空间递推。

## 4　复算层次

在本目录执行。Python 3.11 以上可复核精简表。`--geometry` 检查几何、投影、连通性和权重，`--samples` 需要 C++17 与 GMP。`--upstream` 检验之前的连通表和磁权重，另需 FLINT。精简表省去了全部逐词分层输出，单独检查它无法从头验证每个 Haar 收缩。

```sh
python3 -BOS replay16.py
python3 -BOS replay16.py --geometry --samples
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay16.py --upstream
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO rebuild_wave.py 8
```

从输入词开始重算用一个新的工作目录。每次 `--solve` 只启动一个工作进程，`--limit 1` 可先做一个新分片。再次运行会检查已完成分片的摘要并跳过它们。`--heat` 只需前两组，`--raw` 要求四组全部完成。压力模式耗时较长。若 GMP 不在常规路径中，通过 `CPPFLAGS` 和 `LDFLAGS` 指定。

```sh
work=$(mktemp -d)
python3 -BOS replay16.py --prepare "$work"
for part in heat_b heat3 press_b press3
do
  python3 -BOS replay16.py --solve "$work" --part "$part"
done
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay16.py --samples --raw "$work"
```
