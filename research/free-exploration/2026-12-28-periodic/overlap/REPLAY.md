# 有限证书怎样产生与核对

[主结果](README.md) · [参数](entries.json) · [矩阵输入](gram.csv) · [主不等式余量](bridge.txt) · [独立核验](alternate.txt) · [失败对照](controls.txt)

## 命令

本目录下执行。无需网络取回研究数据。Python 3.10 以上，完整重建还需 C++17、GMP 的 C 和 C++ 开发库及 python-flint 0.9.0。可通过环境变量 `CXX`、`CPPFLAGS`、`LDFLAGS` 指定非默认位置。

```sh
python3 -BOS replay.py
python3 -BOS replay.py --star
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --alternate
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --full --sanitize
```

- 无参数时，[入口](replay.py)在临时目录重新生成输入，解压[逐词系数](coefficients.txt.gz)，重新合并并与 [gram.csv](gram.csv) 比较。重新检查小环面几何、主证书、失败对照和全部 13 条四向路径的整数界。
- `--star` 另从头建六边矩阵并核验两个 154 阶 Bareiss 消元。[本机输出](star.txt)中两行行列式位数不同。用同样的 154 个轨道，分别逐球消去和用全星 Laplace 分部积分，低矩阵和两种高阶 Schur 余项完全相等。
- `--alternate` 启用[第二套验证](alternate.py)。从逐词系数直接计算形式指数，以总次数沿反对角线解两个波函数方程，恢复磁矩阵。对残差保留电算子像和普通波函数两组向量，重新求二次型。每个多项式映到有理子区间后，以普通幂系数逐项下界，区间不够窄就对半分。指数、对数用 320 位 Arb，热迹尾部放弃高占据的全部 Gauss 约束。另调用四向路径的 416 位 Arb 检验，覆盖到无穷段的入口。
- `--full` 包含以上两项，并从头生成[两个 C++ 程序](build.py)，先逐词比较双输出才读存档判等。`--sanitize` 在完整重建中对各阶首、中、末项及所有奇数阶词开启地址及未定义行为检查。若只想保留中间文件，用 `python3 -BOS build.py /path/to/new-folder --sanitize` 在空目录构建。两程序各单线程，默认顺序运行。

## 输入追溯

1. [几何](inputs.py)从已有的[无限格形状](../../2026-12-26-boundary/bulk/shapes.csv)、[迹词](../../2026-12-26-boundary/bulk/words.csv)、[周期增删权](../periods/weights.csv.gz)和[周期词](../periods/pressure.in.gz)提取双盒权重。无限格到周期格的权重只依赖共边连通性及每边奇偶。[重叠证明](GRAM.md)说明为何可以复用。
2. 逐词文件按行保留从零开始的编号、总负能量的多重系数和 $`[z^j]C_I`$，$`1\le j\le\lfloor|I|/2\rfloor`$。用空格分开，每个分数是精确值。其余次数由左右对称确定。最初 1218 行偶数和奇数阶混合词计算至十二阶，两套输出逐字节相同。两次进程的用时为 64.30 与 67.19 秒，峰值常驻内存约 56 和 121 MiB。再算第十三阶的 19 行，经核对拼入存档。
3. 这个证书的重叠表止于十三阶。[汇总脚本](assemble.py)将 2 到 13 阶的压力系数与旧表逐项比较。14 阶的压力系数作为**显式外部计算输入**从[无限格十四阶](../../2026-12-26-boundary/bulk/fourteen/energy.csv)和[周期修正的 excess_L 列](../periods/pressure.csv)读入。其余系数不依赖旧能量。要重建上游几何与压力，请按[无限格](../../2026-12-26-boundary/bulk/FOURTEEN.md)和[短周期](../periods/README.md)的复算命令执行。本目录的 `--full` 不自动运行上游重建。
4. 对 [gram.csv](gram.csv)，每行给定左右次数 $`i\le j`$，其后三列为对数重叠、重叠与总负能量在总次 $`i+j`$ 的系数。零阶能量为零，重叠为一。[主程序](forms.py)先验前六个非常数向量的 Gram 矩阵正定及去掉 $`\psi_1`$ 后 $`h-3`$ 的严格正定。对主证明，仍使用解析的完整电谱下界。
5. [参数表](entries.json)依次为最大耦合、时间、三周期总压力十四阶附加量、四周期第七阶波函数乘子、单通量能量界、其余能量界、能量差额。每个都是待验的有理参数。主计算可按 [bridge.py](bridge.py) 中 `check` 的逐项条件修改或拒绝任一候选，最后还要检查 $`S\lt0.0039`$。向上的指数舍入沿用[整数级数界](../ratios/README.md)。

## 负例

[对照程序](controls.py)固定其余参数。时间从 51 到 64 逐个试，主证书仅在 54 至 61 通过。时间过短时不能压低热激发，时间过长则放大两盒压力差。其他失败包括把耦合从 0.350 改为 0.351，把附加量降至 12.45，把第七阶乘子换为 0 或 1，或将任一热隙、压力差要求收得更紧。[原始输出](controls.txt)标出先失效的不等式。失败说明这条参数列不能沿用。
