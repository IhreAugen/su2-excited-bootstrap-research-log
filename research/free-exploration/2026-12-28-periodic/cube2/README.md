# 用最短周期盒控制任意体积的真空能

[总览](../../../2026-12-28-periodic.md) · [符号与空间周期比较](SIGNED.md) · [孤立环下界](CYCLES.md) · [顶点极分解](POLAR.md) · [反射与漂移](OPPOSITE.md) · [跨界关联](ANGLE.md) · [复算记录](verification.txt)

记 $`X`$ 为三个周期均至少为 2 的三维格，正向链路各有一个独立的 SU(2) 变量。用归一 Haar 测度、$`h=-\sum_e\Delta_{S^3,e}/4`$、$`W_p=\operatorname{Tr}(U_p)/2`$、$`W=\sum_p W_p`$，每面真空压力是
```math
P_X(r)=-\inf\operatorname{spec}(h-rW)/N_X,\qquad N_X=3|X|.
```
这里 $`|X|`$ 是顶点数。对均匀 $`r=1`$，有
```math
\boxed{0.082047272023687\le P_X(1)\le0.0836548.}
\tag{1}
```
两端也适用于固定格距的热力学极限。下界由[单面试探态中的孤立环](CYCLES.md)在任意大偶立方格上得到。上界来自 $`C=(2,2,2)`$。[三轴比较](SIGNED.md)给出从 $`C`$ 到 $`X`$ 再到任意更大偶立方格的压力单调性，还允许上界中的逐面实耦合任取 $`|s_p|\le1`$。更一般地，对表中任一 $`\lambda`$ 和任意动能型域内的单位向量 $`v`$，
```math
\lambda\sum_p|\langle v,W_p v\rangle|
\le\langle v,hv\rangle+N_X b(\lambda).
\tag{2}
```
这使小盒的真空能直接成为大盒所有态的算子界。下表只摘录[十六组有理数](pressure.txt)。第三列是 $`P_C`$ 的下界，换成更大体积时不能沿用。

| $`\lambda`$ | 上界 $`b`$ | 仅限 $`C`$ 的下界 |
| ---: | ---: | ---: |
| 0.85 | 0.0602922 | 0.0602866 |
| 0.95 | 0.0753975 | 0.0753619 |
| 1 | 0.0836548 | 0.0835431 |
| 1.035 | 0.0901013 | 0.0895275 |
| 1.04 | 0.0912488 | 0.0903997 |
| 1.10 | 0.1169576 | 0.101208 |
| 1.20 | 0.1647959 | 0.1206325 |

旧的[六腿星上界](../../2026-12-26-boundary/pressure/README.md)在 1 给 0.12444。新的 (1) 和 (2) 与反射给出的漂移符号合用，得[跨斜切面加性读数的相关系数上界](ANGLE.md) 0.62269493。压力界本身尚不能控制第一物理激发。

## 一　去掉真空与一个方格方向

以下固定均匀 $`C`$。有限格上热核改善正性，唯一归一化正真空在规范群、三种闭切面中心变换及平移与立方群生成的 384 个空间对称下不变。只需在该不变空间中证明 $`A=h-\lambda W+24b\succeq0`$。常函数记为 $`1`$，设
```math
\phi=W1,\quad h\phi=3\phi,\quad \|\phi\|^2=6 .
```
每张面经过四条独立边，半迹的平方均值为 $`1/4`$。24 张面的边集互异，每个对应标号上只有一个顶点单态张量。它们相互正交且由空间群传递地置换，故在不变空间中只贡献 $`\phi`$ 这一个方向。令 $`Q`$ 为不变空间中去掉 $`1,\phi`$ 的正交投影。它与 $`h`$ 对易。其像包含于零通量物理空间去掉常数和全部 24 个方格标号后的子空间 $`\mathcal R`$。其他 $`4h=12`$ 的标号仍在比较中。

[极分解证明](POLAR.md)在 $`\mathcal R`$ 上给出
```math
h-\lambda W+24a\ \succeq\ g(h-11)_+ .
\tag{3}
```
参数 $`a,g`$ 为 [bounds.csv](bounds.csv) 的 `floor,gain`。这个估计先用独立的 1.5 星界消去高到高跃迁，再在低标号行保留同一顶点不同角点的投影。由 $`b\gt a,\ g\ge0`$，$`QAQ`$ 在 $`Q`$ 的像上有严格正支撑 $`S=24(b-a)+g(h-11)_+`$。

任选不变的 $`u\perp1`$，令 $`w=\langle\phi,u\rangle\ne0`$。每个待检向量唯一写成 $`c1+du+z`$，$`Qz=z`$。由于 $`\langle1,Az\rangle=0`$，固定 $`d`$ 后，可分别对 $`c,z`$ 完全平方。用 $`S`$ 代替最后一项中的 $`QAQ`$，二次型下界为 $`|d|^2`$ 乘
```math
\langle u,Au\rangle-\frac{\lambda^2|w|^2}{24b}
-\langle QAu,S^{-1}QAu\rangle .
\tag{4}
```
[有理证书](pressure.py)逐行验证 (4) 严格为正。另取一个试探向量 $`v`$，直接验证 $`24(b-L)\|v\|^2-\langle v,Av\rangle\gt0`$，得 $`P_C(\lambda)\gt L`$。

## 二　为什么七列就能精确计算余项

在零点取 Haar 常数分量固定为一的基态芽 $`\psi(t)=\sum_{i\ge0}t^i\psi_i`$，总负真空能写作 $`B(t)=24P_C(t)=\sum_j p_jt^j`$。有 $`\psi_0=1,\ \psi_i\perp1`$ 对 $`i\ge1`$，$`p_0=p_1=0`$，且
```math
h\psi_i=W\psi_{i-1}-\sum_{j=2}^i p_j\psi_{i-j},
\qquad p_{i+1}=\langle\phi,\psi_i\rangle.
```
有限格自由基态简单孤立且势有界，故在零附近可微到任意阶。下文只用这些恒等式生成有限试探空间，不要求级数在被测耦合处收敛。

令 $`C(x,y,z)=\langle\psi(x),z^{4h}\psi(y)\rangle`$，系数记为 $`C_{ijq}`$。所有恒等式按实形式幂级数理解。分别将两个本征方程与另一侧配对，解出
```math
\begin{aligned}
\langle\psi(x),W\psi(y)\rangle/C(x,y,1)&=\frac{B(x)-B(y)}{x-y},\\ \left.\frac14\partial_z\log C(x,y,z)\right|_{z=1}
&=\frac{yB(x)-xB(y)}{x-y}
=\sum_{i,j\ge1}p_{i+j}x^iy^j .
\end{aligned}
```
因此对数重叠两侧次数各到 7 给出所有到 14 的 $`p_j`$，以及普通和动能 Gram 矩阵。磁项最末元还需 $`p_{15}`$。[全反号变换](SIGNED.md)保证 $`B`$ 为偶函数，所以它与 $`W_{77}`$ 同为零。各 $`C_{ijq}`$ 由对数逐次取指数，验证每层半正定和全部上述关系。

表中 $`v=\sum_{i=0}^7 v_i\psi_i,\ v_0=1`$，$`u=\sum_{i=1}^6 u_i\psi_i,\ u_1=1`$。置 $`u_0=u_7=0`$。正能层 $`q`$ 上投影后的 Gram 与 $`QAu`$ 的系数为
```math
\begin{aligned}
D_{ijq}&=C_{ijq}-\mathbf1_{\{q=12\}}p_{i+1}p_{j+1}/6,\\ t_{iq}&=\frac q4(u_i-\lambda u_{i-1})+24b u_i
-\lambda\sum_{j=i+1}^{6}p_{j+1-i}u_j,\qquad 1\le i\le7 .
\end{aligned}
```
这是把递推用于 $`W\psi_j`$ 后逐层投影的结果。由于 $`\psi_1=\phi/3`$，第一行和第一列投影后全零。式 (4) 的末项等于
```math
\sum_{q\gt0}\frac{\sum_{i,j=2}^7 t_{iq}D_{ijq}t_{jq}}
{24(b-a)+g(q/4-11)_+}.
```
在 $`\lambda=1`$，前两项的差、末项、最后的净余量分别向下取整到 $`10^{-12}`$ 得 $`0.005927447351,\ 0.005914622431,\ 0.000012824920`$。判号使用未取整的分数。

## 三　怎样复核整数图和有理数表

1. [graph.cpp](graph.cpp) 枚举 $`4h\le44`$ 的零通量标号及所有一步邻居。先遍历 24 条边的奇偶掩码，施加顶点与通量约束，再添成对的基本表示次数并检验顶点单态。[独立计数](count.cpp)用简单回路生成二进制流。低区共有 365,062 个标号、2,776,240 个物理维数、1,717 个轨道。去掉上文两个轨道后，余下 1,715 行。高区按 (3) 的证明整体处理。
2. [validate.py](validate.py) 复核 90,083 个轨道邻接项和 40,791 个保留角点的跃迁，后者涉及 65,285 个角。用最高权多项式检查局部映射。[第一路](support22.py)按二阶矩阵特征值计算每行，[第二路](crosscheck.py)改用非正交基下的行列式核验。$`\lambda=1`$ 时第一路最小行余量至少为 $`99020349/10^{12}`$。
3. 在每面附独立变量。共边断开的方格族有分离的真空方程，故对数重叠只有共边连通词。中心变号使每条边总次数为偶。[shapes.cpp](shapes.cpp) 枚举允许的面奇偶集合并补成对的面，[coverage.cpp](coverage.cpp) 从全部面掩码重新计数。[生成入口](rebuild.py)用显式双射检查 11,349 个连通轨道与 9,698 个带符号的输入词之间的归并。[几何记录](geometry.txt)列出各阶覆盖数。
4. [顶点字典程序](../eighth/PACKED.md)对每个词解有限的多变量递推，计算分层对数重叠。[原表](waves.xz)含 12,033 个左右次数组合、469,719 个非零项。[汇总](moments.py)逐词核验对数导数，与[另一盒](../tiers/README.md)共用的 3,057 个词逐项相同。按嵌入数求和后，[404 项](moments.txt)产生 [96 个电能层](thermal.txt)。上述两路压力程序共用原始词表，后一路独立重建普通幂级数和余项。

从本目录执行。基础检查用 Python 3.11 以上，额外几何检查用 C++17，完整词表还需 GMP 和 gmpxx。`--design` 用 NumPy、SciPy 重新寻找整数权重和试探向量，最后仍作精确检验。

```sh
python3 -BOS replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --alternate --geometry --upstream
python3 -BO replay.py --design
python3 -BOS replay.py --sample
python3 -BOS replay.py --full bracket
python3 -BOS replay.py --full polynomial
```

`--supplied PATH` 可逐字节核对外部未压缩原表。`--sanitize` 另在几何和四个样本程序启用地址及未定义行为检查。实际执行的范围、独立性与失败修复见[复核记录](verification.txt)。
