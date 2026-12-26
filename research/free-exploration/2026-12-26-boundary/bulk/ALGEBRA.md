# 同一张词表的两种有理数算法

[全格结果](README.md) · [最高自旋](harmonics.py) · [逐次递推](wave.py) · [半阶复核](halves.py) · [几何核验](geometry_check.py)

在固定的一组有向面词上，记 $`V=\sum_i t_i W_i`$，$`H=h-V`$，$`p=-E_0`$。归一 Haar 记作 $`1`$，取中间归一 $`\langle1,\psi\rangle=1`$。多重指标下标表示普通幂级数系数，**不乘阶乘**。本节算的是未除以面数的每个单项式系数。所有有理分母来自正的自由电能和球面矩。

## 1. 从真空出发逐次乘面词

有 $`h\psi=(V-p)\psi`$。给定目标 $`I`$，按总次数递增遍历 $`0\lt J\le I`$，其中不等号按分量且排除零，

```math
b_J=\sum_{i:J_i\gt0}W_i\psi_{J-e_i},\quad
p_J=\langle1,b_J\rangle,\quad
\psi_J=h_\perp^{-1}
\left(b_J-p_J1-\sum_{0\lt D\lt J}p_D\psi_{J-D}\right).
```

这里 $`D\lt J`$ 表示 $`D\le J,D\ne J`$。最后一步只取 $`p_I`$。[程序](wave.py)用[半迹最高自旋投影](../../2026-12-26-gap/trace_algebra.py)储存 $`\psi_J`$；链路重数 $`l`$ 表示球谐次数 $`l=2j`$，电能 $`l(l+2)/4`$。若某条链路的次数超过剩下 $`I-J`$ 中该边的总出现次数，则不可能再降至零。减去压力项也不会提供降阶的机会，因它只使用标量并消耗面次数。因此可直接删去。这是达到给定阶的精确过滤。

### 一次乘法的局部公式

一张基本方格对每条边至多一次。[局部乘法](harmonics.py)只需考虑一条旧边上将最高次 $`l`$ 乘以一个坐标 $`X_i`$。若 $`F_l`$ 为四维齐次多项式，$`H_l`$ 为其最高球谐部分，则

```math
H_l=F_l-\frac{|X|^2}{4l}\Delta F_l\pmod{|X|^4},
\qquad
X_i H_l=H_{l+1}' + \frac{|X|^2}{2(l+1)}\partial_i H_l .
```

第一式限 $`l\gt0`$，两式由取欧氏 Laplace 及齐次性得到。第二式低次项的输入只需算 $`\partial_i H_l`$ 模 $`|X|^2`$，因为它本身调和。于是升阶直接合并标签，降阶在总因子 $`1/(2(l+1))`$ 内有两类收缩。

* 新槽和任一旧槽收缩，系数 1。
* 两旧槽收缩，留下新槽的坐标，系数 $`-1/l`$。这来自对第一式的 $`|X|^2`$ 求导，且 $`\Delta F_l`$ 中无序对出现两次。

半迹的收缩系数可用四元数基 $`q_i=1,\mathbf i,\mathbf j,\mathbf k`$ 直接相乘。不同半迹合并，系数为 1；同一半迹上若同向则反转一个子词、系数 $`-2`$，若反向则分裂、系数 4。后两者分别用 $`\sum_i q_i X q_i=-2\bar X`$ 和 $`\sum_i q_iX\bar q_i=4\operatorname{Re}X`$。不同半迹取两次实部分量，按点积即可。

新腿在所属边处理前保留不同标签。若收缩产生回退消去，且已使某边低于所需次数，该最高次投影必为零。尚未处理的边上此时只能消去两条旧腿，旧的最高次投影已为零。不同边的投影交换。实现时按总长度检查，因为没有任何一条边会额外增加次数。

**一次不通过的检查。** 初测直接比较两个迹字典，有 50 列不同。不同的迹组合可能表示同一函数，不能据字典不等决定舍去哪一组。保留逐列差，用原有完整 Casimir 展开恢复一边，另一边按同自旋配对取普通 Haar 内积。最高次是正交投影，故所得就是差的平方范数。[三组共 297 列](harmonics.txt)全部为零范数，差字典数量也照实打印。

## 2. 半阶变分恒等式

[另一实现](halves.py)从原始词自行消去回退，使用普通实多项式，不用最高次投影、剩余次数过滤或上述乘法程序。令 $`|I|=2\ell`$，$`\Phi=\sum_{|A|\lt\ell}\psi_A t^A`$。自伴性和本征方程给形式恒等式

```math
\langle\Phi,(H+p)\Phi\rangle=
\langle\Phi-\psi,(H+p)(\Phi-\psi)\rangle .
```

右边在 $`I`$ 处只有两项恰为 $`\ell`$ 阶的波函数与 $`h`$ 配对。左边只有 $`p`$ 乘范数的项。故

```math
p_I=\sum_{\substack{A+B=I\\|A|=|B|=\ell}}\langle\psi_A,h\psi_B\rangle
-\sum_{\substack{A+B+D=I,\ 0\lt D\lt I\\|A|,|B|\lt\ell}}
 p_D\langle\psi_A,\psi_B\rangle .
```

$`A`$ 或 $`B`$ 单独为零的交叉项由归一化消失。程序中的 `source` 未减 $`p_B1`$，与 $`\psi_A`$ 配对自动去除。所有压力前缀必须满足每边偶次，在本次支撑上也只能为偶阶，见[穿越奇面](README.md)。

对普通半迹乘积 $`m`$，记 $`D=\sum_e l_e(l_e+2)`$，$`C_{ij}`$ 表示同边两槽的欧氏收缩。动能给

```math
hm=(D/4)m-\tfrac12\sum_{i\lt j} C_{ij}m,\qquad
R(m)=\frac4D(m-\langle m\rangle)+\frac2D\sum_{i\lt j}R(C_{ij}m).
```

其中 $`R=h_\perp^{-1}(1-|1\rangle\langle1|)`$，常数项直接返回零。求 Haar 平均时，在一条重数 $`l`$ 非零的边上选固定一槽，奇数即零，偶数则与每个其他槽各收缩一次再除以 $`l+2`$。该四维球面矩公式由标准高斯的 Wick 展开除以半径矩得到。这两套程序共享数学归一和半迹收缩恒等式，因此另用[真实时间区间积分](FRONT.md)检查最远的距离列。

## 3. 复现

在本目录执行，输出目录需为空或不存在。使用 Python 3 标准库。

```sh
out="$(mktemp -d)"
python3 -BOS series.py "$out"
python3 -BOS halves.py "$out/words.csv"
python3 -BOS geometry_check.py
python3 -BOS harmonics.py
python3 -BOS front.py
for f in shapes words energy axis; do cmp "$out/$f.csv" "$f.csv"; done
```

[主程序输出](series.txt)给各族的有符号和与各距离结果，[半阶复核](halves.txt)读取整张定稿词表逐项核对。可用 `--verbose` 打印全部分数。初次试读仍在写入的文件只读到了 287 行，不能当作全量核验，故完整计算在成表后重跑。
