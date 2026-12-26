# 有限环面的三取向响应矩阵

[定理](README.md) · [正核的构造](../neutral/REFLECTION.md) · [零频公式](../neutral/KUBO.md) · [矩阵例子](axis.txt)

## 1. 先做不均匀静态源

对每张面指定非负耦合 $`s_{i,x}`$，能量为 $`G(s)=\sum_e C_e-\sum_{i,x}s_{i,x}W_{i,x}`$。记 $`\mathcal E_L(s)=-\min\operatorname{spec}G(s)`$。令 $`e_i`$ 为第 $`i`$ 轴单位向量。对任意 $`L\ge6`$，含奇数周期，成立

```math
\mathcal E_L(s)\le
\frac18\sum_{x}\sum_{\epsilon\in\{0,1\}^3}
p_L\!\left(s_{1,x+\epsilon_1 e_1},s_{2,x+\epsilon_2 e_2},
           s_{3,x+\epsilon_3 e_3}\right).
\tag{1}
```

常耦合时两侧相等。

在有限开时间 $`T`$ 上用 Haar 初末常数，考察 $`Z_T(s)=\langle 1,e^{-TG(s)}1\rangle`$。固定一条空间轴，记 $`D_j`$ 为第 $`j`$ 个顶点层内磁权的乘法算符，$`K_j`$ 为从该层到下一层的穿界磁权核，已对法向自由路径取平均。层变量是所有切向路径，底测度为各自的自由 Haar 平稳 Brownian 律。于是

```math
Z_T(s)=\operatorname{Tr}(D_0K_0\cdots D_{L-1}K_{L-1}).
```

每个 $`K_j`$ 对称、半正定且 Hilbert–Schmidt。沿用[正核证明](../neutral/REFLECTION.md)时允许每个切向位置有不同的非负系数。具体地，穿界半迹在固定法向路径后是两边四元数与正交表示之间的双线性型。按时间排序展开指数，各项系数非负。初始法向 Haar 平均给直积表示的不变投影；各时间间隔上的独立热增量给相应后缀腿的总 Casimir 的负指数。后缀集合嵌套，各总 Casimir 和整体不变投影对易，故得到正的矩阵核。势有界使展开可积分。这个证明不要求各层采用相同的核。

将每个穿界核两侧分开，用 Schatten Hölder 不等式于 $`2L`$ 个因子，得到

```math
Z_T(s)\le \prod_{j=0}^{L-1}
 \left[ Z_T(D_j,K_j)\,Z_T(D_{j+1},K_j)\right]^{1/(2L)} .
\tag{2}
```

右侧 $`Z_T(D,K)`$ 表示将指定的层内数据及穿界数据沿该轴重复 $`L`$ 次。因子依次为 $`D_j^{1/2}K_j^{1/2}`$ 与 $`K_j^{1/2}D_{j+1}^{1/2}`$，其 $`2L`$ 次 Schatten 范数幂恰为均匀重复后的迹。$`K_j^{1/2}`$ 在第四 Schatten 类，$`D_j`$ 有界，故各式良定义。只重复 $`D_j,K_j`$ 而漏掉另一侧一般会错，见[三步反例](CHECKS.md)。

沿三轴依次应用 (2)。对第 $`i`$ 轴的选择为某个 $`x_i`$ 与 $`\epsilon_i\in\{0,1\}`$。法向为 $`i`$ 的面属于层内项，取坐标 $`x_i+\epsilon_i`$。另两种面属于穿界项，取坐标 $`x_i`$。这些替换只作用在一个坐标上，可相继进行。取对数、除以 $`T`$、令 $`T\to\infty`$。正真空与常数有非零重叠，三轮后的能量是 $`N p_L`$，其中 $`N=L^3`$，故得 (1)。

## 2. 把真实静态能量用于路径信号

取有限支撑的分段常数时间源 $`h(t)`$，基点为均匀 $`r`$，要求 $`r+h\ge0`$。在定常真空上，把各时间段的传播按算子范数放大，两端是真空单位向量。于是

```math
\log\mathbb E_{L,r}
  \exp\left(\int \sum_{i,x} h_{i,x}(t) W_{i,x}(t)\,dt\right)
\le \int\left[\mathcal E_L(r+h(t))-\mathcal E_L(r)\right]dt.
\tag{3}
```

对右侧逐段用 (1)，取小的共同倍数 $`z h`$，在 $`z=0`$ 处从正负两侧展开。有限格真空简单且隔离，有界扰动给二阶微分。用 $`a_{x,\epsilon}(t)=(h_{i,x+\epsilon_i e_i}(t))_{i=1}^3`$，得

```math
\operatorname{Var}F(h)
\le\frac18\int\sum_{x,\epsilon}a_{x,\epsilon}^t H_L a_{x,\epsilon}\,dt
\le\|H_L\|\int\sum_{i,x}|h_{i,x}|^2\,dt .
\tag{4}
```

在第一步对称相加正负源即可消去一次项。第二步中，每个取向由各自的平移保持系数平方和。平方可积时间权由稠密性得到。

取实单位向量 $`u`$ 及 $`h_{i,x}(t)=u_i\mathbf1_{[0,T]}(t)/\sqrt{NT}`$。用有限格正谱表示，$`T\to\infty`$ 时方差趋于

```math
\frac2N\left\langle W_u^\circ\Omega,
                (G-E_0)^{-1}W_u^\circ\Omega\right\rangle
=u^t H_L u,
\qquad W_u=\sum_{x,i}u_i W_{i,x}.
```

上标圆圈为去真空均值。逆仅在真空正交补取值。由此 (4) 的最优常数恰为 $`\|H_L\|`$。立方对称给特征值 $`\chi+2b=P_L''(r)`$ 与二重 $`\chi-b`$。这就证明[定理 (1)](README.md)。

## 3. 立方体磁能的标量版本

令 $`Q_x=\frac12\sum_i(W_{i,x}+W_{i,x+e_i})`$，在所有空间和时间上只对 $`Q_x`$ 线性组合。这一类的最优方差常数恰为 $`3P_L''(r)`$。

固定时间测试及另外两轴上的相同复系数。从第 $`j`$ 层到第 $`j+1`$ 层的带标记核记为 $`B`$。每个立方体在交换这两层的反射下保持原六面总和，故核复对称。对中心化标记，沿分层轴相距 $`l=1,\ldots,L-1`$ 的协方差为

```math
\operatorname{Tr}(B^* T_0^{l-1} B T_0^{L-l-1})/
\operatorname{Tr} T_0^L\ge0 ,
```

其中 $`T_0=D^{1/2} K D^{1/2}\succeq0`$。即使两立方体共用边界平面，两个插入也按核乘积配对。先在有限开时间使用，再送远时间边界。沿每一轴把动量换成零只会增大方差。空间平移对称使不同动量正交，正的真空谱表示给出时间频率也在零处最大。最后 $`\sum_x Q_x=\sum_{x,i}W_{i,x}`$，按顶点归一即得 $`3P_L''`$。这条论证没有对旋转取向间的交叉协方差取符号。
