# 给定切向历史后的整层翻转

[结论](README.md) · [平均磁能](AVERAGE.md) · [通量排序](../flux/README.md)

## 法向边恰好分层

取三维周期格，边长 $`L`$ 至少为 6。用 $`x`$ 表示选定的方向，以 $`j`$ 区分从 $`j`$ 到 $`j+1`$ 的法向边，层内以 $`i`$ 标记横向位置。每层有 $`n=L^2`$ 条法向边，记作 $`X_{ji}`$。翻转第 $`j`$ 层所有法向边的中心对合记作 $`Z_j`$。任意两次不同的这种翻转之积是两层之间全体顶点同时作中心规范变换。所以在无外荷物理空间上，所有 $`Z_j`$ 都等于同一个对合 $`Z_x`$。

取长度 $`T`$ 的虚时间段。给定所有切向边的完整路径，每张含法向的基本面只用到一层中两条相邻且不同的法向边。记该层全部此类半迹之和为

```math
V_j(t)=\sum_{\langle i,k\rangle}
 X_{ji}(t)\cdot O_{ik}(t) X_{jk}(t),\qquad
|V_j|\le 2n .
```

$`O_{ik}`$ 是由两条切向边给出的正交变换。每个横向无向邻接只计一次。给定两端点后，自由球面路径测度与权重 $`\exp(r\int\sum_j V_j)`$ 都按层分解，纯切向面只进入外部因子。没有在原真空下假定独立。

## 一层的两个核

省去 $`j`$，令 $`Z(u,v)`$ 为从 $`u`$ 到 $`v`$ 的非归一化 Feynman–Kac 密度，末端以乘积 Haar 作参考。$`V(t)`$ 使用固定切向历史。令 $`\mathbb E_{u,v}`$ 为相应的归一化加权桥。对任意绝对连续的实角度 $`\theta`$，若 $`\theta(0)=0,\theta(T)=\pi,\dot\theta\in L^2`$，则

```math
\log\frac{Z(u,v)}{Z(u,-v)}
\le n\int_0^T\dot\theta^2\,dt+
r\int_0^T\sin^2\theta(t)\,\mathbb E_{u,v} V(t)\,dt .
\tag{1}
```

注意右侧的桥总是用分子的终点，交换两个终点代表时也一样。

**证明。** 在单位四元数球面上，以三个虚单位 $`e_\alpha`$ 写自由运动的 Stratonovich 方程

```math
dX_i=\sum_{\alpha=1}^3 e_\alpha X_i\circ dW_{i\alpha},
\qquad d[W_{i\alpha},W_{k\beta}]_t
=\tfrac12\delta_{ik}\delta_{\alpha\beta}\,dt .
```

三个不变向量场的平方和是单位球面的 Laplace 算子，故生成元为 $`\Delta/4`$。独立选择 $`N_i=\pm e_1`$，等概率。先固定这些符号，令 $`g_i(t)=\exp(\theta(t)N_i)`$，把路径变成 $`Y_i=g_iX_i`$。新噪声为 $`\operatorname{Ad}_{g_i}dW_i+\dot\theta N_i\,dt`$。旋转是确定的且固定 $`N_i`$，故去掉这一漂移的密度在原路径上为

```math
D=\exp\left\{-2\sum_i\int_0^T\dot\theta N_i\cdot dW_i
-n\int_0^T\dot\theta^2\,dt\right\}.
```

也可先取阶梯速度，在独立高斯增量上配方，再按 $`L^2`$ 收敛。由于 $`Y(0)=u,Y(T)=-X(T)`$，先以任意有界测试函数对终点积分再分解，得到几乎处处

```math
\frac{Z(u,-v)}{Z(u,v)}
=\mathbb E_{u,v}\!\left[D
  \exp\left(r\int_0^T[V(Y,t)-V(X,t)]\,dt\right)\right].
```

这一步以自由过程定义随机积分，未假定桥上的噪声仍为 Brownian。势有界，随机积分在取端点分解前可积。对符号和桥同时应用对数 Jensen。不含势的随机积分在符号平均后为零。每个半迹对两条不同边的坐标分别线性，平均后恰为原值乘 $`\cos^2\theta`$。于是有 (1)。

## 无需平均磁能的通用界

用 $`r\ge0`$ 和 $`V\le2n`$，对两个方向应用 (1)。设

```math
A=\int_0^T(\dot\theta^2+2r\sin^2\theta)\,dt .
```

两个核之差的模至多为核之和乘 $`\tanh(n A/2)`$。取任一 $`Z_x=-1`$ 的归一实物理本征函数 $`\psi`$，相对能量 $`\lambda`$。在 $`\langle\psi,e^{-T(G-E_0)}\psi\rangle`$ 的路径积分中，对末端每层的两个代表求和，得到 $`L`$ 个核之差的乘积。换成 $`|\psi|`$ 给出核之和的乘积，整个二次型至多为一。故

```math
e^{-\lambda T}\le \tanh^L(nA/2),\qquad
\lambda\ge\frac{L}{T}\log\coth(nA/2)\ge\frac{2L}{T}e^{-nA}.
\tag{2}
```

只用独立翻转一层会失去前因子 $`L`$。若 $`r=0`$，取等速角度，在 $`T\to\infty`$ 时 (2) 给零，仍需用自由谱。若 $`r\gt0`$，取 $`v=\sqrt{2r}`$ 及 $`\dot\theta=v(\sin\theta+1/n)`$，则

```math
vT=\int_0^\pi\frac{d\theta}{\sin\theta+1/n}
\le\pi\log(1+n),\qquad
nA=4vn+v^2T/n .
```

第一个不等式用半个区间上 $`\sin\theta\ge 2\theta/\pi`$，等式由平方配方得出。该估计对给定的任意切向历史成立。下页在均匀一保留 (1) 的桥平均。
