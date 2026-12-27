# 外场随时间改变时的单通量收缩

[总览](README.md) · [辅助热流的耗散](STATIC.md) · [原桥作用量与端点对称性](../heat/BRIDGE.md) · [区间结果](times.txt)

## 1. 结论和使用条件

沿用[真实热桥](../heat/BRIDGE.md)的双层模型。只留下两组法向链路 $`A,B`$ 和中间平面的切向边，外侧切向路径任意给定且连续。取 $`L\ge6`$，$`n=L^2`$，$`r=1`$。$`Z(a_0,b_0)`$ 是给定两个非零非负可积端权的带势传播质量，$`Z_A`$ 将第一层法向链路全部取负。有

```math
\left|\log \frac{Z(a_0,b_0)}{Z(a_0,b_0\circ Z_A)}\right|\le Dn .
\tag{1}
```

下表分端权各自为中间顶点单态和一般情形。同一行适用于更长的时间窗。

| 窗长 | 参数 $`\xi`$ | 单态 | 一般 |
| ---: | ---: | ---: | ---: |
| 2 | 4 | 5.629 | 6.158 |
| 3.1 | 1.1 | 3.025 | 3.470 |
| 6 | 0.1 | 1.835 | 2.275 |
| 8 | 0.02 | 1.735 | 2.178 |
| 12 | 0.001 | 1.711 | 2.156 |
| 15 | 0.0001 | 1.710 | 2.155 |

当 $`L\ge24`$，窗长 15 的单态列可以取 1.691，一般列可以取 2.137，窗长 8 的两列分别可以取 1.715 和 2.160。两组结果各自使用对应的对角块常数。

对真实真空中给定外部历史的双向条件律，初末消息保持中间规范及整层翻转对称。按[原桥式 (24)](../heat/BRIDGE.md)把奇测试函数分成正负部，得到单态奇相关系数至多为 $`\tanh(Dn/2)`$。含中间荷的部分另有 $`e^{-T/8}`$ 上界，表中各行均更小，故任意奇函数也适用单态列。对破坏翻转对称的任意端权只主张 (1)。若选 $`T=15`$，由 $`-\log\tanh x\ge2e^{-2x}`$ 串接，长时间奇相关率至少为 $`(2/15)e^{-1.710 n}`$。仍有面积损失。

## 2. 不需要让桥先离开端点

给定原桥及真实时刻，$`p`$ 为该时刻的双端桥密度。对它作第一层的辅助热平均 $`p_s`$。用[静态计算式 (2)、(3)](STATIC.md)的 $`x_0,x_s,\kappa,a,C,z,y,y_m`$。$`s`$ 沿真实时间变化。按[原桥式 (11)](../heat/BRIDGE.md)，每单位截面面积的作用量增长满足

```math
\Delta\le y_m\omega-
\frac{k(p)-k(p_s)}n+
\frac{\eta\dot s^2}{1-e^{-s}}\frac{x_s}{1+8x_s/3}.
\tag{2}
```

单态端权取 $`\eta=9/10`$ 和 $`\Gamma_{\rm middle}`$，一般端权取 $`\eta=1`$ 和 $`\Gamma_{\rm free}`$。$`\omega=\int pV_A/n`$ 中的 $`p`$ 是尚未热平均的真实桥密度。给定其余变量后，[磁能支撑](MAGNETIC.md)对任意这个密度都成立。逐时取 $`\omega\le w_0+b x_0`$，令 $`\theta=1-b y_m`$，$`R=y_m/y`$。与静态相同的抵消给出

```math
\begin{aligned}
\Delta&\le y\left[w_0 R+bR\kappa-\Gamma H(\kappa)\right]
+\frac{\eta\dot s^2 z}{1-e^{-s}}\frac{\kappa}{1+D_0\kappa},\\ H(k)&=\frac{k(1+Ck)}{1+Cyk},\qquad
D_0=Cy+\frac83 z .
\end{aligned}
\tag{3}
```

式 (3) 使用 $`\kappa-x_s=yH(\kappa)`$。与[原时间表](../heat/SPEED.md)相比，$`x_0`$ 的系数由耗散中的额外份额支付。$`H''(k)=2Cz/(1+Cyk)^3\ge0`$。取 $`q\gt0`$，以该点切线下界 $`H`$。定义

```math
\begin{aligned}
h&=1+Cyq,\qquad w=w_0R+\Gamma z C q^2/h^2,\\ B&=\eta\left[\Gamma\left(1+\frac{zCq(1+h)}{h^2}\right)-bR\right],\\ Q&=\sqrt{yB+\eta(yw+\xi)D_0},\qquad
|\dot s|=\frac{Q}{\eta}\sqrt{\frac{1-e^{-s}}{z}} .
\end{aligned}
```

参数 $`\xi\gt0`$ 控制起步速度。区间计算逐段验证 $`B\gt0`$ 和 $`0\le\theta\le1`$。代入后

```math
\begin{aligned}
\Delta+\xi
&\le yw+\xi+\frac1\eta\sup_{k\ge0}
 \left(\frac{Q^2 k}{1+D_0k}-yBk\right)\\ &=yw+\xi+\frac{(Q-\sqrt{yB})^2}{\eta D_0}
=\frac{2(yw+\xi)Q}{\sqrt{yB}+Q}.
\end{aligned}
\tag{4}
```

这里极值点满足 $`1+D_0k=Q/\sqrt{yB}`$。$`\xi`$ 只加进上界，最后扣回相同的 $`\xi`$。

从端点向中间，用 $`dt=ds/|\dot s|`$ 的积分反演取立即启动解。$`s\downarrow0`$ 时 $`Q^2\to 8\eta\xi/3`$，$`s(t)\sim2\xi t^2/(3\eta)`$。因此起步有限，不依赖初端梯度，也不要求零点处微分方程解唯一。$`s\to\infty`$ 时 $`dt/ds=O(e^{-as/2})`$。用原桥的正光滑端权论证，在中点达到第一层 Haar 平均，由整层翻转不变性把后半段翻转接合。若给定窗口更长，则多出的两端保持 $`s=0`$，不付费用。交换 $`b_0`$ 与 $`b_0\circ Z_A`$ 再做一次，按热核正则化逼近一般端权，便得 (1)。

## 3. 积分和具体选参

取与[静态第 3 节](STATIC.md)完全相同的 $`x,u_0,j`$。记 $`S_{30}=1+u_0+\cdots+u_0^{29}`$。注意 $`e^{-s}=u_0^{30}`$。两侧合计所需的时间和费用上界为

```math
\begin{aligned}
T_* &=120\eta\int_0^1\frac{u_0^{21}}{\sqrt{S_{30}}Q}\,dx,\\ D_* &=120\eta\int_0^1\frac{u_0^{21}}{\sqrt{S_{30}}}
 \left(\frac{2(yw+\xi)}{\sqrt{yB}+Q}-\frac{\xi}{Q}\right)dx .
\end{aligned}
```

单态用 $`q=5700/(10000+9j)`$，$`k=41+\lfloor(34000j-5j^2+500000)/10^6\rfloor`$。一般端权用 $`q=800/(1000+j)`$，$`k=33+\lfloor(55j+1000)/2000\rfloor`$。取第 $`k`$ 条磁能支撑。[程序](times.py)用非负定点区间逐项外包，两项费用分别乘积分权后相减，保持正确的误差方向。[另一种坐标](angular.py)用 $`z=\cos^2\varphi`$，把切线极值点代回 (3) 的切线版本，并核对舍去的凸性余量非负。
