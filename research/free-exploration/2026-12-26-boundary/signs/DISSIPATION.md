# 沿真实虚时间累计初端符号的信息损失

[固定两端的比较](LOCAL_BRIDGE.md) · [单通量符号](../membrane/SIGN.md) · [开链和闭环](LOOPS.md) · [算术核对](dissipation.py) · [输出](dissipation.txt)

在原均匀 $`r=1`$ 模型，$`N_e=3L^3`$，$`n=L^2`$，$`G=-\sum_e\Delta_e/4-\sum_p W_p`$。取时长 $`T\gt4`$ 的全格开时间路径，两端自由，记归一化平均为 $`\mathbb E_{\rm op}`$。这和[双副本](../replica/KERNEL.md)采用相同的外层路径律。下文使用的读数不同，需要对一份法向初态及它的反号分别传播。

[双向时间的判据](../membrane/SIGN.md)式 (3)、(4) 已经控制无端点资料时各层的最大奇相关。本页保留整个有向初端，只比较两次传播。利用有限格本征函数的热核上界，把未知的中性隙输入换成可控的时间起始代价。

## 1. 固定一个初端，另一端保持自由

给定窗内全部切向历史 $`Y`$，各法向层在条件下独立。再固定一层的有向初态 $`a`$，比较从 $`a,-a`$ 出发的两条条件律。层内用实际时变磁势 $`V_s`$，$`|V_s|\le2n`$，满足 $`V_s(-x)=V_s(x)`$。记对应的未归一化正传播核为 $`K_{s,t}`$，未来消息 $`h_s=K_{s,T}1`$。在 $`0\lt s\le T`$ 定义概率密度

```math
 p_s^\pm(x)=\frac{K_{0,s}(\pm a,x)h_s(x)}{h_0(a)},
 \qquad p_s^-(x)=p_s^+(-x),\qquad
 \nu_s=\tfrac12(p_s^++p_s^-).
```

$`h_s`$ 为偶。两种初端有同一向前条件转移 $`K_{s,t}(x,y)h_t(y)/h_s(x)`$。定义

```math
 r_s=\frac{p_s^+-p_s^-}{p_s^++p_s^-},\qquad
 v_s=\nu_s(r_s^2),\qquad
 E_s=\tfrac14\nu_s(|\nabla r_s|^2).
```

这里 $`r_s`$ 只表示初端符号的条件均值，磁耦合仍为 1。由[端点恒等式](LOCAL_BRIDGE.md)，$`1-v_s`$ 是两种传播律的调和重叠。利用奇偶性，

```math
 p_s^+(r_s)=v_s,\qquad
 \operatorname{Var}_{p_s^+}(r_s)=v_s(1-v_s),\qquad
 \tfrac14 p_s^+(|\nabla r_s|^2)=E_s .
 \tag{1}
```

给定初态模一次反号，两种有向代表的先验相同。重复抽取有向初态 $`a`$ 或只取它的反号轨道给下文相同读数。

## 2. 两种耗散率

在 $`s\gt0`$ 有

```math
 \boxed{\displaystyle
 \frac{d v_s}{ds}=-2 E_s,\qquad
 \frac{d}{ds}\log\frac{v_s}{1-v_s}=-2 I_s,\qquad
 I_s=\frac{E_s}{v_s(1-v_s)}.}
 \tag{2}
```

第二式在 $`v_s\gt0`$ 的部分使用，若降到零，两份密度从此相同，在 $`v_s=0`$ 处约定 $`I_s=+\infty`$，含 $`v_T`$ 的上界自动成立。由正核，$`s\gt0`$ 时 $`v_s\lt1`$。

证明只需共同的扩散生成元。向前作用在函数上的是

```math
 \mathcal A_s=\tfrac14\Delta+\tfrac12\nabla\log h_s\cdot\nabla.
```

$`\nu_s`$ 和 $`\nu_s r_s`$ 都满足它的前向密度方程。对 $`\int(\nu_s r_s)^2/\nu_s`$ 求导，再把生成元移到测试函数，得到

```math
 v_s'=\nu_s(2 r_s\mathcal A_s r_s-\mathcal A_s(r_s^2))
     =-\tfrac12\nu_s|\nabla r_s|^2 .
```

固定格上势对空间光滑，随时间连续，正时间后两密度光滑严格为正。也可以先分段冻结时间势，再用正时间窗的抛物方程连续依赖。

记 $`\gamma_s`$ 为有向初端律 $`p_s^+`$ 在当前层的去常数 Poincaré 谱底，梯度形式带 $`1/4`$。由 (1)，

```math
 I_s\ge\gamma_s
```

在 $`v_s\gt0`$ 时成立。若希望全程只使用 $`\gamma_s`$，在 $`v_s=0`$ 时直接用 $`v_T=0`$。这里 $`I_s`$ 只需一个明确的密度比和梯度，没有对任意未知慢模取下确界。

长 4 的传播核最大最小比至多 $`R_x=3^n e^{16n}`$，由[热核比较](LOOPS.md)第 3 节得到。$`p_4^+/p_4^-`$ 中未来消息相消，故 $`1-v_4\ge1/R_x`$。积分 (2) 给出

```math
 \sqrt{v_T}\le\sqrt{R_x}
   \exp\left(-\int_4^T I_s\,ds\right)
 \le\sqrt{R_x}\exp\left(-\int_4^T\gamma_s\,ds\right).
 \tag{3}
```

第一段只损失一个面积指数，与后续传播时长无关。即使开始时初端符号几乎完全可辨认，也能用 $`v_s/(1-v_s)`$ 的下降来衡量恢复重叠的过程。

## 3. 把各层累计量直接用于物理能量

每层分别用其实际初态，令

```math
 A_T=\sum_{j=1}^L\int_4^T I_{j,s}\,ds,\qquad
 C_T=\mathbb E_{\rm op}\prod_j\sqrt{v_{j,T}},\qquad
 c_0=1+\log12,\quad c_1=c_0+\tfrac12(16+\log3).
```

则

```math
 \boxed{\begin{aligned}
 (T+1)m_{100,L}
 &\ge -\log C_T-c_0N_e\\  &\ge -\log\mathbb E_{\rm op} e^{-A_T}-c_1N_e .
 \end{aligned}}
 \tag{4}
```

也可将 $`I_{j,s}`$ 全换成 $`\gamma_{j,s}`$。重点是先取负指数，再在真实开链上平均。平均 $`A_T`$ 很大不足以推出 (4) 有用。

取归一实最低单通量本征函数 $`\psi`$，这里相对乘积 Haar 归一，$`G\psi=(E_0+\lambda)\psi`$。将末端读数固定切向变量后视作所有法向层的函数。它在每一层分别为奇。给定 $`Y`$ 和所有初端，在末端密度 $`\prod_j p_{j,T}^+`$ 中，可将每个因子改为 $`\nu_{j,T}r_{j,T}`$。因此

```math
 |\mathbb E_{\rm op}[\psi(U(T))\mid Y,U(0)]|
 \le\|\psi\|_\infty\prod_j\nu_{j,T}|r_{j,T}|
 \le\|\psi\|_\infty\prod_j\sqrt{v_{j,T}}.
```

第一步的乘积也可以保留，给出更强的界。由开链路径积分，

```math
 e^{-T(E_0+\lambda)}
 =Z_{\rm open}(T)\,\mathbb E_{\rm op}[\psi(U(0))\psi(U(T))]
 \le e^{-TE_0}\|\psi\|_\infty^2 C_T .
```

最后一次半步热传播、磁势上界 $`N_e`$、单链路单位时间自由热核对角至多 12 给出

```math
 \|\psi\|_\infty^2
 \le e^{E_0+\lambda}\|e^{-G/2}\|_{2\to\infty}^2
 \le e^{\lambda+(1+\log12)N_e}.
```

$`E_0\le0`$ 用常函数试探即可。于是第一行成立。再用 (3) 和 $`nL=N_e/3`$ 得到第二行。此处完全没有使用中性谱底。原始 $`C_T`$ 也仅需末端两份密度，无需对时间求导。

### 什么样的概率界够用

若存在与体积无关的 $`a,b\gt0`$，在选定的时长上

```math
 \Pr_{\rm op}(A_T\le aT)\le e^{-bT},
```

则

```math
 m_{100,L}\ge
 \frac{\min(a,b)T-c_1 N_e-\log 2}{T+1}.
 \tag{5}
```

可把 $`T`$ 取为 $`N_e`$ 的充分大常数倍。反向，若 $`\lambda\to0`$ 且 $`T/N_e\to\infty`$，则对任意固定 $`a\gt0`$，

```math
 \Pr_{\rm op}(A_T\le aT)
 \ge e^{-(T+1)\lambda-c_1N_e}-e^{-aT}.
```

这时至少有一族仅以次指数代价出现的切向历史和有向初态，所有层的累计量之和很小。判据限定的是一段时间，不要求各时刻共享同一张慢层。

## 4. 自由点独立复核

取 $`r=0`$，给定初端的层内传播是独立三球热核。固定 $`L`$，令 $`u=e^{-3T/4}`$，有 $`p_{j,T}^\pm(x)=1\pm4u\sum_i a_i\cdot x_i+O_L(u^2)`$。由单站坐标方差 $`1/4`$ 和不同站独立，

```math
 v_{j,T}=4n e^{-3T/2}(1+o_L(1)).
```

因此 $`-\lim_{T\to\infty}T^{-1}\log C_T=3L/4`$。这与[直接自由谱底](LOCAL_BRIDGE.md)一致。这里只先固定有限格再送远时间。

[程序](dissipation.py)用有理数核对不对称有向初态的两种均值、比值导数以及时间分段的 Markov 生成元版本。在跳跃过程里用相应条件分布的瞬时跃迁二次型代替梯度。它还核验体积指数和自由点的系数。有限计算见[记录](dissipation.txt)。

当前仍缺 $`r=1`$ 的 (5) 或可替代它的路径积分估计。双副本程序从相同路径出发做辅助更新，实际测量的 $`\chi_{st}`$ 没有给出本页的 $`v_s`$ 或 $`I_s`$。
