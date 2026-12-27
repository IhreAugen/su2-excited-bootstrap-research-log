# 直接平均边界上的 SU(2) 转动

[主结果](README.md) · [压力量](COUPLING.md) · [中心标签](SLAB.md)

这里给任意正耦合下的切面纠缠下界。只用中心元会丢失大 $`r`$ 时连续群的尺度。要把它留下，可以先在虚时间中限制一批面的磁能缺额，再对一个乘积波函数施加真正的顶点规范投影。

## 1. 选择面和结论

将空间边分成 $`A,\bar A`$。在混合面中选一组 $`D`$，每张面的边沿一圈经过两次侧别改变。以两个转折顶点为端点画一条图边。要求选出的图边形成森林，记 $`M=|D|`$。在[平直板切割](SLAB.md)中可在每道边界上各取一棵生成树，故 $`M=b-2`$，$`b=2L^2`$。

取 $`K_r`$ 的 $`[0,E]`$ 谱窗中任意无外荷单位向量 $`\psi`$，$`\rho_A`$ 为完整边 Hilbert 空间上的偏迹。令 $`c_r`$ 为[删面常数](COUPLING.md)，对 $`t\gt0`$ 写

```math
s(t)=\frac{\tanh(\sqrt{8r}\,t)}{\sqrt{8r}},\qquad
I(x)=\frac2\pi\int_0^\pi
       \sin^2\theta\, e^{-x(1-\cos\theta)}d\theta .
```

则

```math
\boxed{\|\rho_A\|\le
e^{2tE}\big[e^{2t(r-c_r)}I(2rs(t))\big]^M .}
\tag{1}
```

$`\|\rho_A\|`$ 是最大 Schmidt 系数的平方，也等于对任意两侧独立单位波函数的重叠平方上确界。若取 $`E=0`$，方括号在零处等于一，对 $`t`$ 的导数为 $`-2c_r\lt0`$。因此每个固定 $`r\gt0`$ 都能取与体积无关的时长得到严格的指数。更强地，当 $`E/M\lt c_r`$ 且有固定余量，同样有效。

## 2. 先控制真正低谱中的磁能缺额

令 $`F=r\sum_{p\in D}(1-W_p)`$，由删面代价 $`K_r\ge F-(r-c_r)M`$。由半迹单边梯度与次数至多四，

```math
\tfrac14|\nabla F|^2
\le 4r^2\sum_{p\in D}(1-W_p^2)\le8rF .
```

对 $`u=e^{s(t)F}e^{-tK_r}\xi`$ 用[实部配方](PULSE.md)，

```math
\frac{d}{dt}\log\|u\|
\le(r-c_r)M+[s'-1+8rs^2]
    \frac{\langle u,Fu\rangle}{\|u\|^2}.
```

所选 $`s`$ 使方括号恰好为零。取 $`\xi=e^{tK_r}\psi`$，得到 $`\|e^{sF}\psi\|\le e^{t(E+(r-c_r)M)}`$。每个固定体积中 $`F`$ 有界，无需交换谱截断和无限体积极限。

## 3. 两侧可以分别选任意波函数

令 $`a,b'`$ 为两侧任意单位向量。$`P`$ 对所有转折顶点施加共同的规范平均，同一顶点在两侧使用同一个群元。$`P\psi=\psi`$，$`F`$ 规范不变。故

```math
|\langle a\otimes b',\psi\rangle|^2
\le \|P e^{-sF}(a\otimes b')\|^2
      e^{2t(E+(r-c_r)M)} .
```

写位形为 $`(U,V)`$。对共同规范平均用 Cauchy，第一因子至多

```math
\int e^{-2sF(U,V)}\, A_0(U) B_0(V)\,dU\,dV ,
\quad
A_0(U)=\int |a(g U)|^2dg,\quad
B_0(V)=\int |b'(g V)|^2dg .
```

两个密度各自归一，而且各自对所选的顶点旋转不变。这时可以在 $`e^{-2sF}`$ 中**只转动一侧**并再平均。对选中的面 $`p`$，其 $`A`$ 侧是一段从 $`v`$ 到 $`w`$ 的连续路径，内部顶点的旋转相消。半迹变成

```math
\operatorname{Re}(g_v U_p^A g_w^{-1}U_p^{\bar A}).
```

从森林的任意叶子开始，叶顶点只在一个因子里出现。用 Haar 不变性积分得到 $`I(2rs)`$，与其余变量无关。逐条剥去图边得到 $`I(2rs)^M`$。这证明 (1)。若直接把整张平面的所有面都计入，相邻面会围成环，最后一步不能照用。

## 4. 弱耦合的显式增长率

取 $`r\ge1`$，$`t=1/(10\sqrt r)`$，用 $`r-c_r\le7\sqrt r`$。由 $`\tanh z\ge z-z^3/3`$ 有 $`2rs(t)\ge0.194\sqrt r`$。换元 $`u=1-\cos\theta`$，

```math
I(x)=\frac2\pi\int_0^2 e^{-xu}\sqrt{u(2-u)}\,du
\le\sqrt{2/\pi}\,x^{-3/2}.
```

代入 (1) 得

```math
\|\rho_A\|\le e^{E/(5\sqrt r)}(39\,r^{-3/4})^M .
\tag{2}
```

常数用 $`e^{1.4}\lt4.06`$，$`\sqrt{2/\pi}\lt0.8`$ 即够。右侧大于一的区间可保留 (1)。对平直切面，$`S_\infty=-\log\|\rho_A\|`$ 因此至少为

```math
(b-2)\left(\tfrac34\log r-\log39\right)-E/(5\sqrt r).
\tag{3}
```

这一式的对数系数来自三维群的 Haar 体积。取 $`r=1`$ 时[二元标签](SLAB.md)的专用常数好得多。

## 5. 有多少纠缠留在重数空间

沿用[自旋分块](SLAB.md)。以 $`d_i=2j_i+1`$ 表示外侧各条法向边的方向维数。由[局部动能支撑](COUPLING.md)式 (7)，

```math
b^{-1}\sum_{i=1}^b\langle d_i^2\rangle
\le D_0=1+8E/b+56\sqrt r.
```

把边界标签概率与乘积参考律比较，每一坐标的参考概率正比于 $`d e^{-d^2/D_0}`$，$`d=1,2,\ldots`$。由相对熵非负，

```math
H(\boldsymbol j)+\mathbb E\sum_i\log d_i
 \le b\log(3eD_0/2).
```

事实上归一化常数至多 $`\int_0^\infty(x+1)e^{-x^2/D_0}dx\le3D_0/2`$。这里所有对数均为自然对数。将这一上界从 (3) 扣去，并用 $`S\ge S_\infty`$，得

```math
\sum_{\boldsymbol j}p_{\boldsymbol j}S(\sigma_{\boldsymbol j})
\ge(b-2)\left(\tfrac34\log r-\log39\right)
     -\frac{E}{5\sqrt r}-b\log(3eD_0/2).
\tag{4}
```

在 $`E/b=O(\sqrt r)`$ 时，右侧为 $`(b-6)\log r/4-O(b)`$。所以在足够大的 $`r`$，只保留边界自旋分布和每个方向单态的贡献无法解释全部纠缠。有限格低谱的总动能有限，用正温度的自由动能作熵比较保证以上偏迹熵有限。

## 6. 与虚时间问题的距离

(1) 约束两侧张量积进入低能空间的权重。它并未给出基态内部任意两个时间窗之间的条件收缩。大的切面纠缠与正能隙可以共存，不能倒用这个下界来判定有没有谱隙。
