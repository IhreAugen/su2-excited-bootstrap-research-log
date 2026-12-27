# 只看磁能即可识别哪一层被热平均

[面积指数](ACTION.md) · [基本证明第 6 节](BASE.md) · [删面代价](../disorder/DELETE.md)

取 $`\psi`$ 为归一实单通量最低态，$`K\psi=\lambda\psi`$，写 $`V_j`$ 为第 $`j`$ 层法向边所触及的 $`2n`$ 个面半迹之和，$`n=L^2`$。令 $`p_j`$ 为把 $`\psi^2`$ 的第 $`j`$ 层法向边重新按独立 Haar 抽样后的密度。层号均匀，读取全构型，互信息记 $`I`$。

## 1. 低磁能尾

写 $`K+V_j\ge c n`$。只用[不交匹配](BASE.md)可取 $`c=1/30`$。利用[全部删面证书](../disorder/DELETE.md)可取

```math
c=2(0.06367)+4(0.00828)=0.16046 .
```

因为被删的面只有 $`xy,xz`$ 两个取向，在每条法向边上有 $`2\cdot 2`$ 个相互垂直的面对应计。对 $`L\ge10^5`$ 也可用 $`c=2(0.08179)`$。

令 $`F=e^{-s V_j/2}`$，$`M(s)=\int F^2\psi^2`$。由本征方程对 $`F^2\psi`$ 测试并展开导数，

```math
\int(cn-\lambda-V_j)F^2\psi^2
\le\langle F\psi,(K-\lambda)F\psi\rangle
=\tfrac14\int|\nabla F|^2\psi^2
\le\tfrac54 n s^2 M(s).
```

法向 $`n`$ 条边每条碰四面，切向 $`4n`$ 条各碰一面，故 $`|\nabla V_j|^2\le20n`$。上式给 $`(\log M)'\le -cn+\lambda+5ns^2/4`$。若 $`\lambda\le cn/4`$，取 $`s=\sqrt{c/5}`$，积分后由指数 Markov 不等式，

```math
\Pr_{\psi^2}(V_j\le cn/2)
\le \exp[-n c^{3/2}/(6\sqrt5)] .
\tag{1}
```

## 2. 被平均截面的高磁能尾

在 $`p_j`$ 下给定其余边，$`V_j`$ 的条件均值为零。依次揭示 $`n`$ 条独立 Haar 边，每改变一条，$`V_j`$ 的变化至多 8。相应条件均值鞅每步的条件取值区间长度至多 8。用有界变量的指数矩估计（区间长度 $`b`$ 的中心变量满足 $`\log\mathbb E e^{tX}\le b^2t^2/8`$，对数矩二阶导是倾斜方差，至多 $`b^2/4`$），得到

```math
\Pr_{p_j}(V_j\ge cn/2)\le e^{-c^2 n/128}.
\tag{2}
```

若 $`k\ne j`$，$`V_k`$ 不碰第 $`j`$ 层法向边，故其边缘分布与 $`\psi^2`$ 下相同。取最小 $`V_k`$ 所在层作为估计，不需要各 $`V_k`$ 独立。

## 3. 可直接代入的下界

只在 $`\lambda\le1`$ 时需要以下比较。若 $`cn\ge4`$，则 $`\lambda\le cn/4`$，定义

```math
\epsilon_L=\min\left(
1,\ e^{-c^2n/128}+(L-1)e^{-nc^{3/2}/(6\sqrt5)},
\frac2{c^2n}+\frac{320(L-1)}{c^3n^2}
\right).
```

最后一项来自[基本证明 (21)](BASE.md)，同样允许这里的 $`c`$。若 $`cn\lt4`$，直接取 $`\epsilon_L=1`$。错误率至多 $`\epsilon_L`$。因此，记 $`h_2(t)=-t\log t-(1-t)\log(1-t)`$，

```math
I\ge I_L=
\begin{cases}
\log L-h_2(\epsilon_L)-\epsilon_L\log(L-1),&\epsilon_L\le1/2,\\ 0,&\epsilon_L\gt1/2 .
\end{cases}
```

这是把真实层号在给定构型后的熵先按猜对与否拆开。猜错时还剩至多 $`L-1`$ 个选择。由 (1)、(2) 存在 $`c'\gt0`$ 使 $`I_L=\log L-O(e^{-c'n})`$。这一项改进前因子。对 $`\lambda\gt1`$，直接使用 [ACTION.md 式 (4)](ACTION.md) 两边的大小关系，无需对该态假设相同的识别率。
