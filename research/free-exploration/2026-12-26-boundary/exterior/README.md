# 允许任意多处接触的外部区域

[研究记录](../../../2026-12-26-boundary.md) · [端点动能](TRANSPORT.md) · [两侧相关](CHANNEL.md) · [完整累积量](TREE.md) · [多面条件项](CONDITIONAL.md) · [单面桥](CONNECTOR.md) · [漏项的严格例子](BELT.md) · [任意长带](RIBBON.md)

固定三维周期格 $`L\ge6`$ 和原连续时间归一化。这里有两种不同的应用。

* 在**全部面同时取一**时，方格对角的一对外荷至少付 $`0.394`$。切面两侧两边路径在[给定观测类](CHANNEL.md)上的全频率相关不超过 $`0.85373483`$。其中允许每个时刻对一个匹配的全部路径同时作任意非线性函数，再在各时刻间线性组合。不能在同一侧随意乘两个时刻的观测。
* 在一部分面先取一、其余面作源的展开中，**完全积分外部区域**。剩余双插入开曲面若共边图是树或圈较少，每一条外露边都可以接触已有相互作用的区域。规定[每个分量的接触方式](TREE.md)后，完整联合累积量两标记和按 $`(100/101)^{d+1} e^{-t/1000}`$ 衰减。若一个分量能连接不同活动面，现有[多面结果](CONDITIONAL.md)控制条件累积量的平均，仍需估计外部中性关联。

[立方体侧面的例子](BELT.md)把遗漏的中性项算到了带严格尾界的谱权。条件项可以为零而完整项严格为正。对一类跨面背景，可以把这些协方差全部加回来。[单面桥](CONNECTOR.md)允许任意多张独立方格经相对边相接。[长带定理](RIBBON.md)还允许它们各自延伸为任意长的相互作用带，在端横档接入。完整双标记和仍有体积一致的时空指数衰减。带内重数、带长和经带形成的圈数均不限。活动面仍限双插入，普通共边圈数至多为活动面数的六十四分之一。

这些结论都不要求预知物理低能带数目。它们分别缺少任意多时刻的乘积、未控制的展开支撑及外部联结项，不能给均匀模型在一处的完整物理隙。

## 复算

```sh
for f in legs layout channel_check sides odd audit connector belt belt_audit forest ribbon
do
  python3 -BOS "$f.py" || exit 1
done
```

[腿的对偶权](legs.py)用有理数检查逐边矩阵，[实际周期几何](layout.py)独立核对边重数。[角的核验](channel_check.py)调用原频率证书，输出见 [legs](legs.txt)、[layout](layout.txt)、[channel](channel.txt) 和[失败尝试](angle-attempt.txt)。[树积分](sides.py)和[奇分块](odd.py)的半轴有理证书分别见 [sides](sides.txt) 和 [odd](odd.txt)。[第一组叶参数](odd-attempt.txt)未通过。

[另一种积分次序](audit.py)先对父区间长度作 Laplace 变换，再按覆盖给定交长的两段多余长度直接积分。对有符号长度用双侧 Fourier 变换，常数项另计。最后用两份互相独立的 Haar 坐标矩计算所有四指标。共 [315、140、256 次精确比较](audit.txt)。交叉检验针对公式和实现，几何注入及分拆反演由正文证明。

[桥面](connector.py)、[有理残差](belt.py)、[普通坐标](belt_audit.py)、[桥树与分拆对照](forest.py)和[长带](ribbon.py)的原始输出分别为 [connector](connector.txt)、[belt](belt.txt)、[belt-audit](belt-audit.txt)、[forest](forest.txt) 及 [ribbon](ribbon.txt)。长带另用[单端电荷](../islands/shield.py)和[单带涨落](../strip/tails.py)的证书。
