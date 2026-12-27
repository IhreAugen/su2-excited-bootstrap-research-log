# 第一篇　体积一致的显式物理谱隙下界

**Explicit lower bounds on the physical spectral gap of SU(2) lattice gauge theory in three spatial dimensions**

[英文稿 PDF](article.pdf) · [LaTeX 源码](article.tex) · [离线计算补充包](supplement.zip) · [精确证书](certificate.json) · [实跑记录](verification.txt) · [三篇分工](../README.md)

一组 Wilson 圈可以测到很低的谱线。若有一个能量更低的态恰好与所有这些圈正交，怎样把它排除？第一篇直接估计任意物理本征函数的方程。全文不需要预先知道最低能带有多少态。

## 结论

取固定格距、连续时间、三维周期立方格 $`L\ge6`$。每条边保留完整的 Haar 空间，取无外荷 Gauss 子空间并保留全部中心通量。每个几何方格只计一次。

```math
G=H/\kappa=\sum_e C_e-r\sum_p\tfrac12\operatorname{Tr} U_p,\qquad
C_e|_j=j(j+1),\qquad m_L=(E_1(H)-E_0(H))/\kappa .
```

表中每一行覆盖从零到所列端点的整个区间。数值按下界方向舍入。

| 上端 $`R`$ | 对所有 $`0\le r\le R`$ 的下界 | 证据 |
| --- | --- | --- |
| $`1/5`$ | $`13/40`$ | 第 4、5 节，两面手算和一次标量递推 |
| $`1/5`$ | 1.166 | 第 7 节，六阶证书 |
| $`0.21`$ | 0.977 | 同上 |
| $`0.22`$ | 0.550 | 同上 |
| $`2/9`$ | 0.360 | 同上 |
| $`0.223`$ | 0.216 | 同上 |
| $`0.22309`$ | 0.159 | 同上 |

第 8 节把同一组下界传给周期真空任一局域极限的物理 GNS 表示。它不证明极限态唯一或连续极限质量隙。

## 从原稿到独立稿

1. **第 3 至 5 节。** 写全 Peter–Weyl 归一、逐端点 Schur 约化和图收缩。级数先在形式变量中作主控，固定体积后一致控制函数及一阶导数，再用电算符的闭性识别正真空。
2. **新的严格增益。** 对输出自旋块使用 $`\theta_\sigma=\widetilde E_\sigma/E_\sigma`$。含一个半自旋输入时，逐边绝对估计恰有一半进入自旋至少为 1 的通道。若合并支撑至多 $`M\ge7`$ 条边，原估计可乘 $`1-4/(9M+15)`$。任意 $`n`$ 阶连通簇占边至多 $`3n+1`$。这给出式 (5.3) 的卷积折减。式 (5.8) 将同一引理独立应用于激发方程。高能输入至少花费 $`9/2`$，只对基本面用 3。原来的标量证明在 $`2/9`$ 只给出 $`0.056678325232`$。
3. **第 6 节。** 估计返回基本面的两个方向，得小参数下界的二阶展开 $`3-(1127/468)r^2+O(r^3)`$。该系数描述的是下界。即使知道精确真空，若要求 $`q(\Pi\log\Omega)\le1/2`$，也必有 $`r\lt1017/3136`$。继续增加同一方案的阶数无法到达 $`r=1`$。
4. **第 7 节。** 两套算法独立生成多重指标和投影块，再逐块核对。周期环带、形式零块和向上取整都可单独复算。只有前六阶是真空系数计算。第 7 至 64 阶是 58 步正数主控，余下无穷多阶用二次不等式封闭。$`0.2231`$ 与 $`1/4`$ 都未通过，不能推出这些点无隙。
5. **第 8 节。** 补全局域迹范数紧性、保留无界单边项的周期缝比较、物理表示上的强连续性及谱支撑传递。给出局域有界算符的演化在算符范数下不连续的反例。

第 2 节统一能量约定，直接比较 [Borgs](https://doi.org/10.1007/BF01225259)、[Yarotsky](https://arxiv.org/abs/math-ph/0412040)、[Zimmerman](https://doi.org/10.5281/zenodo.23740101)、[Bhattacharjee 等](https://doi.org/10.20944/preprints202611.1282.v2)及[另一份显式常数报告](https://rstation.ai/problems/yang_mills/papers/3)。文献中已经存在定性强耦合谱隙、显式常数、指数真空和耦合簇展开。本文贡献集中在上述物理空间估计及其可复算区间。预印本的公开命题用于比较，证明不调用其结论。

## 复算

For an offline run, unpack `supplement.zip` without flattening paths. From the package root check `SHA256SUMS` and enter `paper/01-uniform-physical-gap`. The commands below use only Python 3.10 or later and its standard library. The last command regenerates both series and compares all spin blocks. The PDF and the other two papers are distributed separately. The package retains the repository's original license and attribution.

```sh
python3 -BOS verify.py
python3 -BOS test_certificate.py
python3 -BOS verify.py --full
```

快速入口从未开方的 Haar 平方积分重新计算，不重新生成波函数。完整入口在临时目录重建两套系数，逐行比较后再逐块还原所有原始边。此次单进程顺序运行用时 766.80 秒。`--save 新文件名` 可另存新证书，默认与发表用的固定 JSON 比较。脚本中的关键核验在 `-O` 下仍然生效。

| 文件 | 负责的步骤 |
| --- | --- |
| [ledger.py](ledger.py) | 检查根重数、链接分组和自旋范围，重新融合顶点并计算有理上界 |
| [bounds.py](bounds.py) | 手算核对、式 (5.6)、(5.7)、(7.5) 及失败点 |
| [audit.py](audit.py) | 从 Casimir 表重新求和，以整系数多项式平方和双侧整数不等式检查递推、尾项和舍入 |
| [verify.py](verify.py) | 快速与完整入口，固定输入在 [真空波函数目录](../../research/free-exploration/2026-12-27-independent/) 和 [对数真空目录](../../research/free-exploration/2026-12-26-gap/) |
| [test_certificate.py](test_certificate.py) | 正反例，含漏环带、非法自旋、错误舍入和虚报下界 |
| [make_supplement.py](make_supplement.py) | 按明确的清单打包，示例为 `python3 -BS make_supplement.py /tmp/new-supplement.zip`，仅写新文件 |

原始求解器取自 [867b96e](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/867b96e43f1df361d46ce726a81ef1110bbe36a2)。第一个用 Casimir 降次递推对数真空，第二个由普通波函数取形式对数，用字符卷积投影。二者都使用同一群论和几何定义。未压缩重算与第二个共用波函数算法，专门测试压缩等价性。共 8,365 行，210,308 个非零块，[170 个形式零块](../../research/free-exploration/2026-12-27-independent/evidence/zeros.jsonl)分布在 53 行。

正文用 XeLaTeX，可用 `tectonic --outdir /已存在的输出目录 article.tex` 编译。此版使用 Tectonic 0.17.0。原稿保留在[原目录](../no-band-counting-2026-12-27/)。英文稿为匿名审阅版，保留工具使用说明。正式投递前需由署名作者确认作者与单位、利益冲突、资助、使用许可及目标期刊的披露要求。
