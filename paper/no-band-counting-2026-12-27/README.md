# 三维 SU(2) 哈密顿格点规范理论的物理谱隙

**无需低能带计数的下界与虚时间判据** · 2026-12-27 研究初稿

[阅读全文 PDF，共 16 页](manuscript.pdf) · [LaTeX 源码](manuscript.tex) · [随文计算](check_bounds.py) · [有理数输出](checks.txt) · [研究导读](../../docs/RESEARCH_GUIDE.md)

如果三列磁探针都只看到能量 3，怎样排除与它们正交的能量 1 的态？本文把这个问题贯穿到有相互作用的规范系统。以同一个正真空变换为起点，直接控制生成元可以给出强耦合下界。改看它的虚时间半群，可以定量说明任何慢模式会怎样出现在观测记录里。

## 两条主要结论

**定理 1，正文第 3 至 6 页及附录 A。** 固定格距、连续时间、三维周期格 $`L\ge6`$，保留完整的 SU(2) 电表示，满足无外荷 Gauss 约束。取 $`G=H/\kappa=\sum_e C_e-r\sum_p\operatorname{Tr}(U_p)/2`$，记 $`m_L=E_1(G)-E_0(G)`$。对任意物理激发，有

```math
\begin{aligned}
m_L&\ge3\sqrt{1-16r/3} && (0\le r\lt3/16),\\ m_L&\ge27/500 && (0\le r\le2/9).
\end{aligned}
```

第一式只要解析估计，第二式合并六阶以内的连通贡献，再控制全部余项。两者传给周期真空局域极限的物理 GNS 生成元。第 10 页讨论的低带计数和标量支定位并未用于此定理。第 6 页证明了沿用同一个小漂移条件的局限。

**定理 2，正文第 7 至 9 页及附录 B。** 在原均匀 $`r=1`$ 模型，观察两个长 $`R=O(\log L)`$、间隔 $`2R`$ 的窗口。取物理投影后的记录矩阵范数 $`\rho_{\rm phys}`$，则

```math
z^2(z-\gamma_L)_+^2\le\rho_{\rm phys}\le z^2,\qquad z=e^{-R m_L},\quad\gamma_L=1/(100L).
```

因此体积一致正隙等价于该范数随边长至少按某个负幂衰减。也可只估计中性记录范数，再用命题 1 的局部反号核控制其余扇区。**已证的是判据，均匀 $`r=1`$ 的体积一致正隙仍然开放。** 第 11 页说明已有筛查、耗散估计和双副本读数各能回答什么。

## 怎样检查证明

| 论文位置 | 证明中要核对的一步 | 原始材料 |
| --- | --- | --- |
| 第 2 页 | 从两级能量之和中扣掉真空误差 | [有限窗口证书](../../docs/CERTIFICATE_INTERFACE.md) · [含失败点的账本](../../results/finite_certificates.md) |
| 第 3 至 6 页 | 仅平均真空，不限制待排除的物理态 | [顶点范数](../../research/free-exploration/2026-12-25-local-gap/PROOF.md) · [全谱下界](../../research/free-exploration/2026-12-26-gap/DRIFT.md) |
| 第 7 至 8 页，附录 B | 给定读数后的端点相关与两窗记录本身的相关 | [条件桥](../../research/free-exploration/2026-12-26-boundary/reveal/BRIDGE.md) · [字母表](../../research/free-exploration/2026-12-26-boundary/reveal/ALPHABET.md) · [两窗](../../research/free-exploration/2026-12-26-boundary/reveal/WINDOW.md) · [中性投影](../../research/free-exploration/2026-12-26-boundary/reveal/SCREEN.md) |
| 第 9 页 | 每一个奇方向都能独立作末端反号平均 | [局部核比较](../../research/free-exploration/2026-12-26-boundary/signs/PATCH_RATIO.md) · [更强的通量排序](../../research/free-exploration/2026-12-26-boundary/flux/README.md) |
| 第 10 至 11 页 | 低带、探针谱权和数值诊断的适用条件 | [极点](../../research/free-exploration/2026-12-26-boundary/pole/README.md) · [绕行谱权](../../research/free-exploration/2026-12-26-boundary/holonomy/WINDING.md) · [耗散](../../research/free-exploration/2026-12-26-boundary/signs/DISSIPATION.md) · [副本对照](../../research/free-exploration/2026-12-26-boundary/replica/README.md) |
| 附录 A | 用不同面数确定嵌入数，用总插入次数确定阶数 | [8,365 行](../../research/free-exploration/2026-12-26-gap/clusters.txt) · [完整重算输出](../../research/free-exploration/2026-12-26-gap/full.txt) |

PDF 内的仓库链接固定在[本文整理前的版本](https://github.com/IhreAugen/su2-excited-bootstrap-research-log/tree/1526b739adfcd759ad6ce26a150f8f085565f369)。本页相对链接随当前检出版本更新。

## 复算和编译

以下命令都从仓库根目录执行。算术部分只用 Python 标准库。随文脚本直接读取逐行有理上界，不导入原生成器。它用保留到六阶的平方项重组尾项预算，并核对附录 B 的比较常数。

```sh
set -e
P=paper/no-band-counting-2026-12-27
D=research/free-exploration/2026-12-26-gap
out=$(mktemp -d)
python3 -BS "$P/check_bounds.py" > "$out/checks.txt"
cmp "$out/checks.txt" "$P/checks.txt"
```

若要检查每一行如何生成，在同一终端继续执行。完整重算会比加总表格耗时。两次生成共用迹代数。单面 Haar 矩与四元数微分提供独立的样例检查。

```sh
python3 -BOS "$D/verify.py" --full > "$out/full.txt"
python3 -BOS "$D/crosscheck.py" >> "$out/full.txt"
cmp "$out/full.txt" "$D/full.txt"
```

输出中 `FAIL (expected)` 记录六阶主控在 0.223、0.25 的失败，以及另一项盒估计在 1 的失败。第 10 至 11 页所引各独立项目的复算入口见[总复现说明](../../REPLAY.md)。

在同一终端运行下列命令另存 PDF。本文使用 Tectonic 0.17 和 macOS 的宋体、苹方编译。源码也提供 Noto Serif CJK SC 和 Noto Sans CJK SC 字体选项。不同字体可能改变分页。

```sh
tectonic --outdir "$out" "$P/manuscript.tex"
```
