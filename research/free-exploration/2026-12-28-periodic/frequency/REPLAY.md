# 频率证书的复现和失败记录

[结论](README.md) · [核范数](NORMS.md) · [谱误差证明](SPECTRUM.md)

## 两种运行范围

在本目录，以 Python 3.10 以上和 `python-flint==0.9.0` 运行。复算使用 3.13.8、单线程。安装了该库时可直接用 `python3 -BO replay.py --full`。也可用隔离环境

```sh
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py
uv run --isolated --no-project --with python-flint==0.9.0 python3 -BO replay.py --full
```

两条命令都要保留同一仓库里的 `../defect/`、`../belt.txt` 和早期的 `../../2026-12-26-boundary/bulk/front.py`。检查用显式异常，开启优化模式仍有效。

- [默认检查](replay.py)解包[系数表](quadratics.json.xz)，核对解压后的 SHA-256。然后重算有理区间、积分比较、三个时间差上的核、实频率相位、零频和负参数的二次型及拒绝样例。
- `--full` 先在空临时目录运行[生成程序](rational.py)，从球面热算子重建六组多项式，与解包后数据逐字节比较，再做默认检查。也可用 `python3 -BO rational.py 新路径.json` 留下未压缩文件。生成程序不读取归档系数。压缩用标准库 `lzma.compress(raw,preset=5)`。
- [首项和第二项的早期检查](../defect/README.md)另由 `python3 -BOS ../defect/replay.py --full` 完成。这里对小周期直接使用其已存档的有理分数。

系数表是 JSON 对象，键依次为 `U X Z G D C`。每项含分子、分母两个数组，按 $`z=\omega^2`$ 的升幂给有理数字符串。分母常数项为 1。[多项式次数和摘要](rational.txt) · [局部范数](gaps.txt) · [区间输出](certificate.txt) · [全部周期的常数](envelope.txt)。

## 哪些检查相互独立

[相位检查](phase.py)在实频率 $`\omega=2`$，直接对原始时间次序用两分量有理数做复积分。它与部分分式法共享原始事件展开。两种积分的[两个分数](phase.txt)相等，直接积分虚部为零。

[二次型检查](crosscheck.py)在零频用早期一次多项式乘实指数的递推和双变量 Laplace 变换，核对全部六个数。又取非零参数 $`X=1/2`$，即 $`z=-1/4`$，直接作用两个 Gram 因子，并按六种外部次序分别求积，未用关于频率的多项式通分。另在三对测试指数上分别比较原始次序与三间隙积分。[全部相等](crosscheck.txt)。这些点值用于检错。整段证明用上面的有理恒等变换和区间多项式。

原始事件展开的符号另有[自旋投影检查](../defect/spin_check.py)。三间隙法与全格[压力差表](../periods/README.md)不共享能量递推。计算不对物理格点的自旋、面数或时间做离散化。

## 试探态的来源及失败

1. 未移位的 $`K^3 1`$ 给出正的 Rayleigh 下界，但在 $`[0,1/8]`$ 上用本法得到的振幅误差预算超过 $`10^{-3}`$，不能用于原点斜率。[拒绝记录](rejections.txt)由[该例及三个有极点的分母和错误存档](rejections.py)重新生成。
2. 为选试探多项式，对[同谱 Gram 核](NORMS.md)乘 $`9+z`$，在 $`[0,15]`$ 作 120 段、每段八点 Gauss–Legendre 求积。对四个频率的第二至第四个本征值各取小数点后八位，拟合二次分子、一次分母。可选的 `python3 -B selection.py` 使用 NumPy，存档用 2.4.6。[数值记录](selection.txt)只决定试探因子。精确重建及谱余量证明不读此文件，也不引用离散本征值的正确性。
3. 首次全局通分把长多项式的乘积反复保存在内存，试跑约 900 MB 时主动中断。改成延迟乘左模态，先以共同分母相加，再以两两合并复核，两个版本的多项式全部一致。最终[分组求和](rational.py)每次只展开一个左模态的内层乘积。它只改有理求和顺序。一次独立生成峰值约 480 MB。
4. 首轮证书打印对 `fmpq` 直接用整除触发类型错误，改为分子分母分别转整数后取整。拒绝测试初版导入了上一级研究中同名的 `replay`，现优先查找本目录。两处都在修复后全量重跑。
