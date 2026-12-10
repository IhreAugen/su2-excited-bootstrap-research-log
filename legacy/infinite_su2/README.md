# 无限格点 SU(2) 谱证书的复现

解压至独立目录，保持以下相对路径。先读本目录的《研究报告.md》。Python 3.11 或 3.12，主要验证仅用标准库，Linux 的逐进程资源记录使用 wait4。支持的强耦合范围是有理 0 < r ≤ 1/64。所有能量均除以 κ。

从解压根目录执行：

```sh
python -O -B -S infinite_su2/certify.py --r 1/5000 --epsilon 1/100000000 --plan-L 6
python -O -B -S infinite_su2/certify.py --r 1/64 --epsilon 1/8 --plan-L 6
python -O -B -S infinite_su2/certificate.py --check infinite_su2/data/gap_intervals.json
python -O -B -S infinite_su2/check_independent.py
python -O -B -S linked_supplement/gap_oracle.py --r 1/5000 --epsilon 1/2500 --max-stage 1
python -O -B -S full_backend/independent.py
python -B -S infinite_su2/reproduce.py --include-negative
python -B -S infinite_su2/reproduce.py --normal
```

- `certify.py` 是统一入口。先试显式的全体积上下界，再按需进入通用连通 Schur 搜索。通用搜索自动分配真空总能预算并输出原 Ky Fan 下界；`--plan-L` 另生成该体积成员的规模和尾界。加 `--max-stage` 可约束通用枚举并允许以退出码 2 返回未完成。给定精度若要实际展开庞大全矩阵，另有 `full_backend/run_torus.py`，默认有显式规模预检。
- `infinite_su2/data/` 保存可重算的全体积常数、五个无限格点区间、四个三维周期成员的精确账本及两组精度请求。`infinite_su2/logs/` 包含独立复现和资源数据。
- `flow_supplement/` 保存周期极限、谱流、完整第一带隔离、尺寸收敛模的推导和有理验证。先读 wide_band.md，再读 spectral_flow.md；后者前半以更大的带宽推导较窄耦合区间，扩大到 1/64 的替换在前者说明。
- `wavepacket_supplement/` 保存裸方格谱重证明、复轮廓和质量下界的精算。旧阈值 1700000、1/4400 与新阈值 1686000、1/4040 的证书均保留。
- `linked_supplement/`、`oracle_supplement/` 保存一般四元数连通系数生成器、动量覆盖/绕数搜索、终止证明、实跑与限额退出。`full_backend/` 保存可运算的稠密物理矩阵后端、二维周期原矩阵及显式有理秩一对偶、两套基底验证。此后端涵盖每个给定有限标签，规模预算可调。
- 根目录的旧版 ZIP 按原字节保留。其报告和源码给出 Fourier 代数 Gauss 范数、二阶返回、有限窗及全系统秩一对偶的早期推导。顶层 manifest.json 列出各文件的 SHA-256；两次复现脚本会重写本地日志中的运行时间。
