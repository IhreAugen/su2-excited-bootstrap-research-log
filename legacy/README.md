# SU(2) 激发谱 Bootstrap 复核材料

这份 note 整理三空间维、固定格距、完整电表示和无外荷 Gauss 子空间中的当前结果。建议先读论文 PDF 的模型、主命题和证明依赖，再按编号逐项核查。source/ 保留可编辑的 LaTeX 源码，审计补篇和计算记录用于追踪关键步骤。

## 文件结构

本次交付包的根目录包含 note_20261119/ 和 archive/previous_research.zip。后者保留上一版证书、程序与更早原件，其 SHA-256 应为

    64ed24184b9ff6da99aabaa59ed07e13494ee9191dd42388685c8fa9fb45ba0e

note_20261119/source/note.tex 是论文编译入口。audit_foundations.md、audit_spectral.md 和 audit_tail_dual.md 记录本轮对解析证明及有限对偶的独立检查。dual_entries_rechecked.json 保存两个 L=6 受限对偶的准确重算，logs/note_additions.json 保存新 note 所用四项有限核算及本轮资源数据。

## 恢复研究目录并复算

从交付包的根目录执行以下命令。第一步恢复上一版目录，第二步继续恢复其中嵌套的原始模块。

    python3 -m zipfile -e archive/previous_research.zip .
    python3 stage15/restore.py
    python3 -O -B -S note_20261119/verify_dual_entries.py
    python3 -O -B -S note_20261119/verify_note_additions.py
    python3 -O -B -S stage15/replay.py

验证程序使用 Python 3.11 以上的标准库，资源记录适用于 Linux 或 macOS。关键检查使用显式异常，在优化模式下仍执行。stage15/replay.py 重放上一版的 20 项验证，原始日志也保留在旧包中。

verify_note_additions.py 仅导入旧独立验证器的 upper 函数，重算正轴比较源 r'=1/47 的范数预算、0≤z≤14/5 的全低区排除裕量、十二类四阶几何及其子簇减法、r=1/2500 的共享能窗宽。局部四阶振幅取自原准确计算文件；本程序另行枚举几何、复建重数与权重，再加入立方体贡献。全部结果以分数输出，日志中的十进制宽度是同一分数的准确有限小数。

verify_dual_entries.py 重建归一化试探能、电尾、两个分母和受限对偶最优值。这里的受限对偶有两个变量、三个标量不等式，其完整物理算符正性由 note 中的解析证明给出。高阶大体积表记录可生成的阶数与预算，尚未展开相应全矩阵和高阶试探能。

## 重新排版

在安装常规 TeX Live 或 MiKTeX 的环境，从 source/ 编译两次即可更新目录和交叉引用。

    cd note_20261119/source
    xelatex -interaction=nonstopmode -halt-on-error note.tex
    xelatex -interaction=nonstopmode -halt-on-error note.tex

源码使用 Noto Serif CJK SC、Noto Sans CJK SC、DejaVu Sans Mono 与 Latin Modern Math 字体。数学数据的复算不依赖排版环境。

## 复核范围

有限有理核算检验的是写明的系数、几何、阈值与误差预算。带根 Fourier 范数、完整补空间逆、物理谱与 GNS 的连接须结合正文证明逐行核查。附录的低能电矩推论由整个谱投影尾推出，给出固定区域上无界电能矩的一致可积性。连续极限需另外建立随格距变化的统一估计。

