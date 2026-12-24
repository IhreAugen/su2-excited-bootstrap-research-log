# SU(2)：固定方格支撑的多项式激发扩基

本包独立推导、复现并认证 `W,...,W^k` 的激发上界，空间支撑始终为同一个四边基本方格。所有代码与研究记录独立于原仓库。

**先读 [研究报告](REPORT.md)。** 公式、精度/规模数据、严格尾界、真空矩 SDP 接口及结论边界均在其中。

## 已实际完成

- 从源文档的归一化严格推出完整矩阵 `S_ij=m_(i+j)-m_i m_j`、`D_ij=ij(m_(i+j-2)-m_(i+j))`。
- 独立复现 `r=1` 单方格无限角色基模型。参考 gap 为 `3.1138638115063592323249339187492619192043510150470...`。
- 对 `N=8,12,16,24,32` 给出精确有理 Sturm / 无限尾比较证书。
- 对 `k=1,...,12` 给出真实无限模型的多项式 Ritz 区间和固定探针 gap 上界；同时控制真空向量误差、矩误差和数值舍入。
- 比较单项式/角色基条件数、矩误差条造成的平台和运行规模。
- 提供外部真空矩盒、任意有理 SDP 对偶的认证 API；带相关线性约束的适配器已实际运行。

完整格点真空 SDP 的新求解未在本包运行。`coupling_scan.csv` 中除 `r=1` 外是数值趋势实验，其状态列明确区分了这一点。无限单方格谱认证与无限空间格点结论不是同一件事。

## 最短复现路径

仅核验证书，无第三方依赖：

```bash
cd su2_polynomial_lab
python verify_results.py results/certificate.json
```

输出 `PASS`；核验五种截断、十二种次数、无限谱尾界、真空残差到矩盒及矩盒到激发上界。核验通常不到一秒。

重算全部数据和图：

```bash
python -m pip install -r requirements.txt
python reproduce.py --out results
python verify_results.py results/certificate.json
```

本次 Python 3.12 / NumPy 2.3.5 / SciPy 1.17 / mpmath 1.3 环境中，默认全流程约 29 秒；包含 180 位有理谱证书、90 位候选计算和图表。耗时是此次执行记录，不是普遍性能保证。若只要主实验，可加 `--skip-coupling-scan`。

外部矩接口示例：

```bash
python certify_export.py examples/moments_k3.json
python moment_cert.py --self-test
```

三次样例输出的向上舍入上界为 `3.11386627486972646580009882519454566`。替换为自己的**已认证**真空矩区间即可重复检查；独立矩点或求解器误差不能冒充真空矩区间。

## 文件说明

| 文件 | 作用 |
|---|---|
| `REPORT.md` | 结论、证明、实测结果、SDP 接入和成本分析 |
| `model.py` | 高精度候选计算、角色基转换、独立直接矩阵核对 |
| `spectral_cert.py` | 标准库精确有理无限谱/真空矩证书 |
| `moment_cert.py` | 精确矩盒、SDP 对偶、均值分支、Ritz 下包络核验 |
| `sparse_dual.py`, `sparse_dual_example.json` | 大变量数的稀疏 SDP 对偶验算；不生成全部稠密系数矩阵 |
| `reproduce.py` | 一键重算全部结果 |
| `verify_results.py` | 不运行本征求解器，独立重放全部有理证书 |
| `certify_export.py` | 核验外部矩或 SDP 对偶 JSON |
| `SDP_EXPORT.md` | 现有 SU(2) notebook 归一化与导出接口 |
| `spectral_notes.md`, `sdp_notes.md`, `theory_audit.md` | 分专题证明和审计 |
| `results/certificate.json` | 完整精确有理输入和证书 |
| `results/summary.json`, `results/verification.json` | 参数、版本、结果和实际核验输出 |
| `results/*scan.csv`, `results/truncation.csv`, `results/moment_uncertainty.csv` | 可独立作图/比较的数据 |
| `results/precision_cost.png`, `results/precision_cost.pdf` | 精度与成本图 |
| `PROVENANCE.json` | 源文档版本与核对范围 |

特别注意：`certify_moments(..., E1_lower=...)` 需要**绝对第一激发能量 E1 的下界**，不能传 `E1-E0` 的下界。`certify_ritz_lower_box` 给的是受限 Ritz 值下包络，不能单独解释为物理 gap 下界。
