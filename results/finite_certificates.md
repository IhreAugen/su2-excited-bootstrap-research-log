# 有限证书汇总账本

[解释与计算规模](../docs/RESULTS.md) · [准确分数 JSON](finite_certificates.json)

小数仅用于阅读，认证值以 JSON 中的准确分数为准。二维完整矩阵和三维受限对偶分开标记。

| ID | 空间维数 | L | r | N | Lambda | 计算类型 | 结果 |
| --- | ---: | ---: | --- | ---: | --- | --- | --- |
| P2-1 | 2 | 2 | 1/200 | 1 | 3/2 | 完整 63 维物理矩阵 | 正下界 |
| R3-new-1 | 3 | 6 | 1/2500 | 6 | 4 | 2变量/3标量受限对偶 | 正下界 |
| R3-new-2 | 3 | 6 | 1/1800 | 6 | 4 | 2变量/3标量受限对偶 | 正下界 |
| R3-old-1 | 3 | 6 | 1/5000 | 6 | 4 | 2变量/3标量受限对偶 | 正下界 |
| R3-old-2 | 3 | 7 | 1/2380 | 6 | 4 | 2变量/3标量受限对偶 | 正下界 |
| R3-old-3 | 3 | 6 | 1/64 | 7 | 4 | 2变量/3标量受限对偶 | 未得正下界 |
| R3-old-4 | 3 | 8 | 1/64 | 7 | 4 | 2变量/3标量受限对偶 | 未得正下界 |
| R3-initial-1 | 3 | 6 | 1/500 | 6 | 4 | 固定参数见证（旧投影预算） | 正下界 |
| R3-initial-2 | 3 | 7 | 1/500 | 7 | 4 | 固定参数见证（旧投影预算） | 正下界 |
| R3-initial-3 | 3 | 6 | 1/280 | 7 | 4 | 固定参数见证（旧投影预算） | 未得正下界 |
| R3-initial-4 | 3 | 7 | 1/400 | 7 | 4 | 固定参数见证（旧投影预算） | 未得正下界 |
| R3-initial-5 | 3 | 6 | 1/280 | 7 | 4 | 固定参数见证（改进投影预算） | 正下界 |
| R3-initial-6 | 3 | 7 | 1/400 | 7 | 4 | 固定参数见证（改进投影预算） | 正下界 |
| R3-initial-7 | 3 | 6 | 1/200 | 7 | 4 | 固定参数见证（改进投影预算） | 正下界 |
| R3-initial-8 | 3 | 7 | 1/200 | 7 | 4 | 固定参数见证（改进投影预算） | 正下界 |
| R3-initial-9 | 3 | 6 | 1/100 | 7 | 4 | 固定参数见证（改进投影预算） | 正下界 |

## 总能与误差预算

| ID | s_A | ell_A | U | epsilon_0 | epsilon_1 | d_0 | B_L |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P2-1 | 1.49997604370 | -0.0000121307373047 | -0.00000833331018525 | 0.000202039965819 | 0.00605197790094 | 0.000205837392938 | 1.49373869245 |
| R3-new-1 | 2.98710526365 | -0.00004608 | -0.00000863999997435 | 2.49322364575E-25 | 3.80446387486E-15 | 0.0000374400000257 | 2.98712254365 |
| R3-new-2 | 2.98203755342 | -0.0000888888888889 | -0.0000166666665710 | 3.45224226836E-24 | 1.96621489846E-14 | 0.0000722222223179 | 2.98207088676 |
| R3-old-1 | 2.99357663727 | -0.00001152 | -0.00000215999999840 | 9.73915486621E-28 | 1.18889496082E-16 | 0.00000936000000160 | 2.99358095727 |
| R3-old-2 | 2.98638562288 | -0.0000807381776240 | -0.0000151384082547 | 5.86821502349E-25 | 7.72590016080E-15 | 0.0000655997693693 | 2.98641589969 |
| R3-old-3 | -0.140625119209 | -0.0703125 | -0.0131833454790 | 4.22368514565E-15 | 1.35161710787E-9 | 0.0571291545210 | -0.114258429603 |
| R3-old-4 | -0.333333452543 | -0.166666666667 | -0.0312473711176 | 1.00116981230E-14 | 3.20383314457E-9 | 0.135419295549 | -0.270838713511 |
| R3-initial-1 | 2.65587331963 | -0.001152 | -0.000215999983163 | 9.73915486621E-20 | 1.18889497171E-11 | 0.000936000016837 | 2.65630531958 |
| R3-initial-2 | 0.919972923076 | -0.00182933333333 | -0.000342999971237 | 6.18616688724E-23 | 9.43960582311E-15 | 0.00148633336210 | 0.920658923019 |
| R3-initial-3 | -0.985545189830 | -0.00367346938776 | -0.000688775320382 | 7.19265152943E-21 | 1.92745979835E-13 | 0.00298469406737 | -0.984167639189 |
| R3-initial-4 | -5.69920588020 | -0.00285833333333 | -0.000535937425173 | 4.60905349794E-22 | 3.60092385222E-14 | 0.00232239590816 | -5.69813400534 |
| R3-initial-5 | 2.87659585036 | -0.00367346938776 | -0.000688775320382 | 7.19265152943E-21 | 1.92745979835E-13 | 0.00298469406737 | 2.87797340100 |
| R3-initial-6 | 2.91273404513 | -0.00285833333333 | -0.000535937425173 | 4.60905349794E-22 | 3.60092385222E-14 | 0.00232239590816 | 2.91380591998 |
| R3-initial-7 | 2.81124805875 | -0.0072 | -0.00134999917082 | 1.48607709751E-19 | 1.45128779421E-12 | 0.00585000082918 | 2.81394805709 |
| R3-initial-8 | 2.78096912708 | -0.0114333333333 | -0.00214374818938 | 2.35983539095E-19 | 2.30459126581E-12 | 0.00928958514395 | 2.78525662346 |
| R3-initial-9 | 2.29735886 | -0.0288 | -0.00539997696772 | 7.60871473923E-17 | 9.28824190793E-11 | 0.0234000230323 | 2.30815881384 |

## 原始来源

- P2-1: [legacy/full_backend/periodic.json](../legacy/full_backend/periodic.json)。
- R3-new-1: [legacy/stage15/core/finite_example.json](../legacy/stage15/core/finite_example.json)。
- R3-new-2: [legacy/stage15/core/finite_example.json](../legacy/stage15/core/finite_example.json)。
- R3-old-1: [legacy/infinite_su2/data/finite_examples.json](../legacy/infinite_su2/data/finite_examples.json)。
- R3-old-2: [legacy/infinite_su2/data/finite_examples.json](../legacy/infinite_su2/data/finite_examples.json)。
- R3-old-3: [legacy/infinite_su2/data/finite_examples.json](../legacy/infinite_su2/data/finite_examples.json)。
- R3-old-4: [legacy/infinite_su2/data/finite_examples.json](../legacy/infinite_su2/data/finite_examples.json)。
- R3-initial-1: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-2: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-3: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-4: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-5: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-6: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-7: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-8: [legacy/data/certificates.json](../legacy/data/certificates.json)。
- R3-initial-9: [legacy/data/certificates.json](../legacy/data/certificates.json)。

此表汇总所链接原始账本的16行。开放方格的装配基准、二维CLI粗二分日志、高阶未展开的尺寸计划和解析谱区间另保留在legacy中，不作为这里的额外完整周期实例。
