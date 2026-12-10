# 上传与后续维护

建议仓库名：`su2-excited-bootstrap-research-log`。

## 上传内容

解压发布包后，进入同名目录。该目录中的 `README.md`、`RESEARCH_PLAN.md`、`HISTORY.md`、`REPLAY.md`、`docs/`、`research/`、`results/`、`reproduce/`、`legacy/`、`paper/`、`archive/` 和 `logs/` 应作为仓库根内容上传。把 ZIP 本身作为单个文件上传，GitHub 不会自动展开其中的研究文档。

在 GitHub 创建仓库后，可用 GitHub Desktop 将这个目录添加为本地仓库并发布；也可以按新仓库页面给出的 Git 命令上传。包内没有 `.git` 元数据，没有替用户创建远程仓库或选择公开许可。

建议描述：

> Fixed-spacing SU(2) Hamiltonian spectral bootstrap: exact finite certificates, strong-coupling proof notes, and reproducible gap bounds.

## 首次检查

1. README 首项应打开 `RESEARCH_PLAN.md`。
2. 研究总览应能跳到准确参数表、证明状态和复跑说明。
3. 数学块使用 GitHub 支持的 `math` fenced code block；公式不放在普通文本代码块中。
4. 原始研究稿保留在 `legacy/`，原 ZIP 在 `archive/`；当前状态由顶层文档说明。
5. 上传前在根目录运行 `python -O -B -S reproduce/verify_all.py`。

数学语法依据 [GitHub 官方数学表达式说明](https://docs.github.com/en/get-started/writing-on-github/working-with-advanced-formatting/writing-mathematical-expressions)。本轮完成本地语法和相对链接检查；上传后的页面状态由实际 GitHub 渲染决定。

## 每次研究更新

新建 `research/YYYY-MM-DD-主题.md`，说明动机、推导、输入、结果、失败位置和适用范围。然后同步更新 `RESEARCH_PLAN.md` 的日期、当前结论和下一步，在 `HISTORY.md` 追加历史入口，更新准确数据及复跑记录。若修改已有论证，应注明受影响的命题、常数和参数域。

发布包保留成功和失败结果。数值候选升级为证书时，应附对偶、精确或区间核验以及未测试方向的排除依据。
