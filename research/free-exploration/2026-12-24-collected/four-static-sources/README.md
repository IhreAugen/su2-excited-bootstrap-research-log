# 四静态源的矩形推广

本包对应《矩形四静态源的强耦合展开》。使用 H/κ = Σ_e C_e − r Σ_p Tr U_p /2，每面一次。d=2 或 3，周期边长 L 至少为 6，1 ≤ m ≤ n < L/2，基本表示外荷，无动力学物质。

- SU2-four-sources.md 为可编辑正文。第 2–3 页给文献链接及未逐式核对的优先权风险。
- SU2-four-sources.tex 是带示意图的独立排版稿，使用 XeLaTeX、Noto Serif CJK SC、Noto Sans CJK SC 和 DejaVu Sans Mono。
- rectangles.py 复算整面跃迁系数、直带积分、1×2 独立四阶微扰、正核最大本征值和保守的符号区间。
- shells.py 比较几何穷举和第一激发层的解析分类。程序在足够大的无绕行格图上做有限检查。
- checks.txt 与 shells.txt 为运行输出。谱界中的小数展示只供阅读，判据使用有理数。

## 运行

在解压目录使用 Python 3.10 或更新版本，无第三方依赖。

~~~sh
python3 rectangles.py
python3 shells.py
~~~

## 单独计算

~~~python
from rectangles import B, area, signed_leading, safe_r

print(area(2, 3))       # 指定较低自由能处的非对角系数，不是能隙
print(B(3))             # 直带正系数
print(signed_leading(3, 3))   # 2V2 - V4 的正首项 (阶数, 系数)
print(2 * area(3, 3))         # 正方形内部劈裂的九阶系数
print(float(safe_r(3, 3, split=True)))  # 充分端点，仅作显示
~~~

area(m,n) 枚举 2^(mn) 个子集并保留中间量，请先在小矩形使用。B(n) 使用积分算符递推，不枚举整个面积。B_by_events(n) 只用于小 n 的交叉检查。不要把强耦合首阶系数比的极限解释成固定耦合下的精确物理关联长度。

程序检查有限的恒等式、计数与数值，不认证完整算符证明或文献优先权。
