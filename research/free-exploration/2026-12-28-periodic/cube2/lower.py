"""A volume-independent improvement from isolated cycles in the classical trial measure."""

from pathlib import Path
from fractions import Fraction as Q
import sys
from math import ceil

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE / "face"))
from local import trial, residual, weight, guard  # noqa: E402


def bound():
    b = weight()
    p, d = residual(trial())
    guard(b[0] == 1 and min(b) > 0, "coefficients")
    for spin in (1, 2):
        for j in range(len(b) + spin):
            c = sum(b[abs(j - spin) : j + spin + 1 : 2])
            guard(c >= b[spin] * (b[j] if j < len(b) else 0), "restored characters")
    a = (b[1] / 2) ** 4 * b[1] ** 2
    z = (b[2] / 3) ** 4 * b[2] ** 2
    h = (b[1] / 2) ** 6 * (b[1] ** 2 / 2) ** 2
    # Dual coefficients for expected electric cost per crossing edge.
    det = (1 + 9 * (a + z)) * (1 + 31 * h) - 288 * h * (a + z)
    X = ((6 * a + 16 * z) * (1 + 31 * h) - 12 * (a + z) * 18 * h) / det
    Y = ((1 + 9 * (a + z)) * 18 * h - 24 * h * (6 * a + 16 * z)) / det
    x1, x2, y = 6 - 9 * X - 12 * Y, 16 - 9 * X - 12 * Y, 18 - 24 * X - 31 * Y
    guard(min(x1, x2, y) > 0 and X == a * x1 + z * x2 and Y == h * y, "dual")
    guard(6 * X + Q(17, 2) * Y <= 3, "unused occupied edges")
    return (p, d, b[1], a, z, h, X + Y, p - d + (X + Y) / 4)


if __name__ == "__main__":
    for key, y in zip(
        "p residual b1 square1 square2 rectangle1 edge pressure".split(), bound(), strict=True
    ):
        print(key, "x1e15 in", y * 10**15 // 1, ceil(y * 10**15))
