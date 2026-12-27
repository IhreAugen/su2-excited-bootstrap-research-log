"""All-time obstruction for the specified large-box Rayleigh spans.
The small trace is left untruncated throughout.
"""

from fractions import Fraction as Q
from functools import cache
from math import lcm
import csv
import sys

from seventh import cube, HERE, guard
from inputs5 import small

sys.path.insert(0, str(HERE.parent / "ratios"))
from check import exponential, SCALE  # noqa: E402


@cache
def boxes(tag):
    if tag in ("A6-B6", "A6-B7"):
        return small_box(), 6, cube(3), int(tag[-1]), Q(2, 3), Q(3, 2), Q(3, 2), 9, Q(".008145")
    guard(tag == "B7-C7", tag)
    return cube(3), 7, cube(4), 7, Q(81, 192), Q(256, 81), Q(9, 4), 27, Q(".0039")


@cache
def small_box():
    return small()


def bilinear(vals, v):
    return sum(x * y * vals[i, j] for i, x in enumerate(v) for j, y in enumerate(v))


def charge(box, v, r):
    _, g, h, w = box
    d = bilinear(g, v)
    guard(d > 0, "norm")
    return (r * bilinear(w, v) - bilinear(h, v)) / d


def positive(box, k, r, c):
    """Check all leading minors by exact fraction-free elimination."""
    _, N, H, W = box
    a = [[H[i, j] - r * W[i, j] + c * N[i, j] for j in range(k + 1)] for i in range(k + 1)]
    den = lcm(*(t.denominator for row in a for t in row))
    u = [[int(t * den) for t in row] for row in a]
    old = 1
    for i in range(k + 1):
        p = u[i][i]
        guard(p > 0, ("large trial", r, i))
        for j in range(i + 1, k + 1):
            for m in range(j, k + 1):
                v, z = divmod(p * u[j][m] - u[i][j] * u[i][m], old)
                guard(not z, "division")
                u[j][m] = v
        old = p


def window(tag, d, r, s, v):
    A, k, B, m, rho, *_ = boxes(tag)
    guard(0 < r <= s <= 1 and len(v) == k + 1 and v[0] > 0 and d > 0, "domain")
    for z in {r, s}:
        u = (charge(A, v, z) - d) / rho
        positive(B, m, z, u)


def log_lower(a):
    """Lower bound log(a), a >= 1, by positive series after powers of 2."""
    guard(a >= 1, "log")
    n = 0
    while a >= 2:
        a /= 2
        n += 1

    def series(z):
        return 2 * sum(z**i / i for i in range(1, 30, 2))

    return n * series(Q(1, 3)) + series((a - 1) / (a + 1))


def limits(tag, d):
    *_, factor, g, M, cap = boxes(tag)
    v = d / g
    guard(0 < v < 1, "tangent")
    # For gT < 9/2 use monotonicity of the normalized heat trace.
    early = log_lower(1 + M * Q(exponential(Q(9, 2))[0], SCALE))
    late = v * log_lower(M / v) + (1 - v) * log_lower(1 / (1 - v))
    out = factor * min(early, late)
    guard(out > cap, ("threshold", tag, float(out)))
    return out


def records():
    with (HERE / "spans.csv").open() as f:
        for tag, start, d in list(csv.reader(f))[1:]:
            yield tag, Q(start), Q(d)


def read():
    with (HERE / "windows.csv").open() as f:
        return list(csv.reader(f))


def verify():
    rows = iter(read())
    print("comparison lower_R defect witnesses cost_floor_x1e9")
    for tag, start, d in records():
        r = start
        count = 0
        while True:
            key, lo, hi, *vect = next(rows)
            a, b = Q(lo), Q(hi)
            guard(key == tag and a == r and (a < b or a == 1), "coverage")
            window(tag, d, a, b, list(map(int, vect)))
            count += 1
            if b == 1:
                break
            r = b
        print(tag, start, d, count, limits(tag, d) * 10**9 // 1, flush=True)
    guard(next(rows, None) is None, "extra rows")


if __name__ == "__main__":
    verify()
