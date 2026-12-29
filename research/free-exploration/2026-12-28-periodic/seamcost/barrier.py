"""Affine pressure tests. One A vector for the whole interval and all three signs.

The vector coordinates refer to the wave basis *of that sign*. The leading
minors of the upper bound for the optimized B Ritz space must all be positive.
"""

from costs import HERE, Q, AVERAGE, COST, check, need
import sys
from functools import cache
from math import lcm
from pathlib import Path
import argparse
import csv

sys.path.insert(0, str(HERE.parent / "twist"))
from pressure import signed  # noqa: E402

SPECS = {
    7: ("0.768", "0.831", "0.834", "0.846", "0.825", "0.918", "0.026888"),
    8: ("0.839", "0.9115", "0.9145", "0.9285", "0.8995", "0.999", "0.0107275"),
}
P = Q(3, 2)


def windows(n):
    *limits, point = SPECS[n]
    if n == 8:
        from eleven import COST8

        budget = COST8
    else:
        budget = COST
    for cut, start in zip(budget, limits, strict=True):
        yield cut, Q(start), budget[cut]
    yield "point", Q(1), Q(point)


@cache
def boxes(n):
    if n == 8:
        sys.path.insert(0, str(HERE.parent / "eighth"))
        from moments8 import inputs

        trial = [inputs(n, j) for j in range(3)]
        return [v[0] for v in trial], trial[0][2]
    need(n == 7, "degree")
    group = [signed(j) for j in range(3)]
    return [row[0] for row in group], group[0][2]


def charge(v, box):
    # Return electric and magnetic means, both divided by the norm.
    def form(M):
        return sum(x * y * M[i, j] for i, x in enumerate(v) for j, y in enumerate(v))

    _, N, h, W = box
    norm = form(N)
    need(norm > 0, "trial norm")
    return form(h) / norm, form(W) / norm


def pivots(a):
    # Symmetric fraction-free elimination. Store and update the upper triangle.
    size = len(a)
    den = lcm(*(v.denominator for row in a for v in row))
    u = [[int(t * den) for t in row] for row in a]
    old = 1
    for i in range(size):
        t = u[i][i]
        if t <= 0:
            return False
        for j in range(i + 1, size):
            for k in range(j, size):
                v, rem = divmod(t * u[j][k] - u[i][j] * u[i][k], old)
                need(rem == 0, "nonintegral pivot")
                u[j][k] = v
        old = t
    return True


def valid(n, name, left, right, d, v):
    A, (_, N, h, W) = boxes(n)
    need(len(v) == n + 1 and v[0] > 0 and 0 < left <= right <= 1, "cell")
    both = name in ("common", "separate")
    energy = [charge(v, g) for g in (A if both else A[:1])]
    for r in sorted({left, right}):
        vals = [P * (r * mag - el) for el, mag in energy]
        target = vals[0] - d
        if both:
            target = min(target, (sum(vals) + vals[1]) / 4 - AVERAGE)
        a = [[h[i, j] - r * W[i, j] + target * N[i, j] for j in range(n + 1)] for i in range(n + 1)]
        if not pivots(a):
            return False
    return True


def replay(n, path):
    with path.open() as f:
        rows = csv.reader(f)
        for name, start, d in windows(n):
            a = start
            num = 0
            while True:
                key, l, h, *v = next(rows)
                b = Q(h)
                need(
                    name == key and Q(l) == a and ((a < b <= 1) or (name == "point" and b == 1)),
                    "coverage",
                )
                need(valid(n, name, a, b, d, list(map(int, v))), "Ritz", n, name, a, b)
                num += 1
                if b == 1:
                    break
                a = b
            print(n, name, "start", start, "d", d, "pieces", num, flush=True)
        need(next(rows, None) is None, "trailing vectors")


def select(n, path):
    # Floating vectors are proposals only. Each accepted test is checked again.
    from scipy.linalg import eigh
    import numpy as np

    A = boxes(n)[0][0]
    N, h, W = [
        np.array([[float(g[i, j]) for j in range(n + 1)] for i in range(n + 1)]) for g in A[1:]
    ]

    def solve(name, left, right, d):
        mid = (left + right) / 2
        _, u = eigh(h - float(mid) * W, N, subset_by_index=[0, 0])
        v = [round(float(x) / float(u[0, 0]) * 10**10) for x in u[:, 0]]
        if valid(n, name, left, right, d, v):
            writer.writerow([name, left, right, *v])
        else:
            need(right - left > Q(1, 10**7), "design", name, left, d)
            solve(name, left, mid, d)
            solve(name, mid, right, d)

    with path.open("x") as f:
        writer = csv.writer(f, lineterminator="\n")
        for name, start, d in windows(n):
            solve(name, start, Q(1), d)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("degree", type=int, choices=tuple(SPECS))
    ap.add_argument("--design", type=Path)
    opt = ap.parse_args()
    check()
    if opt.degree == 8:
        from eleven import scalar

        scalar()
    if opt.design:
        select(opt.degree, opt.design)
    replay(opt.degree, opt.design or HERE / f"vectors{opt.degree}.csv")
