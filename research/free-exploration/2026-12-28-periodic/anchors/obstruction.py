"""Obstructions for two different hypotheses on the initial cube, all time scales."""

from criterion import HERE, Q, paths, need
from combined import inputs
from restriction import positive, charge
from check import SCALE, exponential
from functools import cache
import csv
import sys

MAX = Q(".00879")
X = Q("4.729")
LATE = Q(".001645")
EARLY = Q(".00104")


def cases():
    yield "late", 6, Q(".695"), LATE
    yield "late", 7, Q(".793"), LATE
    yield "early", 6, Q(".665"), EARLY
    yield "early", 7, Q(".758"), EARLY
    yield "point", 6, Q(1), Q(".05329")
    yield "point", 7, Q(1), Q(".017925")


def prove_window(k, d, a, b, v):
    A, _, B = inputs()
    need(0 < a <= b <= 1 and len(v) == 8 and v[0] > 0, "input")
    for r in {a, b}:
        c = (charge(A, v, r) - d) * Q(3, 2)
        positive(B, k, r, c)


def choose(dst, *, specs=cases):
    """Midpoint eigenvectors only suggest rational witnesses."""
    from scipy.linalg import eigh
    import numpy as np

    A = inputs()[0]
    N, H, W = [np.array([[float(g[i, j]) for j in range(8)] for i in range(8)]) for g in A[1:]]

    def solve(name, k, d, a, b):
        m = (a + b) / 2
        _, vec = eigh(H - float(m) * W, N, subset_by_index=[0, 0])
        v = [round(float(x) / float(vec[0, 0]) * 10**9) for x in vec[:, 0]]
        try:
            prove_window(k, d, a, b, v)
        except ValueError:
            if b - a < Q(1, 10**7):
                raise
            solve(name, k, d, a, m)
            solve(name, k, d, m, b)
            return
        writer.writerow([name, k, a, b, *v])

    with open(dst, "x") as f:
        writer = csv.writer(f, lineterminator="\n")
        for name, k, a, d in specs():
            print("select", name, k, a, d, flush=True)
            solve(name, k, d, a, Q(1))


@cache
def low(t):
    return Q(exponential(t)[0], SCALE)


def late(d):
    u = 2 * MAX / (3 * d)
    # 27 exp(-9t/4) lower bound at max(t,2).
    a = 27 * low(Q(9, 4) * max(u, Q(2))) - Q(exponential(X)[1], SCALE)
    need(a > 0, "late")
    return a


def early():
    d = EARLY
    a = Q(".839")
    need(a < 3 * d * X / (2 * MAX) and 2 * MAX / (3 * d) < 6, "grid domain")
    # Two long axes, each with a 2 by 3 transverse grid.
    long_lines = 2 * (2 * 3)
    values = []
    for n in range(3000):
        u = Q(n, 500)
        v = u + Q(1, 500)
        w = max(low(3 * v / 2), 9 * low(Q(3, 2) * max(v, Q(3))))
        w += max(2 * low(9 * v / 4), long_lines * low(Q(9, 4) * max(v, Q(2))))
        z = Q(3, 2) * (d * u + w) - Q(exponential(a * u)[1], SCALE)
        need(z > 0, "cell", n)
        values.append(z)
    return min(values), values.index(min(values))


def verify():
    need(all(Q(p["start"]) >= X and Q(p["budget"]) <= MAX for p in paths()), "path range")
    m, i = early()
    print("early 3000 cells floor_x1e12 worst", m * 10**12 // 1, i)
    print("late floor_x1e12", late(LATE) * 10**12 // 1)
    print("mode order start defect windows")
    with (HERE / "vectors.csv").open() as f:
        src = csv.reader(f)
        for name, k, begin, d in cases():
            a = begin
            size = 0
            while True:
                tag, j, left, right, *v = next(src)
                b = Q(right)
                need(name == tag and k == int(j) and a == Q(left) and (a < b or a == 1), "coverage")
                prove_window(k, d, a, b, list(map(int, v)))
                size += 1
                a = b
                if b == 1:
                    break
            print(name, k, begin, d, size, flush=True)
        need(next(src, None) is None, "end")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        choose(sys.argv[1])
    else:
        verify()
