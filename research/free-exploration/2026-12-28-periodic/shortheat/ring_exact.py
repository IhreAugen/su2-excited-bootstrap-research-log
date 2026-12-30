"""Check the fixed-point run by rational interpolation through degree 39.
The interpolation is deliberately off the Haar interval; all arithmetic is exact.
"""

from fractions import Fraction as Q
from collections import Counter
from itertools import combinations_with_replacement
from math import comb, lcm, ceil
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

try:
    from math import sumprod
except ImportError:

    def sumprod(x, y):
        return sum(a * b for a, b in zip(x, y, strict=True))


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from check import SCALE, exponential, demand  # noqa: E402

SCALE_RING = 1 << 55


def rule():
    # t=Tr U has Catalan even moments. Interpolate in t^2 at 1^2,...,20^2.
    labels = range(1, 21)
    w = {}
    for a in labels:
        p = [1]
        d = 1
        for b in labels:
            if a != b:
                p = [i - b * b * j for i, j in zip([0] + p, p + [0])]
                d *= a * a - b * b
        w[a] = w[-a] = Q(
            sum(x * (comb(2 * j, j) // (j + 1)) for j, x in enumerate(p)), 2 * d
        )
    for k in range(40):
        d = 0 if k % 2 else comb(k, k // 2) // (k // 2 + 1)
        demand(sum(y * x**k for x, y in w.items()) == d, ("quadrature", k))
    scale = lcm(*(v.denominator for v in w.values()))
    return {x: int(a * scale) for x, a in w.items()}, scale


def take(raw, reference=None):
    data = {}
    corr = (
        reference if reference is not None else (HERE / "charge112.txt").read_text()
    ).splitlines()
    width = 0
    for s, ref in zip(raw.splitlines(), corr, strict=True):
        a, b, c, d, n, x, y, X, Y = map(int, s.split())
        *base, u, v = map(int, ref.split())
        demand(base == [a, b, c, d, n], ref)
        for lo, hi, g in [(x, X, u), (y, Y, v)]:
            demand(
                0
                <= lo * 10**17
                <= (g - 1) * SCALE_RING
                < g * SCALE_RING
                <= hi * 10**17,
                ("bracket", ref),
            )
            width = max(width, hi - lo)
        data[a, b, c, d] = (X, Y)
    demand(len(data) == 1162, "representatives")
    print(
        "PASS all fixed-point enclosures", 2 * len(data), "maximum width / 2^55", width
    )
    return data


def opposite(D):
    # A square is an unordered pair of unordered pairs of opposite vertices.
    size = max(max(k) for k in D) + 1
    demand(3 * (size - 1) <= 39, "degree")
    nodes, scale = rule()
    V = {}
    for u in nodes:
        p = [1, u]
        for _ in range(size - 2):
            p.append(u * p[-1] - p[-2])
        V[u] = p
    idx = list(combinations_with_replacement(range(size), 2))
    weights = []
    basis = []
    for x, y in combinations_with_replacement(nodes, 2):
        weights.append(nodes[x] * nodes[y] * (1 if x == y else 2))
        basis.append(
            [V[x][i] * V[y][j] + (V[x][j] * V[y][i] if i != j else 0) for i, j in idx]
        )
    middle = {}
    for (a, b, c, d), v in D.items():
        i, j = sorted((a, c)), sorted((b, d))
        key = tuple(i), tuple(j)
        demand(key not in middle, "orbit")
        middle[key] = middle[key[::-1]] = v
    out = []
    for kind in [0, 1]:
        cols = [[middle.get((i, j), (0, 0))[kind] for i in idx] for j in idx]
        bi = [
            sum((1 if i[0] == i[1] else 2) * v * v for i, v in zip(idx, y))
            * (1 if j[0] == j[1] else 2)
            for j, y in zip(idx, cols)
        ]
        two = Q(sum(bi), SCALE_RING**2)
        val = 0
        for j, row in enumerate(basis):
            a = [sumprod(row, b) for b in cols]
            # Factor two for an unordered pair of distinct pairs.
            val += weights[j] * (
                weights[j] * sumprod(a, row) ** 3
                + 2 * sum(weights[i] * sumprod(a, basis[i]) ** 3 for i in range(j))
            )
        three = Q(val, SCALE_RING**3 * scale**4)
        demand(three > 0 and two**3 < three**2, ("positive comparison", kind))
        print("ring", kind, "ceil x1e12", ceil(10**12 * two), ceil(10**12 * three))
        out.append(three)
    return out


def dual():
    # Dual-spin walls crossed by the 54 oriented positive links.
    star = [0] * 18
    seam = [0] * 3
    for i in range(18):
        for d, (step, n) in enumerate([(9, 2), (3, 3), (1, 3)]):
            b = 1 << (3 * i + d)
            j = i + step
            if (i // step + 1) % n == 0:
                seam[d] |= b
                j -= n * step
            star[i] |= b
            star[j] |= b
    basis = star[1:] + seam
    mask = 0
    c = Counter([0])
    for i in range(1, 2**20):
        mask ^= basis[(i & -i).bit_length() - 1]
        c[mask.bit_count()] += 1
    demand(c[0] == 1 and sum(c.values()) == 2**20, "dual")
    return c


def exp_up(t):
    t = Q(t)
    if t >= 0:
        return Q(SCALE, exponential(t)[0])
    return Q(exponential(-t)[1], SCALE)


def errors(t=Q(3, 2)):
    # Split into pairs first, unlike the one-edge iteration in ring.py.
    def q(x):
        return x * (x + 2)

    p = Counter()
    for a in range(10):
        for b in range(10):
            p[q(a) + q(b)] += (a + 1) ** 2 * (b + 1) ** 2
    e = sum(
        i * j * exp_up(-t * (r + s) / 4)
        for r, i in p.items()
        for s, j in p.items()
        if r + s > 112
    )
    z = sum((a + 1) ** 2 * exp_up(-t * q(a) / 4) for a in range(10))
    v = 121 * exp_up(-t * 30) / (1 - Q(144, 121) * exp_up(-t * 23 / 4))
    rem = e + (z + v) ** 4 - z**4
    delta = rem * (3 + 4 * exp_up(t * Q(22, 3)) + exp_up(t * Q(28, 3))) / 8
    print("tail ceil x1e14", ceil(delta * 10**14))
    demand(delta < Q("1.873e-6"), "remainder")
    return delta


def check_thermal(cube):
    t = Q(3, 2)
    d = errors()
    C, S = Q("1.38538216"), Q("0.85242024")
    for k, cap in enumerate([C, S]):
        demand(cap**4 > d and (cap**4 - d) ** 3 > cube[k], "fourth-root comparison")
    full = sum(n * C ** (54 - m) * S**m for m, n in dual().items())
    rel = full * exp_up(-Q("4.47") * t)
    limit = Q("13.686")
    demand(rel * exp_up(-limit) < 1, "log")
    print("relative ceiling", ceil(rel), "log <", limit)
    table = [
        list(map(int, r.split()))
        for r in (HERE.parent / "trace60/flux60.txt").read_text().splitlines()
    ]
    for a, b, r, i, j in [
        ("5", "7.2", 18000, 56, 58),
        ("5.25", "6.72", 9070, 55, 57),
        ("5.5", "6.3", 4990, 53, 55),
        ("5.75", "5.93", 2950, 52, 54),
        ("5.85", "5.80", 2430, 51, 53),
        ("6", "5.60", 1850, 51, 52),
    ]:
        T, E, M = Q(a), Q(b), r * 10**6
        risk = exp_up(limit - (T - t) * E)
        p = T / t
        u, v = p.numerator, p.denominator
        cost = Q((u - v) ** (u - v) * v**v, u**u * M ** (u - v)) * exp_up(limit) ** u
        demand(risk < Q("1e-5") and cost < Q("1e-5") ** v, ("thermal", a))
        for high, cut in [(1, i), (0, j)]:

            def count(q):
                return sum(n for e, _, f, n in table if e < q and f <= high)

            demand(count(cut - 1) < M <= count(cut), ("cut", a, high))
        print(
            "T",
            a,
            "energy",
            b,
            "ceil x1e12",
            ceil(risk * 10**12),
            "rank",
            M,
            "first q",
            i,
            j,
        )
    demand(Q(exponential((5 - t) * Q("7.19") - limit)[0], SCALE) > Q("1e-5"), "control")
    demand(
        Q(SCALE, exponential(limit)[1]) * Q(exponential((6 - t) * Q("5.59"))[0], SCALE)
        > Q("1e-5"),
        "control",
    )
    print("PASS; controls 7.19 and 5.59 fail this log budget")


def main():
    import os
    import shlex

    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "ring_check")
        subprocess.run(
            [
                *shlex.split(os.getenv("CXX", "c++")),
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                str(HERE / "ring_fixed.cpp"),
                "-o",
                binary,
            ],
            check=True,
        )
        raw = subprocess.check_output([binary], text=True)
    check_thermal(opposite(take(raw)))


if __name__ == "__main__":
    main()
