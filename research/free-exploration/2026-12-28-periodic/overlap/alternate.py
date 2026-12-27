"""An alternate finite-box verification.
Reads the second word output, forms a direct exponential, solves for each
antidiagonal of W from the left and right wave equations, and tests polynomial
signs by rational interval subdivision. No imports from the main proof code.
"""

from pathlib import Path
from fractions import Fraction as F
from math import comb
from flint import fmpq as Q, fmpq_poly as P, arb, ctx
import argparse
import csv
import json

BASE = Path(__file__).resolve().parent
ctx.prec = 320
r = P([0, 1])


def verify(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def exact(v):
    x = F(v)
    return Q(x.numerator, x.denominator)


def final_pressure(L):
    """Only p14 is an upstream algebraic input when the overlap stops at 13."""
    with (BASE.parents[1] / "2026-12-26-boundary" / "bulk" / "fourteen" / "energy.csv").open() as f:
        x = next(exact(row["P"]) for row in csv.DictReader(f) if row["kind"] == "all")
    with (BASE.parent / "periods" / "pressure.csv").open() as f:
        x += next(
            exact(row["excess_L"])
            for row in csv.DictReader(f)
            if row["L"] == str(L) and row["n"] == "14"
        )
    return x * (3 * L**3)


def data(folder, cut, L):
    # Antidiagonal index n is a polynomial in z, the power on the left.
    logs = [P([]) for _ in range(cut + 1)]
    p = [Q(0) for _ in range(15)]
    with (folder / "marginals.out").open() as h, (folder / "weights.csv").open() as f:
        for k, line in enumerate(csv.DictReader(f)):
            n = int(line["n"])
            if n > cut:
                continue
            parts = h.readline().strip().split()
            verify(
                parts and k == int(line["id"]) == int(parts[0]) and len(parts) == n // 2 + 2,
                ("word", k),
            )
            weight = 3 * L**3 * exact(line[f"L{L}"])
            p[n] += weight * exact(parts[1])
            a = [Q(0)] + list(map(exact, parts[2:]))
            logs[n] += weight * P([a[min(j, n - j)] for j in range(n + 1)])
    arch = final_pressure(L)
    if cut == 13:
        p[14] = arch
    verify(p[14] == arch, "p14")
    terms = [P([1])] + [P([]) for _ in range(cut)]
    s = terms.copy()
    for j in range(1, cut // 2 + 1):
        terms = [
            sum((terms[k] * logs[d - k] for k in range(2 * (j - 1), d - 1)), P([])) / j
            for d in range(cut + 1)
        ]
        s = [x + y for x, y in zip(s, terms)]
    gram = {(i, d - i): s[d][i] for d in range(cut + 1) for i in range(d + 1)}
    if (folder / "gram.csv").exists():
        with (folder / "gram.csv").open() as f:
            for line in csv.DictReader(f):
                i, j = int(line["left"]), int(line["right"])
                if int(line["L"]) == L and i + j <= cut:
                    verify(
                        gram[i, j] == exact(line["overlap"])
                        and logs[i + j][i] == exact(line["log_overlap"]),
                        ("archive Gram mismatch", L, i, j),
                    )
    # W_(i,j) - W_(i-1,j+1) from equality of the two forms of h_(i,j+1).
    w = {}
    h = {}
    for d in range(14):
        w[0, d] = p[d + 1]
        h[0, d + 1] = Q(0)
        for i in range(1, d + 1):
            j = d - i
            h[i, j + 1] = w[i - 1, j + 1] - sum(p[k] * gram[i - k, j + 1] for k in range(2, i + 1))
            w[i, j] = h[i, j + 1] + sum(p[k] * gram[i, j + 1 - k] for k in range(2, j + 2))
        verify(w[d, 0] == p[d + 1], "antidiagonal end")
        for i in range(d + 1):
            verify(w[i, d - i] == w[d - i, i], "magnetic symmetry")
    for i in range(15):
        h[i, 0] = h[0, i] = Q(0)
    for i, j in h:
        verify(h[i, j] == h[j, i], "electric symmetry")
    if L == 4:
        if cut == 13:
            g = gram[1, 7] / gram[1, 1]
            ortho = h[7, 7] - 2 * g * h[7, 1] + g * g * h[1, 1]
            gram[7, 7] = g * g * gram[1, 1] + Q(2, 9) * ortho
        w[7, 7] = Q(0)
    return p, gram, h, w


def sign(poly, R, label, zeros=0):
    """Over [left,right], bound each power of y in P(left+(right-left)y) separately."""
    verify(all(poly[i] == 0 for i in range(zeros)), ("order", label))
    poly = poly.right_shift(zeros)
    cells = [(Q(0), R)]
    number = 0
    while cells:
        lo, hi = cells.pop()
        coef = poly(P([lo, hi - lo])).coeffs()
        if coef and coef[0] + sum(min(c, 0) for c in coef[1:]) > 0:
            number += 1
            continue
        verify(hi - lo > R / 4096, ("sign", label, str(lo)))
        middle = (hi + lo) / 2
        cells.extend(((lo, middle), (middle, hi)))
    return number


def form(M, v):
    return sum(v[i] * v[j] * M[i, j] for i in range(len(v)) for j in range(len(v)))


def test(row, small, big, cut):
    R, T, loss, a7, mu, parent, cap = map(exact, row)
    p, g, h, w = small
    b = P(p) + loss * r**14
    v = [r**i for i in range(7)]
    # Compute the full residual in the two formal families psi_i and h psi_i.
    # The constant slot is excluded before evaluating the dual norm.
    y = v + [P([])]
    z = [b * t for t in y]
    for i, val in enumerate(v):
        y[i + 1] -= r * val
        for j in range(2, i + 1):
            z[i + 1 - j] -= r * val * p[j]
    verify(all(t.is_zero() for t in y[1:7]), "projection")
    energy = form(h, v) - r * form(w, v) + b * form(g, v)
    mixed = sum(z[i] * g[i, j] * y[j] for i in range(1, 7) for j in range(1, 8))
    z[0] = P([])
    y[0] = P([])
    dual = form(h, y) + 2 * mixed + form(g, z[:-1]) / 3
    delta = b - Q(162 * 2538, 10**5) * r
    c = 1 - 2 * r + delta / 3
    tests = [
        (-delta, "electric shift sign", 1),
        (c, "small multiplier", 0),
        (energy * c - dual, "dual norm", 14),
        (3 * (1 - 2 * r) + delta - parent, "neutral", 0),
    ]
    p4, G, H, W = big
    v = [r**i for i in range(7)] + [a7 * r**7]
    magnetic = r * form(W, v) - form(H, v)
    tests.extend(
        [
            (magnetic, "big energy", 2),
            (form(G, v), "norm", 0),
            (192 * (cap - b) * form(G, v) + 81 * magnetic, "two boxes", 0),
        ]
    )
    # Compute the leading principal determinants of the 4x4 arrowhead
    # for a normalized line and its three mutually orthogonal images.
    det = b + Q(9, 4) - mu
    prod = P([1])
    tests.append((det, "charged line", 0))
    for E, count in ((21, 276), (23, 36), (15, 12)):
        diag = Q(E, 4) * (1 - 4 * r / 3) - 108 * Q(6376, 100000) * r + b - mu
        det = diag * det - Q(count, 16) * r * r * prod
        prod *= diag
        tests.append((det, ("charged minor", E), 0))
    counts = [sign(poly, R, name, d) for poly, name, d in tests]

    # Count directly through s=5. Bound all higher states by dimension
    # before imposing Gauss constraints. x is an Arb enclosure.
    verify(0 < mu <= parent and R < Q(1, 2) and T > 0 and cap > 0, "thresholds")
    x = (-arb(T) * (1 - 2 * R) * 3 / 4).exp()
    verify(4 * x * 87 / 7 < 1, "geometric series")
    upper = 81 + 324 * x + comb(86, 6) * 4**6 * x**2 / (1 - 4 * x * 87 / 7)
    raw = 27 * (-arb(T) * mu).exp() + upper * (-arb(T) * parent).exp()
    total = arb(256) / 81 * (T * cap + (raw + 1).log())
    verify(total < arb("0.0039"), "alternate thermal comparison")
    print(
        "L=3 to 4",
        R,
        T,
        "exact sign cells",
        counts,
        "thermal charge x 1e12 ceiling",
        (total * 10**12).ceil().unique_fmpz(),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("entries", type=Path)
    ap.add_argument("--cut", type=int, default=13)
    a = ap.parse_args()
    states = [data(a.work, a.cut, L) for L in (3, 4)]
    for row in json.loads(a.entries.read_text()):
        test(row, *states, a.cut)
