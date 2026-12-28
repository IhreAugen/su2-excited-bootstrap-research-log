"""FLINT reconstruction directly from individual words, and Arb products through the doubling scale."""

from pathlib import Path
from fractions import Fraction
from math import factorial
from itertools import chain
from functools import cache
import gzip
import lzma
import json
import sys
import csv
from flint import ctx

ROOT = Path(__file__).resolve().parent
D = ROOT.parent
sys.path.insert(0, str(D))
from tangent.interval import (  # noqa: E402
    Q,
    x,
    P,
    arb,
    verify,
    exact,
    large_box,
    thresholds,
    audit,
    thermal,
    sign,
    form,
)  # noqa: E402
from complex_pair import traverse, endpoints, refine  # noqa: E402
from columns import streams  # noqa: E402

ctx.prec = 512


def build():
    delta = {}
    for raw in (ROOT / "charges.txt").read_text().splitlines():
        i, j, k = map(int, raw.split())
        verify(i not in delta and j + k > 0 and min(j, k) >= 0, "multiplicity")
        delta[i] = j, k
    long = D / "longer"
    weights, energies = streams()
    pressure = [[Q(0)] * 16 for i in range(3)]
    logs = [{} for i in range(3)]
    with (
        lzma.open(D / "tiers" / "seven.xz", "rt") as f,
        (long / "weights14.csv").open() as b,
        (long / "weights15.csv").open() as c,
        gzip.open(long / "pressure14.txt.gz", "rt") as y,
        gzip.open(long / "pressure15.txt.gz", "rt") as z,
    ):
        rows = chain(csv.DictReader(weights), csv.DictReader(b), csv.DictReader(c))
        for i, (r, v) in enumerate(zip(rows, chain(energies, y, z), strict=True)):
            ix, bias, *_ = v.split()
            n = int(r["n"])
            m = int(r["multiplicity"])
            verify(ix == r["id"] and (n == 15 or int(ix) == i), "ids")
            a, both = delta.pop(i, (0, 0))
            zero = m - a - both
            verify(a % 2 == 0 and zero >= 0, "symmetry")
            # Average over the two equivalent orientations separately.
            factors = (zero + a + both, zero - both, zero + both - a)
            for s, t in enumerate(factors):
                pressure[s][n] += t * Q(bias)
            if n == 15:
                continue
            k, *entries = next(f).split()
            verify(ix == k, "overlap id")
            zcol = {}
            for rec in entries:
                lft, q, u = rec.split(":")
                j, e = int(lft), int(q)
                atom = zcol.setdefault(j, P([]))
                verify(0 < j <= n - j <= 7 and not atom[e], "degree")
                atom[e] = Q(u)
            for j in range(max(1, n - 7), n // 2 + 1):
                poly = zcol.get(j, P([]))
                verify(poly.derivative()(1) == 4 * Q(bias), "power")
                for pair in {(j, n - j), (n - j, j)}:
                    for s, t in enumerate(factors):
                        logs[s][pair] = logs[s].get(pair, P([])) + t * poly
        verify(not delta and next(f, None) is None, "counts")
    return [expand(a, b) for a, b in zip(logs, pressure, strict=True)]


def expand(logs, p):
    level = {(0, 0): P([1])}
    powers = level.copy()
    for n in range(1, 8):
        acc = {}
        for (i, j), v in powers.items():
            for (a, b), w in logs.items():
                pair = (i + a, j + b)
                if max(pair) <= 7:
                    acc[pair] = acc.get(pair, P([])) + v * w
        for key, u in acc.items():
            level[key] = level.get(key, P([])) + u / factorial(n)
        powers = acc
    layers = {}
    N, H, W = {}, {}, {}
    for i in range(8):
        for j in range(8):
            g = level.get((i, j), P([]))
            N[i, j] = g(1)
            H[i, j] = g.derivative()(1) / 4
            for e, v in enumerate(g.coeffs()):
                if v:
                    layers.setdefault(e, {})[i, j] = v
    for i in range(8):
        for j in range(8):
            if j < 7:
                W[i, j] = H[i, j + 1] + sum(p[t] * N[i, j + 1 - t] for t in range(2, j + 2))
            elif i < 7:
                W[i, j] = H[i + 1, j] + sum(p[t] * N[i + 1 - t, j] for t in range(2, i + 2))
            else:
                # Last anti-diagonal from the divided difference of the pressure.
                W[i, j] = sum(p[15 - a - b] * N[a, b] for a, b in N)
    verify(all(W[j, i] == W[i, j] for i, j in W), "self adjoint")
    return (p, N, H, W), layers


def magnetic(cost, heat, p, q, r):
    verify(p.contains(arb(3) / 2) and q.contains(arb(4) / 3), "first")
    total = cost ** (1 / p)
    bound = heat ** (2 / p)
    top = (1 + r**p) ** (-1 / p)

    def region(w):
        deficit = w * cost.log() / (8 * p)
        for even, b in endpoints(total, w, bound):
            odd = b * 2
            verify(even > deficit and odd > deficit and deficit > 0, "polygon")
            # Enumerate cut endpoints, then three corners of the rectangle.
            for u, v, ordinary, rem in (
                (even, odd, 0, 0),
                (even, 0, 0, odd),
                (0, odd, even, 0),
                (deficit, 0, even - deficit, odd),
                (0, deficit, even, odd - deficit),
            ):
                # Explicit zeros avoid raising intervals straddling zero to fractional powers.
                pair = arb(rem) / 2
                yield [arb(ordinary), pair, pair, arb(u) / 2, arb(u) / 2, *([arb(v) / 4] * 4)]

    def power(row, t):
        return sum(a**t for a in row if not a.is_zero())

    def greatest(items):
        z = arb(0)
        for item in items:
            z = z.max(item)
        return z

    for _ in range(8):
        upper = greatest(power(row, p) for row in region(top))
        top = top.max((1 - upper) ** (1 / p))
    m = total / top - 1
    verify((p - 1 - m**p) / (1 + m**p) ** 2 > (p * q - 1) * m ** (p * q - p), "convexity")
    return greatest(
        (top**p + power(v, p)) ** q / (top ** (p * q) + power(v, p * q)) for v in region(top)
    )


@cache
def path(s):
    (item,) = [v for v in json.loads((ROOT / "paths.json").read_text()) if exact(v["budget"]) == s]
    verify(
        item["sides"][:2] == [3, 4] and min(Fraction(v[1]) for v in item["space"] if v[2] == -1) >= 2,
        "times",
    )
    g = exact(item["gap"])
    t = exact(item["tail"])
    h = item["sides"][-2]
    verify(g * t >= 19 and 75 * g * t >= h and h <= 4299, "local tail")
    return exact(item["start"]), g, traverse(item, refine=refine, first=magnetic)


def check():
    short = build()
    cube = large_box()
    print("budget periods_before_doubling")
    for v in json.loads((ROOT / "paths.json").read_text()):
        s = exact(v["budget"])
        print(s, path(s)[-1], flush=True)
    print("R T floors_x1e12 (early late double_twist) cells gap")
    with (ROOT / "table.csv").open() as f:
        for lines in list(csv.reader(f))[1:]:
            R, T, t, w0, e0, w1, e1, w2, e2, s, g = map(exact, lines)
            verify(Q(17, 25) < R <= Q(177, 250) and T >= t >= 8 and e0 > e1 > e2 > 0, "range")
            cells = 0
            for (A, L), w, e in zip(short, (w0, w1, w2), (e0, e1, e2), strict=True):
                cells += audit(R, w, e, A, cube, L)
                v = [
                    x**j - Q(c, 10**6) * x ** (8 + j % 2)
                    for j, c in enumerate((0, 735, 2128, 3385, 1447, 18258, 80785, 255858))
                ]
                _, N, H, W = A
                cells += sign(
                    x * form(W, v) - form(H, v) - Q(4469, 1000) * x * x * form(N, v),
                    R,
                    "signed floor",
                    2,
                )
            alpha, speed, _ = path(s)
            u = thermal(R, t)
            rest = u - 9 * arb(-t * thresholds(R)[0]).exp()
            m = [arb(2 * e * t / 3).exp() for e in (e0, e1, e2)]
            cap = (1 + rest) * (m[0] + 2 * m[1] + m[2]) / 4
            extra = m[0] * (1 + u) - cap
            verify(cap > extra and extra > 0 and rest > 0, "largest group")
            early = 1 + arb(-alpha * t / T).exp() - cap * cap.sqrt() - extra * extra.sqrt()
            z = thermal(R, 2 * T)
            late = 2 * (s - T * e0) - 3 * z / 2
            twisted = 3 * (s - z) / 2 - 2 * T * e2
            verify(
                early > 0
                and twisted > 0
                and ((g * T == speed and g > 0 and late > 0) or (g == 0 and late < 0)),
                "join",
            )
            print(
                R,
                T,
                *[(q * 10**12).floor().unique_fmpz() for q in (early, late, twisted)],
                cells,
                g,
                flush=True,
            )


if __name__ == "__main__":
    check()
