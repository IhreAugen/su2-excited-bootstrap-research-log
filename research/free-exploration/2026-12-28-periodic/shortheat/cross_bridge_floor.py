"""Direct interval verification of both scalar restrictions.
Use the original connected coefficients, a second count and no tangents
in the auxiliary time, no fitted winding levels.
"""

from collections import Counter
import json
from pathlib import Path
import sys
from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "eighth"))
from rebuild_wave import recover, require

ctx.prec = 192
R = arb(83) / 100
B = 54 * arb("0.0836548")
C = arb(json.loads((ROOT / "trace60/path775.json").read_text())["start"]) / 9
VECTORS = [
    [100000, 82999, 68887, 57165, 47463, 39565, 32688, 26286, 19052],
    [100000, 144668, 208647, 299379, 430247, 622087, 843901, 1045798, 1056151],
    [0, 100000, 152807, 194459, 233104, 273263, 305819, 320319, 284949],
]


def trial():
    _, n, h, w = recover("A", 0, 8)[0]
    slopes = []
    for i, y in enumerate(VECTORS):

        def a(M):
            return sum(z * y[j] * y[k] for (j, k), z in M.items())

        den = a(n)
        require(
            den > 0 and (i != 2 or sum(n[0, j] * y[j] for j in range(9)) == 0),
            "normalisation",
        )
        v, u = arb(a(h) / den), arb(a(w) / den)
        slopes.append((v, u))
        print("h W", v.str(14), u.str(14))
    a, b = slopes[0]
    result = []
    for h, w in slopes[1:]:
        require(w > b > 0, "monotone")
        loss = B + h - w
        p = h - R * w
        q = p + R * b - a
        result.append((loss, p, q))
        print("loss p q", loss.str(14), p.str(14), q.str(14))
    return result


def multiplicities():
    table = Counter({0: 1})
    for row in (ROOT / "filters/census.txt").read_text().splitlines():
        s, q, j, n, k = map(int, row.split())
        if q < 27:
            table[q] += k
    for row in (ROOT / "trace60/flux.txt").read_text().splitlines():
        if row.split()[0].isdigit():
            q, x, y = map(int, row.split())
            require(27 <= q <= 60, "layers")
            table[q] += x + y
    require(sum(k for q, k in table.items() if q < 16) > 22, "rank")
    require(
        sum(k * (16 - q) for q, k in table.items() if q < 16) > 22 * (16 + 4 * B),
        "weight",
    )
    print("ranks", len(table), sum(table.values()))
    return [(q, k) for q, k in table.items() if q >= 16]


def large(x, m):
    # Seek a cutoff on the Gram eigenvalues that works for one very large
    # eigenvalue and also for the uniform tangent comparison on its left.
    c = 1 + (m - 1) / x
    require(x >= 2 and (x * (1 - 1 / c)).exp() > m, "threshold", m, x)


def full(L, p, q):
    large(arb("3.05"), 9)
    large(arb("2.81"), 6)
    require(q > arb("1.5") and L > C and 9 > (6 * (L - C)).exp(), "long")
    for i in range(204):
        a, b = arb(i) / 100, arb(i + 1) / 100
        r = (
            9 * (-max(arb("3.05"), b * 3 / 2)).exp()
            + 12 * (-max(arb("2.81"), b * 9 / 4)).exp()
        )
        require(r > (-C * a).exp(), "short")
    print("PASS full including 204 small time cells")


def interval_wind(t, threshold):
    if threshold < 0:
        return 1
    x = 3 * t / 2
    require(x > 2, "convexity")

    def f(u):
        return (-x / u).exp()

    if not 9 * f(1) > threshold:
        return 0
    # It suffices to use 1 <= max eigenvalue <= 9.
    queue = [(arb(1), arb(9), 0)]
    count = 0
    while queue:
        a, b, j = queue.pop()
        g = f(a)
        if b < 9:
            g += 8 * f((9 - b) / 8)
        if g > threshold:
            count += 1
            continue
        m = (a + b) / 2
        if j >= 20 or not f(m) + 8 * f((9 - m) / 8) > threshold:
            return 0
        queue.extend([(a, m, j + 1), (m, b, j + 1)])
    return count


def comp(L, p, q, table):
    require(L > C and q > 0 and p < 0, "slopes")
    cost = (6 * (L - C)).exp()

    def free(t):
        return sum(n * ((p - arb(k) / 4) * t).exp() for k, n in table)

    require(free(arb("1.46")) > cost and (arb("2.20") * q).exp() > cost, "outside")
    pieces = 0
    gram = 0
    cells = [(arb("1.46"), arb("2.20"), 0)]
    while cells:
        a, b, j = cells.pop()
        require(a * 9 / 4 > arb("2.81"), "longer winding")
        need = (cost - free(b)) * (-q * a).exp() - 1 - 12 * (-9 * b / 4).exp()
        tested = interval_wind(b, need)
        if tested:
            pieces += 1
            gram += tested
        else:
            require(j < 18, "time", a, b, need)
            mid = (a + b) / 2
            cells.extend([(a, mid, j + 1), (mid, b, j + 1)])
    print("PASS compression, time cells and Gram leaves", pieces, gram)


if __name__ == "__main__":
    a, b = trial()
    full(*a)
    comp(*b, multiplicities())
