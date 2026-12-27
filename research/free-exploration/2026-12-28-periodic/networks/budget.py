"""Exact bounds for shell trees connected to networks of doubled plaquettes.

The old single-link expansions are generated from spins, not from saved
reference outputs.  Each rational ceiling is for display only.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import comb, factorial
from pathlib import Path
import sys

OLD = Path(__file__).resolve().parents[2] / "2026-12-26-boundary"
sys.path.insert(0, str(OLD / "shells"))
sys.path.insert(0, str(OLD / "pairings"))
from bounds import columns, require  # noqa: E402
from mixed import estimate  # noqa: E402
from shapes import count  # noqa: E402
from surface import EDGES, degrees, fill  # noqa: E402
from surgery import density, evaluate, surface_graph  # noqa: E402

B = Q(9, 50)
C = Q(17, 250)
A = Q(1, 200)
T = Q(1003, 1000)
Z = Q(439, 1000)
H = Q(3, 125)
X = T * T / 4
S = 3 - 3 * B - A
SIGMA = Q(3, 2)


def show(name, value):
    unit = 10**9
    print(name, "ceiling in billionths", -(-unit * value.numerator // value.denominator))


def stars():
    """Complete a full local star; also count the two possible entrance types."""
    active = []
    for m in range(1 << 12):
        d = degrees(m)
        if 1 in d and max(d) == 2:
            active.append(sum(Z ** (m ^ w).bit_count() for w in fill(m)))
    print("local states", len(active), "maximum", max(active))
    require(max(active) <= 1, "continued growth")
    out = {}
    for edge in range(1, len(EDGES)):
        if 0 not in EDGES[edge]:
            continue
        a = EDGES[0][1]
        b = EDGES[edge][1]
        typ = "flat" if a // 2 == b // 2 else "bend"
        rings = Counter(k.bit_count() for k in fill(1 + 2**edge))
        via_paths = Counter()
        for n in range(3, 7):
            for middle in permutations(set(range(6)) - {0, a, b}, n - 3):
                path = (a,) + middle + (b,)
                if all(i // 2 != j // 2 for i, j in zip(path, path[1:])):
                    via_paths[n] += 1
        require(rings == via_paths == out.setdefault(typ, rings), "local detours")
    for typ, counts in sorted(out.items()):
        print(typ, "lengths", sorted(counts.items()))
    return out


def shell(items):
    gamma = Q(3, 4) - A / 4 - C
    h = (SIGMA - gamma - C) / 2
    z = T / (4 * gamma)
    r = Q(6, 5)
    require(0 < h < gamma and z < Z and r * r * (1 - (h / gamma) ** 2) >= 1, "costs")
    print("gamma", gamma, "tilt", h, "area weight", z, "detour factor", r)
    graph = surface_graph([(0, 0, 0)])
    cube = evaluate({(p - SIGMA + C, k): m * T**6 for (p, k), m in density(graph, gamma).items()})
    show("cube", cube)
    require(items[6] == (1, 1, 0) and max(items) == 26, "small shells")
    # A non-lifting shell of area <28 must be a straight tube in L=6.
    # Use all translations in all three directions, ignoring the specified inlet.
    K = T**2 / (2 * gamma)

    def finite(n):
        p = Q(2 * n - 2, 2 * n - 1)
        return K * z ** (n - 2) * p ** (n - 1) * r**10

    tube = 108 * finite(24)
    show("all small tubes", tube)
    q = Q(27, 55)
    gain = Q(31, 50)
    require(gain * sum(q**i / factorial(i) for i in range(4)) > 1, "tree improvement")
    counts = stars()
    total = []
    for i, typ in enumerate(("bend", "flat"), 1):
        poly = sum(m * Z ** (k - 2) * r ** (k - 1) for k, m in counts[typ].items())
        small = sum(row[i] * finite(n) for n, row in items.items() if n > 6)
        tail = K * gain * poly**2 * (z / Z) ** 26
        upper = items[6][i] * cube + small + tube + tail
        total.append(upper)
        print(typ, "weighted one-end mass", poly)
        show("lifted 10..26", small)
        show("all areas >=28", tail)
        show("total", upper)
    return max(total)


def weights(c=Q(5, 8), scale=Q(421, 1000)):
    """F(l) = sum_k c_k exp(k l)."""
    require(scale > 0 and scale**c.denominator * 4**c.numerator >= 1, "tangent")
    lines = Counter()
    for ell, d in [(SIGMA, Q(1, 4)), (-Q(1, 2), Q(3, 4)), (0, -1)]:
        lines[ell + c * SIGMA] += scale * d
        lines[ell + c * SIGMA - 2] += scale * d * 3 * c
    require(sum(lines.values()) == sum(k * w for k, w in lines.items()) == 0, "origin")
    return lines


def networks(p, lines):
    """Taylor coefficients after multiplication by exp(S u), normalized
    by S^n/n!.  For large n independently dominate each lower order term."""
    require(all(abs(k) < S for k in lines), "rates")

    def term(n):
        return (
            3
            * X
            / S**2
            * sum(
                w * sum((n + 1 - j) * (k / S) ** j for j in range(2, n + 1)) for k, w in lines.items()
            )
        )

    def principal(n):
        return (1 + B / S) ** n

    def poly(n):
        return 1 + sum(comb(n, j) * p[j] / S**j for j in (1, 2, 3))

    bound = 3 * X / S**2 * sum(abs(w) * k * k / (S * (S - abs(k))) for k, w in lines.items())
    m = 4
    while principal(m) < poly(m) + m * bound or Q(m + 1, m - 2) > 1 + B / S:
        m += 1
    ratios = [(poly(n) + term(n) - 1) / (principal(n) - 1) for n in range(1, m)]
    worst = max(ratios)
    print("series through degree", m - 1, "worst degree", ratios.index(worst) + 1)
    show("largest ratio", worst)
    show("infinite tail initial ratio", (poly(m) + m * bound) / principal(m))
    return worst


def rooted():
    print("a", A, "event", T, "network B", B, "shell C", C, "moment allowance", H, "s", S, "x", X)
    rows = columns(S, X)
    mix = estimate(S, SIGMA)
    require(set(mix) == {1, 2} and S > SIGMA > C and S > B, "integrability")
    p = Counter()
    for j in (1, 2, 3):
        p[j] = rows[2][j] + rows[3][j] + 3 * H * (Q(j == 1, 4) + X * mix[j])
        q = Q(2 * rows[1][j] + rows[2][j], 3) + H * Q(j == 1, 4)
        print("degree", j, "polynomial coefficient", p[j])
        show("shell ratio", q / C**j)
        require(q <= C**j, "shell majorant")
    F = weights()
    print("exponents and coefficients", [(str(k), str(w)) for k, w in sorted(F.items())])
    require(networks(p, F) <= 1, "network majorant")
    root = 2 * X / (S - B) + 3 * H
    y = Q(1001, 1000) / T
    m = 2
    while m * y > m - 1:
        m += 1
    total = root * (m - 1) * y**m
    print("first mark", root, "maximum at", m)
    show("two marks", total)
    require(total < 54, "marked sum")


def main():
    items = count(26)
    require(shell(items) <= H, "entrance comparison")
    rooted()


if __name__ == "__main__":
    main()
