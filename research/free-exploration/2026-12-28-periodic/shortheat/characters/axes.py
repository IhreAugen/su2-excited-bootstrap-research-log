"""Positive projections on both transverse transfers, directed rationals.
All C kernel traces have the offset 2, D traces 3 and A traces 4.5.
"""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, isqrt, ceil
from pathlib import Path
import json, sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path.insert(0, str(Z / "lift"))
from lift_bound import (
    TABLE,
    T0,
    CAP,
    LOWER,
    UPPER,
    SHIFT,
    TARGET,
    CUTOFF,
    short,
    demand,
    expo,
    shifts,
)

GRID = 10**25
BEG = (F("7.82"), F("7.51"))
COSTS = [(LOWER, UPPER)] + [
    (F(a, 10**6) - 2, F(b, 10**6) - 2)
    for a, b, _, _ in json.loads((Z / "magnetic" / "trials.json").read_text())
]


def up(v):
    return F(ceil(v * GRID), GRID)


def count(s, t):
    return (s & t).bit_count()


def cube_cap(u, m, f, costs):
    """Group the flux labels under the stabilizer of the magnetic array."""
    lo, hi = costs[m.bit_count()]
    demand(T0 < u and lo < hi, "input")
    rest = CAP - expo(lo * T0, False)
    prices = []
    tails = []
    for s in range(8):
        # Sum only positive orbit means. Each flux uses its own ranks.
        probs = [
            (-1) ** count(k, f)
            for k in range(8)
            if (k.bit_count(), count(m, k)) == (s.bit_count(), count(m, s))
        ]
        w = max(F(), F(sum(probs), len(probs)))
        row = TABLE[s.bit_count()]
        tails.append(w * expo(-(u - T0) * row[-1][1], True))
        for (r, a), (b, _) in zip(row, row[1:]):
            n = F(b - r, comb(3, s.bit_count()))
            demand(n.denominator == 1, "rank")
            prices.append((w, n, a))
    h = max(tails)
    gain = sum(
        n * max(F(), w * expo(-a * u, True) - h * expo(-a * T0, False))
        for w, n, a in prices
    )
    return up(expo(hi * u, True) + h * rest + gain)


@cache
def C(u, m, f):
    return cube_cap(u, m, f, COSTS)


def averages(z, g):
    """Partial-sum constraints from successive annihilator sizes."""
    demand(len(z) == 8 and 0 <= g < 8 and min(z) > 0, "mass")
    a = sum(z) / 8
    pair = max(
        sum(z[h] for h in range(8) if count(h, r) % 2 == 0) / 4
        for r in range(1, 8)
        if count(r, g) % 2 == 0
    )
    if g:
        return [a, pair, (z[0] + z[g]) / 2]
    triple = max((z[0] + v) / 2 for v in z[1:])
    return [a, pair, triple, z[0]]


def majorant(bounds):
    # Make the caps nondecreasing, then use the least concave majorant.
    caps = [min(bounds[k:]) for k in range(len(bounds))]
    running = F()
    blocks = []
    for v in caps:
        blocks.append((v - running, 1))
        running = v
        while (
            len(blocks) > 1
            and blocks[-1][0] * blocks[-2][1] > blocks[-2][0] * blocks[-1][1]
        ):
            b, n = blocks.pop()
            a, k = blocks.pop()
            blocks.append((a + b, k + n))
    v = [a / n for a, n in blocks for _ in range(n)]
    demand(
        sum(v) == caps[-1] and min(v) >= 0 and sorted(v, reverse=True) == v,
        "nonnegative slopes",
    )
    demand(all(sum(v[:j]) >= t for j, t in enumerate(caps, 1)), "majorant")
    return v


def radical(x):
    t = isqrt(x.numerator * GRID**2 // x.denominator)
    demand(
        t * t * x.denominator <= x.numerator * GRID**2 < (t + 1) ** 2 * x.denominator,
        "root",
    )
    return F(t + 1, GRID)


def transfer(values, insert):
    weights = majorant(averages(values, insert))
    return up(sum(x * radical(x) for x in weights))


def inner(u, e, b, h, source=C):
    # z transfer: normal X (yz), normal Y (xz), time seam z.
    # h supplied by outer y transfer: xy, yz, time seam y.
    m = (h & 1) * 4
    f = e | ((h & 4) >> 1)
    rows = [source(u, m | (k & 3), f | (k & 4)) for k in range(8)]
    return transfer(rows, ((h & 2) >> 1) | (2 * b))


def upper(u, e, a, b, source=C):
    # Outer transfer: the xy magnetic bit is inserted in y.
    return transfer([inner(u, e, b, h, source) for h in range(8)], a)


@cache
def direct(u, j, p):
    # Exchange the two long axes for a single magnetic seam.
    cols = [
        min(upper(u, e, a, b) for a, b in product(range(2), repeat=2) if a + b == j)
        for e in range(1 + p)
    ]
    value = up(sum(cols) * expo((F("0.03") - SHIFT[j]) * u, True) / len(cols) - 1)
    demand(value > 0, "lift")
    return value


def profile(u, j, p):
    # A limited total mass at u. Allocate to increasing levels first.
    remaining = direct(u, j, p)
    out = []
    for _, m, n in sorted(short(j, p), key=lambda y: y[1]):
        take = min(remaining, n * expo(-m * u, True))
        if take:
            out.append((take, m))
        remaining -= take
    if remaining:
        out.append((remaining, CUTOFF + SHIFT[j]))
    demand(
        sum(x for x, v in out) == direct(u, j, p)
        and all(x > 0 and v > 0 for x, v in out),
        "mass",
    )
    return tuple(out)


def later(u, T, j, p, hi=True):
    demand(T >= u, "times")
    return sum(x * expo(-(T - u) * m, hi) for x, m in profile(u, j, p))


def mesh(p):
    u = BEG[p]

    def worst(n, hi):
        return max(later(u, F(n, 1000), j, p, hi) for j in range(3))

    a, b = 10000, 20000
    while b - a > 1:
        c = (a + b) // 2
        if worst(c, True) <= TARGET[p]:
            b = c
        else:
            a = c
    y = worst(a, False)
    z = worst(b, True)
    demand(y > TARGET[p] >= z, "mesh")
    print(
        "target", p, b, "prev floor next ceil x1e12", y * 10**12 // 1, ceil(z * 10**12)
    )
    for k in (b // 1000, ceil(F(b, 1000))):
        print("integer", k, p, *(ceil(10**12 * later(u, F(k), j, p)) for j in range(3)))
    return b


def main():
    shifts()
    for j, u in enumerate(map(F, ("10.219", "10.525", "10.925"))):
        a, b = 4470000000, 4500000000
        x = direct(u, j, 1) + 1

        def value(c, hi):
            return expo((F(c, 10**9) - F("4.47") - SHIFT[j]) * u, hi)

        while b - a > 1:
            k = (a + b) // 2
            if value(k, False) > x:
                b = k
            else:
                a = k
        demand(value(a, True) < x < value(b, False), "pressure")
        print("A pressure cap x1e9", j, u, b)
    for u in map(F, ["5", "5.5", "6", "7.51", "7.82"]):
        print("time", u)
        for j in range(3):
            print(
                "direct",
                j,
                "x1e12",
                *(ceil(10**12 * direct(u, j, p)) for p in range(2)),
            )
    for p, u in enumerate(BEG):
        for j in range(3):
            print(
                "rates",
                p,
                j,
                [(ceil(x * 10**9), int(m * 10**6)) for x, m in profile(u, j, p)],
            )
        mesh(p)


if __name__ == "__main__":
    main()
