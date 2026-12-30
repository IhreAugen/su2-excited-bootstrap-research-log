"""Two nested positive-part comparisons. The grids concern these
sufficient bounds only. All arithmetic here uses directed rationals."""

from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import ceil
import sys

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path[:0] = [str(Z / "centre"), str(Z / "smallbox"), str(Z)]
from plan import heads as cube_heads
from paritysum import parity
from sector_heat import SHIFT, decay, shifts
from tilt import upper_root
from ring_exact import demand

T0 = F(171, 100)
CAP = F("71.56")
LOWER = 24 * F("0.0835431") - 2
UPPER = 24 * F("0.0836548") - 2
P = F(9, 4)
ANCHORS = (F("6.90"), F("6.61"))
TARGET = (F("0.020"), F("0.003"))
CUTOFF = F("0.5089")
TABLE = cube_heads()


@cache
def expo(v, hi):
    return decay(-v, hi) if v <= 0 else 1 / decay(v, not hi)


def root9(v, hi):
    demand(v > 0, "root")
    w = upper_root(v, 4)
    demand((w - F(1, 10**12)) ** 4 <= v <= w**4, "interval")
    return v * v * (w if hi else w - F(1, 10**12))


def subtotal(mass, u, T, pay, prices, hi):
    # h * mass + sum n [w exp(-m T) - h exp(-m u)]_+
    lo, up = pay
    return (up if hi else lo) * mass + sum(
        n * max(0, w * expo(-m * T, hi) - (lo if hi else up) * expo(-m * u, not hi))
        for w, m, n in prices
    )


@cache
def cube(u, f, hi):
    demand(T0 <= u and f in (0, 1), "time")
    weight = [F(1), F(1, 3), F(0), F(0)] if f else [F(1)] * 4
    pay = []
    for b in (False, True):
        pay.append(
            max(
                w * expo(-(u - T0) * g[-1][1], b)
                for w, g in zip(weight, TABLE, strict=True)
            )
        )
    terms = []
    for w, g in zip(weight, TABLE, strict=True):
        terms.extend((w, m, b - a) for (a, m), (b, h) in zip(g, g[1:]))
    v = CAP - expo(LOWER * T0, not hi)
    demand(v > 0, "anchor")
    return subtotal(v, T0, u, pay, terms, hi)


@cache
def lifted(u, j, plus, hi):
    h = expo(UPPER * u, hi)
    z = [root9(h + cube(u, f, hi), hi) for f in range(plus + 1)]
    return sum(z) * expo((F("0.03") - SHIFT[j]) * u, hi) / len(z) - 1


@cache
def short(j, plus):
    groups, rates = parity(j, plus)
    demand(min(rates) > CUTOFF, "tail")
    return [
        (1, m + SHIFT[j], n) for group in groups for m, n in group.items() if m < CUTOFF
    ]


def later(u, T, j, plus, hi):
    demand(T >= u, "propagation")
    b = CUTOFF + SHIFT[j]
    h = [expo(-(T - u) * b, k) for k in (False, True)]
    v = lifted(u, j, plus, hi)
    entries = short(j, plus)
    demand(v - sum(n * expo(-u * m, True) for _, m, n in entries) > 0, "monotonicity")
    return subtotal(v, u, T, h, entries, hi)


def mesh(p):
    u = ANCHORS[p]

    def worst(m, hi):
        return max(later(u, F(m, 1000), j, p, hi) for j in range(3))

    a, b = 10000, 25000
    while b - a > 1:
        m = (a + b) // 2
        if worst(m, True) <= TARGET[p]:
            b = m
        else:
            a = m
    before = worst(a, False)
    after = worst(b, True)
    demand(before > TARGET[p] >= after, "grid")
    print(
        "grid",
        p,
        u,
        b,
        "before floor after ceil x1e12",
        before * 10**12 // 1,
        ceil(after * 10**12),
    )
    k = ceil(F(b, 1000))
    for t in [k - 1, k]:
        print(
            "integer",
            p,
            t,
            *(ceil(10**12 * later(u, F(t), j, p, True)) for j in range(3)),
        )
    return b


def main():
    shifts()
    print("C shifted anchor", T0, CAP, "C vacuum", LOWER, UPPER)
    for u in map(F, ["5", "5.5", "6", "6.61", "6.90"]):
        print(
            "C",
            u,
            "full insertion ceil x1e9",
            *(ceil(10**9 * cube(u, f, True)) for f in range(2)),
        )
        for j in range(3):
            pair = [lifted(u, j, p, True) for p in range(2)]
            baseline = expo((F("0.03") + P * UPPER - SHIFT[j]) * u, False) - 1
            demand(pair[0] >= pair[1] > baseline > 0, "floor")
            print(
                "A",
                u,
                j,
                "full plus ceil x1e9 base floor",
                *(ceil(10**9 * z) for z in pair),
                baseline * 10**9 // 1,
            )
    for p in range(2):
        mesh(p)


if __name__ == "__main__":
    main()
