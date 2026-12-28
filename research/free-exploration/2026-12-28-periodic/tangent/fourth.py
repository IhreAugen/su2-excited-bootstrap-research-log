"""Trace bound from a spectral floor, a kinetic inequality and a fourth moment."""

import sys
from pathlib import Path
from math import factorial
from itertools import product, combinations
from functools import cache
from collections import Counter

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "variance"))
from damping import LAMBDA, P, LOWER, Q, need, added, low, levels, floors, RHO, ORDER, up  # noqa: E402

FIRST = Q(".68")
LAST = Q(".708")
SMALL = Q(1, 500000)
LARGE = Q(11, 10)


def masks(dims=(2, 3, 3)):
    """Each edge is directed and based. Only its use in a plaquette loses orientation."""
    v = list(product(*(range(n) for n in dims)))

    def move(x, k):
        y = list(x)
        y[k] = (y[k] + 1) % dims[k]
        return tuple(y)

    def edge(x, k):
        return 1 << (3 * v.index(x) + k)

    return [
        edge(x, i) ^ edge(x, j) ^ edge(move(x, i), j) ^ edge(move(x, j), i)
        for x in v
        for i, j in combinations(range(3), 2)
    ]


def geometry():
    f = masks()
    need(len(f) == 54 and all(x.bit_count() == 4 for x in f), "plaquettes")
    deg = Counter(e for x in f for e in range(54) if (x >> e) & 1)
    need(len(deg) == 54 and set(deg.values()) == {4}, "incidences")
    double = [x ^ y for x, y in combinations(f, 2)]
    all_masks = [0] + f + double
    need(len(set(all_masks)) == len(all_masks), "short closed surface")
    need(2 * Q(1, 5 - 2) + 2 * Q(1, 5 + 1) == 1 and 12 * up(Q(16)) < SMALL, "cut")
    need(Q(20, 33) < sum((-Q(1, 2)) ** k / factorial(k) for k in range(8)), "alternating series")
    return len(f), len(double), len(all_masks)


def nu(R, q):
    h = Q(q, 4)
    return h + LOWER * R**2 - R * (h + P) / LAMBDA


@cache
def entry(R, q):
    """Return z, constant and linear coefficients of the heat majorant."""
    need(FIRST <= R <= LAST and 28 <= q <= 60, "range")
    h = Q(q, 4)
    s = nu(R, q)
    z = max(s, floors(R)[3])
    D = h + LOWER * FIRST**2 - z
    need(D >= 5 and 2 * LOWER * R * LAMBDA <= h + P and s > 0, "moment domain", R, q)
    j = q // 3
    V = Q(54 + j, 4)
    two = V * V + 4 * V + 2 * V * Q(56 + j, 4)
    M = 4 * R**2 * q + R**4 * two
    gain = M / (D * (D + 3)) ** 2 + SMALL
    return z, (LARGE if s >= z else Q(1)) * gain, Q(2, 3) * (z - s) * gain


@cache
def preparation(R, refined=True):
    need(FIRST <= R <= LAST, "parameter")
    f = floors(R)
    points = [(6, f[0]), (12, f[1]), (18, f[2]), (26, added(R, 18)), (27, added(R, 26))]
    head = []
    left = 0
    for q, x in points:
        num = sum(low()[i] for i in range(left + 1, q + 1))
        head.append((num, x))
        left = q
    if refined:
        from orbit import split_head

        head = split_head(head, R)
    need(
        sum(n for n, _ in head) == sum(low()[i] for i in range(1, 28))
        and all(0 < a <= b for (_, a), (_, b) in zip(head, head[1:])),
        "mass",
    )
    terms = [(z, Q(n), Q()) for n, z in head]
    for q in range(28, 61):
        z, a, b = entry(R, q)
        terms.append((z, low()[q] * a, low()[q] * b))
    pairs, cs, m, k = levels(R)
    for n, x in pairs[-2:]:
        terms.append((x, n * LARGE, Q()))
    return terms, cs, m, k


def heat(R, t, refined=True):
    terms, cs, m, k = preparation(R, refined)
    w = up(k * t)
    need(t >= 8 and 0 < w <= RHO, "tail radius")
    value = sum((a + t * b) * up(z * t) for z, a, b in terms)
    scale = 10**54
    rest = Q(2) / RHO**ORDER
    for x in reversed(cs):
        rest = x + Q(-(-scale * w * rest // 1), scale)
    return value + LARGE * up(m * t) * rest


if __name__ == "__main__":
    from damping import heat as second

    print("single distinct_pairs total_masks", *geometry())
    print("R t second_moment fourth_moment plus_orbits ceil_x1e12")
    for r, t in [(".68", "11"), (".69", "11"), (".7", "11.48"), (".70", "12"), (".7015", "11.54")]:
        R, t = Q(r), Q(t)
        print(R, t, *(-(-x * 10**12 // 1) for x in (second(R, t), heat(R, t, False), heat(R, t))))
