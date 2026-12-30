"""Combine signed cube thermal inputs before maximizing; magnetic pairings
and prefix masses are used at each of the two stretches."""

from fractions import Fraction as F
from math import ceil, comb, isqrt
from functools import cache
from itertools import combinations, product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "characters"))
from axes import (
    T0,
    CAP,
    SHIFT,
    COSTS,
    TABLE,
    expo,
    demand,
    short,
    TARGET,
    CUTOFF,
    shifts,
)

G = range(8)
GRID = 10**18


def scalar(x, y):
    return (x & y).bit_count() & 1


@cache
def allowed(g):
    out = [()]
    for dim in (1, 2, 4, 8):
        for group in combinations(G, dim):
            if g in group and all((x ^ y) in group for x in group for y in group):
                out.append(group)
    demand(len(out) == (6 if g else 17), "planes")
    return out


def defect(x, a, b, c, even):
    # The 2-form has components 01,02,12. Axes of odd length are ignored.
    u, v, t = (x & 1, (x >> 1) & 1, x >> 2)
    return even & ((a * v ^ b * t) + 2 * (a * u ^ c * t) + 4 * (b * u ^ c * v))


@cache
def cost(group, a, b, c, even):
    if not group:
        return 0
    chars = [v for v in G if all(not scalar(v, h) for h in group)]
    image = {defect(v, a, b, c, even) for v in chars}
    return len(chars).bit_length() + len(image).bit_length() - 1


def hull(data):
    # Include the zero point, and the bound on total mass at the last node.
    n = max(data)
    demand(n >= 1 and data[0] == 0 and data[n] > 0, "end")
    y = 0
    slopes = []
    for k in range(1, n + 1):
        z = min(data[n], max(y, data.get(k, 0)))
        slopes.append((z - y, 1))
        y = z
        while len(slopes) > 1:
            a, r = slopes[-2]
            b, s = slopes[-1]
            if a * s >= b * r:
                break
            slopes[-2:] = [(a + b, r + s)]
    answer = 0
    for w, r in slopes:
        root = isqrt(w * GRID // r)
        demand(root * root * r <= w * GRID < (root + 1) ** 2 * r, "root")
        answer += w * (root + 1)
    return -(-answer // GRID)


@cache
def numbers(u):
    demand(u >= F(8, 3), "four winding lines")
    bases = [
        (ceil(expo(hi * u, True) * GRID), ceil((CAP - expo(lo * T0, False)) * GRID))
        for lo, hi in COSTS
    ]
    heads = []
    for size, row in enumerate(TABLE):
        group = []
        for (i, x), (j, _) in zip(row, row[1:]):
            n, r = divmod(j - i, comb(3, size))
            demand(not r, "multiplicity")
            group.append(
                (n, ceil(GRID * expo(-x * u, True)), (GRID * expo(-x * T0, False)) // 1)
            )
        heads.append((ceil(GRID * expo(-(u - T0) * row[-1][1], True)), group))
    return bases, heads


# Encode the pair 8*zeta_f and 8*zeta_(f+4) with a two-digit integer.
@cache
def code(m, key):
    row = [0] * 8
    for s in G:
        row[s] = sum(
            (a // 10 + (-1 if s & 4 else 1) * (a % 10)) * (-1) ** scalar(f, s)
            for f, a in enumerate(key)
        )
    weights = []
    for s in G:
        orbit = [
            k
            for k in G
            if (k.bit_count(), (k & m).bit_count())
            == (s.bit_count(), (s & m).bit_count())
        ]
        weights.append(sum(row[k] for k in orbit) * (6 // len(orbit)))
    return tuple(weights)


@cache
def cube(u, m, weights):
    # weights in 1/48 units. Take one price for the entire shifted C mass.
    bases, heads = numbers(u)
    hi, rest = bases[m.bit_count()]
    h = max(w * heads[s.bit_count()][0] for s, w in enumerate(weights))
    extra = sum(
        n * max(0, w * y * GRID - h * z)
        for s, w in enumerate(weights)
        for n, y, z in heads[s.bit_count()][1]
    )
    lo = COSTS[m.bit_count()][0]
    # Subtract lower bounds for four straight windings if the twist
    # is tangential. At T0 use monotonicity starting from time 8/3.
    loss = 0
    for s in (1, 2, 4):
        if (m == 0 or m == s) and weights[s] <= 0:
            loss += 4 * (
                h * ((expo(T0 * lo - 4, False) * GRID) // 1)
                - weights[s] * GRID * ((expo(u * (lo - F(3, 2)), False) * GRID) // 1)
            )
    return -(-(hi * weights[0] * GRID + h * rest + extra - loss) // (48 * GRID))


@cache
def col(H):
    if not H:
        return (0,) * 4
    return tuple((10 * int(k in H) + int(k + 4 in H)) * (8 // len(H)) for k in range(4))


@cache
def choices(i, j, b, mask, paireven):
    # f=e+2*t. Specify a list of equal-weight transfers indexed by these f.
    g = j + 2 * b
    fam = allowed(g)
    order = [f for f in range(4) if mask >> f & 1]
    pools = [
        [(cost(H, i, f & 1, f >> 1, paireven), col(H)) for H in fam] for f in order
    ]
    seen = set()
    patterns = []
    for selection in product(*pools):
        keys = []
        for k in range(4):
            fkeys = [0] * 4
            for l, f in enumerate(order):
                fkeys[f] = selection[l][1][k]
            keys.append(code(4 * i + k, tuple(fkeys)))
        # Exchanging x and y identifies the two middle magnetic classes.
        v = tuple(
            a + keys[2][(s & 4) + 2 * (s & 1) + ((s >> 1) & 1)]
            for s, a in enumerate(keys[1])
        )
        row = sum(t for t, h in selection), (keys[0], v, keys[3])
        if row not in seen:
            seen.add(row)
            patterns.append(row)
    return patterns


@cache
def block(u, i, j, b, mask, even):
    if not mask:
        return 0
    data = {0: 0}
    rows = choices(i, j, b, mask, even)
    for count, items in rows:
        val = sum(cube(u, k + 4 * i, key) for k, key in zip((0, 1, 3), items))
        if val > data.get(count, 0):
            data[count] = val
    return hull(data)


@cache
def grouped(u, i, j, b, weights, even):
    # Layer-cake splitting of positive rational coefficients (units of 1/8).
    result = 0
    lo = 0
    for hi in sorted(set(weights) - {0}):
        mask = sum(1 << f for f, x in enumerate(weights) if x >= hi)
        result += (hi - lo) * block(u, i, j, b, mask, even)
        lo = hi
    return result


def complete(u, a, b, p, inner=7, outer=5):
    # Outer transverse directions x,z,time have lengths 2,3,N.
    data = {0: 0}
    for pairs in product(allowed(a), repeat=1 + p):
        n = sum(cost(H, b, e, 0, outer) for e, H in enumerate(pairs))
        total = 0
        for i, j in product(range(2), repeat=2):
            W = [0] * 4
            for e, H in enumerate(pairs):
                for t in range(2):
                    if i + 2 * j + 4 * t in H:
                        W[e + 2 * t] = 8 // len(H)
            total += grouped(u, i, j, b, tuple(W), inner)
        total = -(-total // 8)
        if total > data.get(n, 0):
            data[n] = total
    return F(hull(data), GRID * (p + 1))


@cache
def direct(u, j, p, inner=7, outer=5):
    z = min(complete(u, a, j - a, p, inner, outer) for a in range(2) if 0 <= j - a <= 1)
    return F(ceil((z * expo((F(".03") - SHIFT[j]) * u, True) - 1) * GRID), GRID)


BEG = (F("7.797"), F("7.499"))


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
    for l, r in [(0, 0), (7, 0), (0, 5), (7, 5)]:
        print(
            "control",
            l,
            r,
            "T=6 seam 0 x1e12",
            *(ceil(10**12 * direct(F(6), 0, p, l, r)) for p in range(2)),
        )
    for j, u in enumerate(map(F, ("10.13", "10.42", "10.77"))):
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
    for u in map(F, ["5", "5.5", "6", "7.499", "7.797"]):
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
