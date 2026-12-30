"""Independent subgroup enumeration, kinetic input and two transverse lifts."""

from collections import Counter
from itertools import permutations, combinations, product
from functools import cache
from fractions import Fraction as Q
from math import isqrt
from flint import ctx, arb
from axes import Z, COSTS, GRID, TARGET, BEG, direct, C, SHIFT, T0, CAP, mesh, later
from paritysum import job

ctx.prec = 320


def need(test, *data):
    if not test:
        raise ArithmeticError(data)


def B(x):
    t = Q(x)
    return arb(t.numerator) / t.denominator


def ceil_grid(x):
    n = (x * GRID).ceil().unique_fmpz()
    need(n is not None, "rounding")
    return Q(int(n), GRID)


def perm(m, p):
    return sum(1 << p[i] for i in range(3) if m >> i & 1)


def filt(c, s):
    return (-1) ** sum((c >> i & 1) * (s >> i & 1) for i in range(3))


def levels():
    census = Counter()
    for row in (Z / "smallbox" / "census.txt").read_text().splitlines():
        s, h, _, _, d = map(int, row.split())
        census[s, h] += d
    out = []
    for s in range(8):
        a = []
        for spec in (Z / "smallbox" / "ranks.txt").read_text().splitlines():
            spec = spec.split()
            if int(spec[1]) != s.bit_count():
                continue
            # Independent per-code ranks from the actual cuts.
            cut = ((0, 12, 16), (0, 6, 12), (0, 12), (0,))[s.bit_count()][len(a)]
            n = sum(d for (k, h), d in census.items() if k == s and h <= cut) - int(
                s == 0
            )
            a.append((n, Q(int(spec[-1]), 10**5)))
        need(a[0][0] == 0)
        out.append(a)
    return out


LEVELS = levels()


@cache
def cube(u, m, f):
    lo, hi = map(B, COSTS[m.bit_count()])
    rest = B(CAP) - (B(T0) * lo).exp()
    pi = [p for p in permutations(range(3)) if perm(m, p) == m]
    inc = []
    best = arb(0)
    for s, r in enumerate(LEVELS):
        a = Q(sum(filt(f, perm(s, p)) for p in pi), len(pi))
        if a <= 0:
            continue

        def gain(x):
            return B(a) * (-B(u - T0) * B(x)).exp()

        best = best.max(gain(r[-1][1]))
        for (i, x), (j, _) in zip(r, r[1:]):
            inc.append((gain(x), (j - i) * (-B(T0) * B(x)).exp()))
    value = (B(u) * hi).exp()
    for v, w in inc:
        if v < best:
            continue
        need(v > best, "comparison")
        value += v * w
        rest -= w
    need(rest > 0, "residual")
    answer = ceil_grid(value + rest * best)
    need(answer == C(u, m, f), "cube rounding", u, m, f)
    return answer


@cache
def constraints(g):
    positive = [s for s in range(1, 8) if filt(s, g) > 0]
    cases = []
    for k in range(len(positive) + 1):
        family = set()
        for t in combinations(positive, k):
            # Linear functionals vanishing on a chosen list of largest weights.
            H = tuple(h for h in range(8) if all(filt(s, h) > 0 for s in t))
            need(0 in H and g in H)
            family.add(H)
        cases.append(sorted(family))
    return cases


def lift(z, g):
    L = [max(sum(z[i] for i in h) / len(h) for h in data) for data in constraints(g)]
    for a in reversed(range(len(L) - 1)):
        L[a] = min(L[a], L[a + 1])
    L.insert(0, Q(0))
    n = len(L) - 1
    # Concave envelope via all chords, without the pooling algorithm.
    edges = [(r, s) for r in range(n) for s in range(r + 1, n + 1)]
    Y = [
        max(
            ((s - t) * L[r] + (t - r) * L[s]) / (s - r) for r, s in edges if r <= t <= s
        )
        for t in range(n + 1)
    ]
    v = [y - x for x, y in zip(Y, Y[1:])]
    need(min(v) >= 0 and v == sorted(v, reverse=True) and sum(v) == L[-1])
    # Independently compute the upward 1.5 power. The archived rule
    # rounds a perfect root strictly upwards as well.
    z = Q(0)
    for x in v:
        if not x:
            continue
        s = isqrt(x.numerator * x.denominator * GRID**2) // x.denominator
        need(s * s <= x * GRID**2 < (s + 1) ** 2)
        z += x * (s + 1)
    return Q(-(-z.numerator // z.denominator), GRID)


@cache
def upper(u, e, i, j):
    z = []
    for at in range(8):
        xy, yz, tt = [(at >> r) & 1 for r in range(3)]
        h = []
        for v in range(8):
            q, x, p = [(v >> r) & 1 for r in range(3)]
            m = q + 2 * x + 4 * xy
            group = e + 2 * tt + 4 * p
            h.append(cube(u, m, group))
        z.append(lift(h, yz + 2 * j))
    return lift(z, i)


@cache
def short_cap(u, j, p):
    val = Q()
    for e in range(p + 1):
        val += min(upper(u, e, j - z, z) for z in range(2) if j - z in (0, 1))
    t = B(val) / (p + 1) * (B(u) * B(Q(3, 100) - SHIFT[j])).exp() - 1
    q = ceil_grid(t)
    need(q == direct(u, j, p), "A box", u, j, p)
    return q


def propagate(t, u, j, p):
    mass = B(short_cap(u, j, p))
    d = SHIFT[j]
    # Dual price, all nine rates with multiplicities, then the common rate.
    pairs = [[0, 3, 3], [1, 1, 4]]
    prices = []
    if not p:
        for a, b in product(pairs[int(j > 0)], pairs[int(j == 2)]):
            prices.append(Q(job(2 + a + b)[0][3], 100000) + d)
    costs = []
    for c in set(prices + [Q("0.5089") + d]):
        h = (-B(t - u) * B(c)).exp()
        costs.append(
            h * mass
            + sum(
                (-B(t) * B(m)).exp() - h * (-B(u) * B(m)).exp() for m in prices if m < c
            )
        )
    v = costs[0]
    for w in costs:
        v = v.min(w)
    need(
        B(later(u, t, j, p, False)) - B("1e-60")
        < v
        < B(later(u, t, j, p, True)) + B("1e-60"),
        "dual",
    )
    return v


def main():
    for j, u in enumerate(map(Q, ("10.219", "10.525", "10.925"))):
        y = B(1 + short_cap(u, j, 1)).log() / B(u) + B(Q("4.47") + SHIFT[j])
        print("A pressure cap x1e9", j, u, (y * 10**9).ceil().unique_fmpz())
    for u in map(Q, ["5", "5.5", "6", "7.51", "7.82"]):
        for j in range(3):
            for p in range(2):
                short_cap(u, j, p)
    print(
        "matched C rounded inputs",
        cube.cache_info().currsize,
        "and all direct A caps",
        flush=True,
    )
    for p, u in enumerate(BEG):
        n = mesh(p)
        for k in (n - 1, n):
            v = [propagate(Q(k, 1000), u, j, p) for j in range(3)]
            if k == n:
                need(all(x < B(TARGET[p]) for x in v))
            else:
                need(any(x > B(TARGET[p]) for x in v))
            print("Arb dual", p, k, *(x.str(14) for x in v))
    print("PASS all subgroup constraints and dual prices")


if __name__ == "__main__":
    main()
