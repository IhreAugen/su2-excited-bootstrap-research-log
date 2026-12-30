"""Independent prefix audit. Enumerate actual admitted sets of characters.
Recover the masses by Fourier inversion in all eight temporal sectors.
All exponential comparisons here use Arb, not the rational exponential code.
"""

from functools import cache
from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
from collections import defaultdict
from flint import ctx, arb

ctx.prec = 288
G = tuple(range(8))
here = Path(__file__).resolve().parent


def need(test, *why):
    if not test:
        raise ArithmeticError(why)


def sign(k, g):
    return (-1) ** ((k & g).bit_count())


@cache
def cost(H, g, f, outer):
    a, b, c = f
    rows = (2 * a + 4 * b, a + 4 * c, b + 2 * c)
    if outer:
        rows = rows[0], rows[2]
    chars = [k for k in range(1, 8) if sign(k, g) > 0]
    best = 30
    for r in range(len(chars) + 1):
        for X in combinations(chars, r):
            if tuple(x for x in G if all(sign(x, k) > 0 for k in X)) != H:
                continue
            best = min(
                best, 1 + sum(1 + int(any(sign(v, k) < 0 for v in rows)) for k in X)
            )
    need(best < 30, H)
    return best


@cache
def mass(p, i, j, group, t_fix):
    if group == 0:
        H = G
    elif group == 1:
        H = tuple(k for k in G if k & 2 == 0 and (j or not k & 1) and (i or not k & 4))
    else:
        H = tuple(range(1 + j))
    data = defaultdict(Q)
    count = 0
    settings = list(product(range(p + 1), [0] if t_fix else [0, 1]))
    for e, t in settings:
        count += cost(H, j, (i, e, t), False)
        for k in H:
            m = k % 4 + 4 * i
            f = e + 2 * t + (k & 4)
            for s in G:
                data[m, s] += Q(sign(f, s), len(settings) * len(H))
    need(all(w >= 0 for w in data.values()))
    return Q(count, len(settings)), tuple(data[m, 0] for m in G) + (4 * data[0, 4],)


def coeffs(p):
    groups = {}
    for i, j in product(range(2), repeat=2):
        a, q = mass(p, i, j, 0, False)
        b, z = mass(p, i, j, 1, False)
        h, t = mass(p, i, j, 2, False)
        need(a == 1 and b <= h and all(u <= v for u, v in zip(z, t)))
        groups[i, j] = (b - 1, q, z)
        if i == j == 0:
            for r in (0, 1, 2):
                c, v = mass(p, 0, 0, r, True)
                d, w = mass(p, 0, 0, r, False)
                need(c <= d and v == w)
    outer = []
    for H in [G, (0, 2, 4, 6), (0, 4), (0,)]:
        outer.append(Q(sum(cost(H, 0, (0, e, 0), True) for e in range(p + 1)), 1 + p))
    need(outer[0] == 1 and all(a < b for a, b in zip(outer, outer[1:])))
    print("widths", p, *[v[0] for v in groups.values()], "outer", *outer)
    return groups, outer


def A(r):
    x = Q(r)
    return arb(x.numerator) / x.denominator


def check(lines, data):
    ex = [
        Q(v, 10**7) - Q("4.472518") * 4 / 9
        for v in [20050344, 19934560, 19824210, 19718950]
    ]
    ex = [ex[k.bit_count()] for k in G] + [ex[0] - Q(3, 2)]

    def inner(row, width, theta, scale):
        return (
            sum(c * x for c, x in zip(row, scale, strict=True)) * theta * 3 / 2
            - width * theta**3 / 2
        )

    def neg(u, v):
        return tuple(x - y for x, y in zip(u, v, strict=True))

    for line in lines:
        pos, p, *raw = line.split()
        p = int(p)
        b = [Q(int(x), 10**5) for x in raw]
        g, o = data[p]
        vec = [Q(0)] * 9

        def fun(scale):
            w = []
            for k, (d, y, z) in enumerate(g.values()):
                w.append(
                    inner(y, 1, b[k // 2], scale) + inner(neg(z, y), d, b[k + 2], scale)
                )
            h = sum(w) / 4
            v = (w[0] + w[1]) / 2
            return (
                3 * (b[6] * h + b[7] * (v - h) + b[8] * (w[0] - v)) / 2
                - sum(
                    (x - y) * r**3 / 2
                    for x, y, r in zip(o[:3], [0] + o[:2], b[6:], strict=True)
                )
                - 1
            )

        k = fun(vec)
        c = [fun([Q(i == j) for j in range(9)]) - k for i in range(9)]
        need(all(x >= 0 for x in c))
        val = [A(w) * (A(pos) * A(r)).exp() for w, r in zip(c, ex, strict=True)]
        u = A(k) + sum(val)
        v = sum(y * A(r) for y, r in zip(val, ex, strict=True))
        if pos == "3.28533":
            need(u - 4 * abs(v) > A(".014"))
        if pos == "2.98":
            need(u > A(".0145") and v > A("-.0045"))
        if pos == "4.1":
            need(u > A(".01745") and v > 0)
        print(
            "row",
            Q(pos),
            p,
            "floor",
            *(int((x * 10**12).floor().unique_fmpz()) for x in (u, v)),
        )


def propagate():
    h = A("2.98")
    need(12 * (-A("2.25") * h).exp() > A(".0145"))
    for c, T, target in [
        (".511418", "6", ".003094"),
        (".52", "6", ".003015"),
        (".511418", "5.12", ".00485"),
    ]:
        a = A(c)
        need(a * A(".01396") > A(".0045") and a < A("2.25"))
        factor = (-a * A(T)).exp()
        bounds = [
            12 * A(-4).exp(),
            A(".0145") * (h * a).exp(),
            A(".014") * (A("3.1") * a).exp(),
        ]
        low = min(x * factor for x in bounds)
        need(low > A(target))
        print("later", c, T, low.str(15))
    T = A("5.12")
    r = A(".370218")
    need(9 * A("-6.15").exp() > A(".01745") and (-r * T).exp() > A(".01745"))
    need((-r * 8 / 3).exp() > 9 * A(-4).exp())
    low = min(9 * A(-4).exp(), A(".01745") * (r * A("4.1")).exp()) * (-r * T).exp()
    need(low > A(".0119"))
    w = [(5 * A(x) * 2 / 3).exp() for x in (".003", ".0012", ".0012", ".0001")]
    full = (1 + low) * w[0]
    plus = (1 + A(".00485")) * sum(w) / 4
    need(plus < full and full < 2 * plus)
    result = plus * plus.sqrt() + (full - plus) * (full - plus).sqrt() - 1
    need(result > A("-4.168298720465").exp())
    print("full at 5.12", low.str(15), "early exact exponential floor", result.str(15))


if __name__ == "__main__":
    check((here / "lines.txt").read_text().splitlines(), list(map(coeffs, [0, 1])))
    propagate()
    print("PASS")
