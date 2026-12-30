"""Check the subgroup map; recover each tangent from the 64 raw sign
coefficients. Use independent interval arithmetic for the anchor tests."""

from itertools import combinations, product
from collections import Counter
from fractions import Fraction as Q
from flint import arb, ctx

ctx.prec = 256

G = range(8)


def need(cond, *xs):
    if not cond:
        raise ArithmeticError(xs)


def sign(a, b):
    return -1 if (a & b).bit_count() % 2 else 1


def subgroups():
    cases = 0
    for size in (1, 2, 4, 8):
        for H in combinations(G, size):
            if not all((r ^ s) in H for r, s in product(H, repeat=2)):
                continue
            K = H if 1 in H else tuple(sorted(k & 6 for k in H))
            need(
                len(set(K)) == size
                and all((x ^ y) in K for x, y in product(K, repeat=2))
            )
            # Evaluate the inequality on each y-transfer character, separately
            # for each value of the two bits that are held fixed.
            for i, t, base, c in product(range(2), range(2), range(0, 8, 2), G):
                before = sum(
                    sign(i + 2 * (k & 1) + 4 * t, c) for k in H if k & 6 == base
                )
                after = sum(sign(2 * (k & 1), c) for k in K if k & 6 == base)
                need(before <= after)
                cases += 1
    print("y Fourier cases", cases)
    need(cases == 2048)


def assemble(params, proj):
    x, s, a, b, t = (Q(k, 1000) for k in params)
    weights = Counter()
    cost = 1 + (x**3 + s**3) / 2
    charged = Q()
    # The seven nonzero characters are indexed by the same bits as the seams.
    for h in G:
        i, j = h & 1, (h >> 1) & 1
        outer = Q(3, 16) * (x + s * sign(h, 1))
        need(outer > 0)
        lam = {0: [a, b][i], 1: t, 2: t}
        allowed = [c for c in G if sign(c, j) > 0]
        cost += outer * sum(v**3 / 2 for c, v in lam.items() if c in allowed)
        n = sum(c >= 4 for c in allowed)
        # Character sum for the k2-odd modes. For j=1 this has
        # coefficients 1/2 on each of the two magnetic yz choices.
        for mx, my in product(range(2), repeat=2):
            z = sum(sign(c, mx + 2 * my) for c in allowed if c >= 4)
            need(z >= 0 and (mx + 2 * my != 0 or z == n))
        if i == 0:
            charged += outer * n
        for k, e in product(G, range(1 + proj)):
            m = (k & 3) + 4 * i
            f = e + 2 * ((h >> 2) & 1) + (k & 4)
            w = (
                outer
                * Q(3, 16)
                * sum(sign(k, c) * v for c, v in lam.items() if c in allowed)
            )
            for charge in G:
                weights[m, charge] += w * sign(f, charge) / (1 + proj)
    need(all(w >= 0 for w in weights.values()))
    terms = Counter()
    for (m, charge), w in weights.items():
        need(not w if charge > 1 or (charge == 1 and proj) else w > 0)
        if charge == 0:
            terms[m.bit_count()] += w
    return [terms[k] for k in range(4)] + [charged], cost


def ball(v):
    q = Q(v)
    return arb(q.numerator) / q.denominator


def main():
    subgroups()
    lambdas = [
        (Q(k, 10**7) + Q(27482, 10**6) * Q(4, 9))
        for k in (50344, -65440, -175790, -281050)
    ]
    lambdas.append((lambdas[0] - Q(3, 2)) * Q(3, 2))
    for row in [
        (1003, 165, 1009, 992, 130),
        (1005, 200, 1015, 986, 170),
        (1007, 220, 1018, 984, 180),
    ]:
        terms, cost = assemble(row, 0)
        need((terms, cost) == assemble(row, 1) and min(terms) > 0)
        print("raw coefficients", row, *map(str, terms), "cost", cost)

        def f(u, d=0):
            return sum(
                ball(w * (r if d else 1)) * (ball(r) * ball(u)).exp()
                for w, r in zip(terms, lambdas, strict=True)
            ) - (0 if d else ball(cost))

        q = Q(3101, 1000)
        if row[0] == 1003:
            need(
                f(q, 1) > 0
                and f(q) - (ball(q) - ball(Q(8, 3))) * f(q, 1) > ball(".01504")
            )
            need(f(4) > ball(".018"))
        if row[0] == 1005:
            need(f(5) > ball(".02532") and f(5, 1) > 0)
        for s in (q, 4, 5, Q("5.5"), 6):
            print(str(s), f(s).str(17), f(s, 1).str(17))

    def lower(H, c, k, v):
        # Use the true intersection of the two exponential envelopes.
        point = (ball(k) / ball(v)).log() / ball(H)
        need(point > 4 / ball(H) and point < 6)
        return min(
            ball(v) * (-ball(c) * (6 - point)).exp(), k * (-4 - 6 * ball(c)).exp()
        )

    for c in (".511418", ".531"):
        v = lower("2.25", c, 12, ".015")
        need(v > ball(".003"))
        print("propagation to 6", c, v.str(18))
    # At the late limit use the simple cut points 4 and 2.97
    T = ball(".01536") / ball(".003")
    u = ball("2.97")
    v = ball(".015") * ((u - T) * ball(".511418")).exp()
    w = ball(".018") * ((4 - T) * ball(".370218")).exp()
    need(12 * (-u * 9 / 4).exp() > ball(".015") and 9 * arb(-6).exp() > ball(".018"))
    a = (1 + w) * (ball(".003") * 10 / 3).exp()
    d = (
        (1 + v)
        * sum((ball(r) * 10 / 3).exp() for r in (".003", ".0012", ".0012", ".0001"))
        / 4
    )
    gap = d * d.sqrt() + (a - d) * (a - d).sqrt() - 1 - (-ball("4.168298720465")).exp()
    need(d < a < 2 * d and gap > 0)
    print("fixed path early excess exceeds", gap.str(15))
    print("PASS subgroup comparison, sign extraction and continuous anchor limits")


if __name__ == "__main__":
    main()
