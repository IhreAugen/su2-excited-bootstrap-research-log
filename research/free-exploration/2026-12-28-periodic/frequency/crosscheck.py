"""Checks of the univariate forms without using the polynomial trial recursion."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path
from rational import Q, read_table, guard
from gaps import reduced
from chambers import chamber
from limit import front, triple
from symbols import Laplace


def at_zero():
    def inner(a, b):
        z = F()
        for p, (l0, h) in a.items():
            for q, (r, t) in b.items():
                s = p + q + 3
                z += l0 * r / s + (l0 * t + r * h) / s**2 + 2 * h * t / s**3
        return z / 4

    one = {F(): (F(1), F())}
    g = front.step(one)
    v = front.step(g)
    for k in [946236000, 946236000, 285215000, 114411000]:
        w = front.step(v)
        v = {
            p: tuple(x * 900000000000 - y * k for x, y in zip(w.get(p, (0, 0)), v.get(p, (0, 0))))
            for p in sorted(set(w) | set(v))
        }
    h = front.step(v)
    u, x, z = inner(v, v), inner(v, h), inner(h, h)
    d, c = Laplace("self").form(v), Laplace("side").form(v)
    return {
        n: Q(val.numerator, val.denominator) for n, val in zip("UXZGDC", (u, x, z, triple(h, g), d, c))
    }


def check_point(table, expected, z):
    guard(expected.keys() == table.keys(), "sections")
    for name, val in expected.items():
        a, b = table[name]
        guard(b(z) and val * b(z) == a(z), (name, z))
    print("all six forms OK at", z, flush=True)


def direct(data, p, q, w):
    """Integrate each original chamber at X=w real (imaginary frequency).
    The factor is exp(-w*(x_J - x_I)). No partial fraction splitting.
    """
    total = Q(0)
    for left, right, row in data:
        for rates, weight in row.items():
            t = Q(weight.numerator, 16 * weight.denominator)
            for k, r in enumerate(rates):
                shift = sum(i > k for i in right) - sum(i > k for i in left)
                rate = r + 2 * w * shift
                if left[0] <= k < left[1]:
                    rate += 12 + 4 * p
                if right[0] <= k < right[1]:
                    rate += 12 + 4 * q
                guard(rate > 0, "positive Laplace parameters")
                t *= 4
                t /= rate
            total += t
    return total


def transformed(data, w):
    """Compute the Laplace pairing via all six external orders (no symmetry)."""

    @cache
    def value(alpha, p):
        r, j = alpha
        return (4 / (r + 4 * p)) ** (j + 1)

    by_order = []
    for word, terms in data.items():
        factors = []
        for k in range(1, 4):
            shift = word[k:].count("J") - word[k:].count("I")
            factors.append((word[:k].count("I") == 1, word[:k].count("J") == 1, w * shift / 2))
        rows = [(a, b, c, Q(v.numerator, 4 * v.denominator)) for (a, b, c), v in terms.items()]
        by_order.append((factors, rows))

    def form(p, q):
        result = Q(0)
        for factors, rows in by_order:
            d, e, f = (s + (p + Q(3, 2)) * i + (q + Q(3, 2)) * j for i, j, s in factors)
            result += sum(v * value(a, d) * value(b, e) * value(c, f) for a, b, c, v in rows)
        return result

    return form


def direct_gram(v, w):
    """Apply first the Gram right factor and then the left one at X=w."""
    res = Counter()
    for p, b in v.items():
        a = sum(i / (3 + p - i * w / 2) for i in [-1, 1]) * b / (4 * w)
        for d, c in ((Q(3, 2), Q(9, 16)), (Q(7, 2), Q(3, 16))):
            for i in [-1, 1]:
                y = i * w / 2
                weight = (a * i * c / w) / (p + d + y)
                res[-y] += weight
                res[p + d] -= weight
    return {k: t for k, t in res.items() if t}


def special(table, w):
    v = {Q(0): Q(1)}
    z = -w * w
    for _ in range(2):
        v = direct_gram(v, w)
    for a, b, c, d in [(946236000, 103781738, -162284, 4439)] * 2 + [
        (285215000, 31121721, -61827, 2311),
        (114411000, 12595993, -13341, 1476),
    ]:
        t = direct_gram(v, w)
        shift = a + b * z + c * z * z
        scale = (100000 + d * z) * (9 + z) * 10**6
        v = {p: scale * t.get(p, 0) - shift * v.get(p, 0) for p in set(v) | set(t)}
    t = direct_gram(v, w)

    def form(lf, rf, entry):
        return sum(a * b * entry(p, q) for (p, a), (q, b) in product(lf.items(), rf.items()))

    def moment(p, q):
        return 1 / (4 * (p + q + 3))

    def adjacent(p, q):
        k = p + q + 3
        return sum(
            c * (1 / (k + d) - 1 / k + d / k**2) / d**2 / 144
            for d, c in [(Q(3, 2), Q(9, 16)), (Q(7, 2), Q(3, 16))]
        )

    checks = {
        "U": form(v, v, moment),
        "X": form(v, t, moment),
        "Z": form(t, t, moment),
        "G": form(t, t, adjacent),
    }
    for name, label in (("self", "D"), ("side", "C")):
        raw = list(chamber(name))
        entry = transformed(reduced(name), w)
        for p, q in [(Q(0), Q(0)), (Q(3, 2), Q(7, 2)), (Q(1, 3), Q(2, 5))]:
            guard(entry(p, q) == direct(raw, p, q, w), (name, p, q, "Laplace mismatch"))
        print("raw vs reduced at three parameters", name, flush=True)
        checks[label] = form(v, v, entry)
    check_point(table, checks, z)


if __name__ == "__main__":
    table = read_table(Path(__file__).with_name("quadratics.json.xz"))
    check_point(table, at_zero(), 0)
    special(table, Q(1, 2))
