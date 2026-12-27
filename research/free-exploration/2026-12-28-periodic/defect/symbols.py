"""Finite bivariate Laplace transform of the marked interval kernels.

Plug the differences x=4p, y=4q into a quotient of integer polynomials.
No interpolation. Rates where neither interval is active are constants.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from math import prod, lcm

from chambers import guard, profile


def polynomial(keys):
    out = [1]
    for r in keys:
        out = [r * p + q for p, q in zip(out + [0], [0] + out)]
    return out


def horner(coeff, x):
    v = d = dd = 0
    for z in reversed(coeff):
        dd = dd * x + 2 * d
        d = d * x + v
        v = v * x + z
    return v, d, dd


def common(pieces):
    """Produce the exact numerator, denominator and scalar content."""
    family = Counter()
    rates = [Counter() for _ in range(3)]
    for key, coeff in pieces.items():
        row = tuple(tuple(a for a, i, j in key if i + 2 * j == n) for n in (1, 2, 3))
        family[row] += coeff * 4 ** len(key) / prod(a for a, i, j in key if not i + j)
        for n, k in enumerate(row):
            rates[n] |= Counter(k)
    guard(rates[0] == rates[1], "interchange of I,J")
    D = lcm(*(a.denominator for a in family.values()))

    @cache
    def missing(i, k):
        c = rates[i] - Counter(k)
        return polynomial(c.elements())

    buckets = defaultdict(Counter)
    for (r, t, u), w in family.items():
        if not w:
            continue
        scale = w.numerator * (D // w.denominator)
        out = buckets[u]
        for i, a in enumerate(missing(0, r)):
            ax = scale * a
            for j, b in enumerate(missing(1, t)):
                out[i, j] += ax * b
    powers = [Counter() for _ in range(sum(rates[2].values()) + 1)]
    for k, coeff in buckets.items():
        for idx, t in enumerate(missing(2, k)):
            tgt = powers[idx]
            for ij, m in coeff.items():
                tgt[ij] += m * t
    # Horner in (x+y).
    vec = {}
    for row in reversed(powers):
        for (i, j), v in vec.items():
            row[i + 1, j] += v
            row[i, j + 1] += v
        vec = {k: v for k, v in row.items() if v}
    n = 1 + max(i for i, j in vec)
    guard(all(vec.get((j, i)) == v for (i, j), v in vec.items()), "kernel symmetry")
    numerator = [[vec.get((i, j), 0) for j in range(n)] for i in range(n)]
    return D, polynomial(rates[0].elements()), polynomial(rates[2].elements()), numerator


class Laplace:
    def __init__(self, name):
        self.pieces, self.norm = profile(name)
        self.D, self.P, self.R, self.N = common(self.pieces)
        print(
            name,
            "rational transform",
            len(self.pieces),
            "denominator degrees",
            len(self.P) - 1,
            len(self.R) - 1,
            "numerator dimension",
            len(self.N),
            flush=True,
        )

    @cache
    def at_x(self, x):
        a, b = zip(*(horner(v, x)[:2] for v in self.N))
        return a, b

    @cache
    def kernel(self, p, q):
        x, y = int(4 * p), int(4 * q)
        guard((x, y) == (4 * p, 4 * q), "quarter lattice")
        a, ax, _ = horner(self.P, x)
        b, by, _ = horner(self.P, y)
        c, cx, cxy = horner(self.R, x + y)
        D = self.D * a * b * c
        L = Q(ax, a) + Q(cx, c)
        M = Q(by, b) + Q(cx, c)
        cross = Q(cxy, c) - Q(cx, c) ** 2
        row, col = self.at_x(x)
        z, zy, _ = horner(row, y)
        zx, zxy, _ = horner(col, y)
        return (
            Q(z, D),
            -4 * (zx - z * L) / D,
            -4 * (zy - z * M) / D,
            16 * (zxy - zx * M - zy * L + z * (L * M - cross)) / D,
        )

    def direct(self, p, q):
        """Use the moments of independent exponential gaps as a cross-check."""
        result = [Q()] * 4
        for key, a in self.pieces.items():
            g = [(Q(4, r + 4 * i * p + 4 * j * q), i, j) for r, i, j in key]
            F = a * prod(w for w, i, j in g)
            u = sum(w for w, i, j in g if i)
            v = sum(w for w, i, j in g if j)
            uv = u * v + sum(w * w for w, i, j in g if i * j)
            for k, t in enumerate((1, u, v, uv)):
                result[k] += F * t
        return tuple(result)

    def form(self, trial):
        total = Q()
        for p, (a, b) in trial.items():
            for q, (c, d) in trial.items():
                if p > q:
                    continue
                k, u, v, h = self.kernel(p, q)
                total += (1 if p == q else 2) * ((a * k + b * u) * c + (a * v + b * h) * d)
        return total


if __name__ == "__main__":
    for name in ("side", "self"):
        op = Laplace(name)
        for p, q in ((0, 0), (1, Q(7, 2)), (Q(3, 2), Q(3, 2))):
            v = op.kernel(p, q)
            guard(v == op.direct(p, q), (name, p, q))
            print(name, p, q, *v, flush=True)
