"""Exact single-face bounds at six consecutive high kinetic levels.

Each fixed tuple of four spectator spins has scalar transitions.  A
diagonal congruence by square roots turns the absolute matrix rational.
The second check enumerates every tuple anew and works with highest
weight contractions and characteristic polynomials, without that change
of basis.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt

COEF = (Q(1, 6),) * 3 + (Q(2, 9), Q(2, 7), Q(2, 7))
# A second, nearly optimal constant for a flat strip.
FLAT = (Q(21115, 10**5),) * 6


def must(ok, *where):
    if not ok:
        raise ArithmeticError(where)


def cas(a):
    return a * (a + 2)


def levels(cap, length=4):
    if not length:
        yield ()
        return
    for a in range(isqrt(1 + cap)):
        for rest in levels(cap - cas(a), length - 1):
            yield (a,) + rest


def corners(v):
    return zip(v, v[1:] + v[:1])


def cornerspins(a):
    return product(*(range(abs(i - j), i + j + 1, 2) for i, j in corners(a)))


def jump(a, b, ell):
    num = 1
    den = 1024
    for (i, j), (u, v), w in zip(corners(a), corners(b), ell, strict=True):
        must(abs(i - u) == 1)
        num *= 2 * (u + 1) * (v + 1) - (u - i) * (v - j) * (cas(w) - cas(i) - cas(j))
        den *= (i + 1) * (u + 1)
    must(0 <= num <= den)
    return Q(num, den)


def sqrtq(s):
    r = Q(isqrt(s.numerator), isqrt(s.denominator))
    must(r * r == s, s)
    return r


def diagonal(g):
    """Find positive rationals w so that w_i w_j |T_ij|^2 are squares."""
    n = len(g)
    w = [None] * n
    for j in range(n):
        if w[j] is not None:
            continue
        w[j] = Q(1)
        todo = [j]
        while todo:
            i = todo.pop()
            for k, x in enumerate(g[i]):
                if x and w[k] is None:
                    w[k] = w[i] * x
                    todo.append(k)
    return w


def check_psd(A):
    n = len(A)
    zeros = 0
    for i in range(n):
        d = A[i][i]
        must(d >= 0, "pivot", d)
        if not d:
            must(not any(A[i][i:]), "nonzero off-diagonal")
            zeros += 1
            continue
        for j in range(i + 1, n):
            if not A[j][i]:
                continue
            r = A[j][i] / d
            for k in range(i + 1, n):
                A[j][k] -= r * A[i][k]
    return zeros


def audit():
    groups = defaultdict(list)
    for a in levels(33):
        for ell in cornerspins(a):
            groups[ell].append(a)
    tally = Counter()
    for ell, states in sorted(groups.items()):
        q = {a: sum(map(cas, a)) for a in states}
        edges = {}
        for a in states:
            for b in product(*[(i - 1, i + 1) for i in a]):
                if b in q:
                    t = jump(a, b, ell)
                    must(t == jump(b, a, ell))
                    if t:
                        edges[a, b] = t
        for offset in range(-10, 24):
            rows = {
                a
                for a in states
                if 0 <= q[a] - offset <= 10 and not (q[a] - offset) % 2
            }
            if not rows:
                continue
            tally["nonempty"] += 1
            v = sorted({a for a, b in edges if a in rows and b in rows})
            if not v:
                continue
            must(all(q[a] > 0 for a in v))
            tally["coupled"] += 1
            tally["max_size"] = max(tally["max_size"], len(v))
            G = [[edges.get((a, b), Q()) for b in v] for a in v]
            w = diagonal(G)
            root = [[sqrtq(u * t * p) for t, p in zip(w, row)] for u, row in zip(w, G)]
            for index, c in enumerate((COEF, FLAT)):
                H = [[-x for x in row] for row in root]
                for i, a in enumerate(v):
                    H[i][i] += w[i] * q[a] * c[(q[a] - offset) // 2] / 4
                zero = check_psd(H)
                if zero:
                    tally["singular" + str(index)] += 1
                    tally["nullity" + str(index)] += zero
    print(
        "spectator tuples",
        len(groups),
        "label tuples",
        sum(map(len, groups.values())),
        dict(tally),
    )
    return tally


def energy(q):
    return (Q(q, 4) + 54 * Q(97114, 10**6)) / Q(1072, 1000)


def gain(e, b, z):
    t = e * e / b
    u = e * (2 - e)
    a = u - t * (1 + z * z)
    h = u - 2 * t * z
    must(0 <= e <= 1 and b > 0 and h >= 0, "multiplier")
    return a, h


def high():
    m = Q(32929, 10**5)
    e, b, z = Q(5986, 10**6), Q(88926, 10**7), Q(4766, 10000)
    a, h = gain(e, b, z)
    must(1 + b < Q(1072, 1000))
    for start in (42, 43):
        d = []
        for i, c in enumerate(COEF):
            q = start + 2 * i
            d.append(Q(q, 4) + Q("4.47") - (1 - a) * energy(q) - h * c * q)
        q = start + 12
        d.append(Q(q, 4) + Q("4.47") - (1 + b) * energy(q))
        print("threshold", start, "floors x 1e9", *(int(t * 10**9) for t in d))
        must(min(d) > m, d)
    # A witness for the relaxation with a single scalar pressure and the
    # two strip restrictions, not for the physical Hamiltonian.
    u = Q(7) / energy(42)
    must(0 < u < 1 and u * energy(54) <= 9 and min(COEF + FLAT) >= Q(1, 6))
    A = Q(42, 4) + Q("4.47") - 7
    B = Q(54, 4) + Q("4.47") + u * energy(54)
    top = Q(32930, 10**5)
    det = (A - top) * (B - top) - energy(42) * energy(54) * (1 - u * u)
    must(det < 0, det)
    print("two-level determinant at", top, det)


if __name__ == "__main__":
    audit()
    high()
