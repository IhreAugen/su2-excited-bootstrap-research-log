"""Independent square checks on all local angular blocks.

This route scans the full bounded hypercube, contracts the maps with
highest-weight polynomials, then expands det(zI + D - |W|) by
permutations. Each nonzero permutation term has rational amplitude.
"""

from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import product
from math import prod, isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "recouple"))
from channels import weights, combine, verify


def bonds(a, b, ell):
    if any(abs(x - y) != 1 for x, y in zip(a, b)):
        return Q(0)
    w = prod(Q(x + 1, y + 1) for x, y in zip(a, b)) / 4
    for i in range(4):
        j = (i + 1) % 4
        w *= weights(a[i], a[j], b[i] - a[i], b[j] - a[j], ell[i])
    return w


def expand(g, D):
    # Each list in D is a rational diagonal, in physical units.
    n = len(g)
    ans = [[0] * (n + 1) for d in D]
    nonzero = [[i] + [j for j in range(n) if g[i][j]] for i in range(n)]

    def add(i, bits, sign, w, diag):
        if i == n:
            a, b = isqrt(w.numerator), isqrt(w.denominator)
            verify(a * a == w.numerator and b * b == w.denominator, "cycle square")
            val = sign * Q(a, b)
            for ds, poly in zip(D, ans):
                p = [val]
                for j in diag:
                    q = [Q(0)] * (len(p) + 1)
                    for k, t in enumerate(p):
                        q[k] += t * ds[j]
                        q[k + 1] += t
                    p = q
                for k, t in enumerate(p):
                    poly[k] += t
            return
        for j in nonzero[i]:
            if (bits >> j) & 1:
                continue
            s = (-1) ** ((bits >> (j + 1)).bit_count() + (i != j))
            add(
                i + 1,
                bits | (1 << j),
                s * sign,
                w * g[i][j] if i != j else w,
                diag if i != j else diag + [j],
            )

    add(0, 0, 1, Q(1), [])
    for p in ans:
        verify(p[-1] == 1 and min(p) >= 0, ("coefficients", p))
    return tuple(p.index(next(x for x in p if x)) for p in ans)


def scan():
    by = defaultdict(dict)
    for a in product(range(5), repeat=4):  # cas(5)=35 > 33
        q = sum((i + 1) ** 2 for i in a) - 4
        if q > 33:
            continue
        for ell in product(*(combine(a[i], a[(i + 1) % 4]) for i in range(4))):
            by[ell][a] = q
    tally = Counter()
    for ell, A in by.items():
        neighbors = {(a, b): bonds(a, b, ell) for a in A for b in A if a < b}
        slots = defaultdict(set)
        for a, q in A.items():
            for k in range(6):
                if q - 2 * k < 24:
                    slots[q - 2 * k].add(a)
        tally["nonempty"] += len(slots)
        for offset, U in slots.items():
            v = sorted(
                {
                    x
                    for (a, b), t in neighbors.items()
                    if t and a in U and b in U
                    for x in (a, b)
                }
            )
            n = len(v)
            if not n:
                continue
            tally["coupled"] += 1
            tally["max_size"] = max(tally["max_size"], n)
            mat = [[neighbors.get((min(a, b), max(a, b)), 0) for b in v] for a in v]
            diag = (
                [
                    Q(A[a] * [21, 21, 21, 28, 36, 36][(A[a] - offset) // 2], 504)
                    for a in v
                ],
                [Q(A[a] * 4223, 80000) for a in v],
            )
            for i, rankloss in enumerate(expand(mat, diag)):
                if rankloss:
                    tally["singular" + str(i)] += 1
                    tally["nullity" + str(i)] += rankloss
    print("highest weights", len(by), sum(map(len, by.values())), dict(tally))
    return tally


if __name__ == "__main__":
    tally = scan()
    from strip import audit

    verify(tally == audit(), "totals")
