"""Scalar inequalities of the article. Python >= 3.10, rational arithmetic.

No experimental target gap or precomputed scalar sequence is an input.
All arrays use the order as index, including the unused zero slot.
"""

from fractions import Fraction as F
from math import ceil, floor, isqrt

POINTS = tuple(
    map(F, ("1/5", "21/100", "11/50", "2/9", "223/1000", "22309/100000", "2231/10000", "1/4"))
)


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def upward(x, scale):
    return F(ceil(scale * x), scale)


def prefix(totals):
    """Rational ledger totals -> deliberate outward rounding for print."""
    check(len(totals) == 7 and totals[0] == 0, "orders 1 to 6 required")
    return [upward(x, 100 if i == 6 else 1000) if i > 2 else x for i, x in enumerate(totals)]


def extend(a, n, scale=10**12):
    """Only the scalar convolution is iterated. The input includes powers of r."""
    b = list(a)
    for k in range(len(b), n + 1):
        normal = sum(b[i] * b[k - i] for i in range(1, k))
        reduced = normal * (1 - F(4, 27 * k + 24))
        b.append(upward(reduced, scale) if scale else reduced)
    return b


def leakage(a):
    n = len(a) - 1
    s = sum(a)
    j = sum(a[i] * a[k] for i in range(1, n + 1) for k in range(n - i + 1, n + 1))
    return s, j, s * (1 - s) + j


def ceiling(s, b, scale=10**6):
    """Round (1-sqrt(1-4B))/2 up by rounding the subtracted root down."""
    if s >= F(1, 2) or b > F(1, 4):
        return None
    x = (F(1, 4) - b) * scale**2
    d = F(1, 2) - F(isqrt(x.numerator // x.denominator), scale)
    check(s <= d <= F(1, 2) and d * (1 - d) >= b, ("infeasible root", s, b, d))
    return d


def column(energy, a, d):
    """Separate first-order plaquette column, then the general support estimate."""
    losses = [
        F(47, 208) if i == 1 and energy == 3 else F(4, 27 * i + 12 * energy + 15)
        for i in range(1, len(a))
    ]
    gain = sum(x * y for x, y in zip(a[1:], losses, strict=True))
    return energy * (1 - 2 * d + 2 * gain)


def report(a, d=None):
    s, j, b = leakage(a)
    row = dict(s=str(s), J=str(j), B=str(b), length=len(a) - 1, coefficients=list(map(str, a[1:])))
    if d is None:
        d = ceiling(s, b)
    if d is None:
        return dict(row, status="no scalar certificate")
    slack = (d - s) * (1 - d - s) - j
    check(s <= d <= F(1, 2) and slack >= 0, ("tail", d, slack))
    p, q = [column(e, a, d) for e in (F(3), F(9, 2))]
    check(min(p, q) > 0, ("nonpositive", p, q))
    return dict(
        row,
        status="certified",
        d=str(d),
        slack=str(slack),
        P=str(p),
        Q=str(q),
        floor_thousandths=floor(1000 * min(p, q)),
    )


def analytic():
    r = F(1, 5)
    t = 4 * r / 3
    # Compute the exact two-face coefficient from the two types of pair.
    same = F(9, 4) * F(2, 3)
    adjacent = F(3, 2) * (1 + F(35, 39))
    c = F(2, 3) * (same + 6 * adjacent) / 16
    return report(extend([F(), t, c * t * t], 3, scale=None), F(191, 400))


def evaluate(totals):
    base = prefix(totals)
    runs = {}
    for r in POINTS:
        a = [x * r**i for i, x in enumerate(base)]
        runs[str(r)] = report(extend(a, 64))
    old = {}
    for r in map(F, ("2/9", "223/1000", "1/4")):
        a = [x * r**i for i, x in enumerate(totals)]
        s, j, b = leakage(a)
        d = ceiling(s, b, 6 * 10**12)
        old[str(r)] = {
            "s": str(s),
            "J": str(j),
            "B": str(b),
            "unweighted_floor_1e12": None if d is None else floor(3 * (1 - 2 * d) * 10**12),
        }
    return dict(
        ledger=list(map(str, totals[1:])),
        rounded=list(map(str, base[1:])),
        analytic=analytic(),
        legacy=old,
        weighted=runs,
    )


if __name__ == "__main__":
    import json
    import sys

    coefficients = [F()] + [F(x) for x in sys.argv[1:]]
    print(json.dumps(evaluate(coefficients), indent=2))
