"""A necessary rate for all paths accepted by balance/route.check_route.

The only binary floating point is a proposal for an improved heat rate
and for an abscissa bracketing a minimum. The inequalities are rational.
"""

from fractions import Fraction as Q
from functools import cache
from math import ceil, exp, log1p, factorial
from pathlib import Path
import sys

PARENT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PARENT / "shear"))
from rational import power, log_bounds, exponential, SCALE  # noqa: E402
from prove import phi  # noqa: E402
from costs import need, lo  # noqa: E402

START = Q(1, 100)
TIME = [Q()] + [Q(j, 4) for j in range(8, 97)]
GRID = 10**9
LN = log_bounds(Q(2))[1]


def down(t):
    return Q(t * GRID // 1, GRID)


def log1(t):
    return log_bounds(1 + t)[0]


@cache
def spatial(p, q, n, fixed, c):
    """Lower bound per unit cost. None rules out this source for this entire time cell."""
    need(p > 1 and q > 1 and c > 0, "parameters")
    if c >= (p - 1) * LN:
        return None

    def bound(groups):
        m = lo(c / p) - 1
        for _ in range(8 if groups > 1 else 12):
            a = groups * power(m / groups, p)[0]
            m = lo((c + log1(a)) / p) - 1
            need(0 < m < 1, "mass")
        if groups > 1 and fixed:
            # Test curvature only when the actual ratio is exactly q.
            z = power(m, p)[0]
            if p - 1 - z <= (p * q - 1) * (1 + z) ** 2 * power(m, p * (q - 1))[0]:
                return None
        pos = q * log1(groups * power(m / groups, p)[0])
        neg = log_bounds(1 + groups * power(m / groups, p * q)[1])[1]
        need(pos > neg, "positive slope")
        return (pos - neg) / c

    old = bound(1)
    improved = bound(n) if p <= 2 else None
    return old if improved is None else min(old, improved)


def step(sources, vols, inc, columns, a, b, fixed):
    """For each interval, return a lower bound on K(t)/(xt) for every call."""
    k = len(vols)
    out = [Q()]
    for j, t in enumerate(TIME[1:], 1):
        choices = []
        for z, start in sources:
            # Keep the common suffix. Either a settled increment or a same-time K is used.
            v = sum(min(inc[i], columns[i][j]) * Q(vols[-1], vols[i]) for i in range(start, k))
            need(v > 0, "suffix")
            slope = spatial(Q(a, z), Q(b, a), 6 if k == 1 else 3, fixed, v * t)
            if slope is not None:
                choices.append(down(slope * v))
        # A blocked call cannot occur here. The finite sentinel weakens later tests.
        out.append(min(choices, default=Q(1)))
    return out


def propose(y, q, d):
    """Propose a rational rate and a bracket. The check below does not trust this search."""
    a, r, m = map(float, (y, q, d))

    def minimum(b):
        left, right = 0.0, 50.0 / a
        for _ in range(45):
            u = (left + right) / 2
            if r * a / (1 + exp(a * u)) > b / (1 + exp(b * u)) + m:
                left = u
            else:
                right = u
        u = (left + right) / 2
        return r * log1p(exp(-a * u)) + m * u - log1p(exp(-b * u)), u

    low, high = 0.0, a
    if minimum(0)[0] > 1e-9:
        h = Q()
    else:
        for _ in range(36):
            b = (low + high) / 2
            if minimum(b)[0] > 1e-9:
                high = b
            else:
                low = b
        h = min(y, Q(ceil(high * 10**7), 10**7))
    u = Q(round(minimum(float(h))[1] * 10**10), 10**10)
    return h, u


def rate(y, q, d):
    """Certify q phi(y t)+dt >= phi(h t) on the whole half-line."""
    h, u = propose(y, q, d)
    need(0 <= h <= y, "rate")
    if h == y or q * y <= h + 2 * d:
        return h

    def weight(v, i):
        z = exponential(v)[i]
        return Q(z, SCALE + z)

    a, b = max(Q(), u - Q(1, 10**10)), u + Q(1, 10**10)
    need(q * y * weight(y * a, 0) > d + h * weight(h * a, 1), "falling", y, q, d, h)
    need(q * y * weight(y * b, 1) < d + h * weight(h * b, 0), "rising", y, q, d, h)
    need(q * phi(y * b)[0] + d * a > phi(h * a)[1], "minimum", y, q, d, h, u)
    return h


def envelope(col, y, q):
    """Lower-bound the secant contribution, then feed that bound back into its rate."""
    h = y
    for rounds in range(1, 26):
        vals = [a + phi(h * t)[0] / t for a, t in zip(col[:-1], TIME[1:], strict=True)]
        d = down(min(min(vals), col[-1]))
        need(d > 0, "increment")
        better = rate(y, q, d)
        if better >= h or not better:
            return d, min(h, better), rounds
        h = better
    return d, h, rounds


def path(sides, exact, stop, start=START):
    print("sides", *sides, "fixed" if exact else "or longer last side", flush=True)
    vols = [27]
    inc = [start]
    columns = [[start] * len(TIME)]
    sources = [(2, 0)]
    y = Q(1)
    for a, b in zip(sides, sides[1:]):
        for axis in range(3):
            col = step(sources, vols, inc, columns, a, b, exact or b != sides[-1])
            d, y, rounds = envelope(col, y, Q(b, a))
            k = len(vols)
            print(k, d * GRID // 1, y * GRID // 1, rounds, flush=True)
            if y == 0:
                need(k == stop, "stopping index", k, stop)
                return
            vols.append(a ** (2 - axis) * b ** (axis + 1))
            inc.append(d)
            columns.append(col)
        sources.append((a, len(vols) - 1))
    raise ArithmeticError(("inconclusive", sides, y))


def main():
    need(2 * SCALE < factorial(65) * 16**65 and 9 * SCALE < 4 * 3**217, "tails")
    print("step lower_secant upper_rate (x1e9) rounds")
    path([3, 4, 5, 6], True, 9)
    path([3, 4, 5, 7], False, 9)
    path([3, 4, 6, 7], False, 7)
    path([3, 4, 7], False, 6)
    print("necessary s/x <", START)


if __name__ == "__main__":
    main()
