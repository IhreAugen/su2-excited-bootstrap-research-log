"""Integer and rational proof checker for the four-dimensional box paths."""

import argparse
import json
from pathlib import Path
from fractions import Fraction as R
from math import factorial, prod
from functools import cache

SCALE = 10**86


def demand(ok, where):
    if not ok:
        raise ArithmeticError(where)


def up(n, d):
    return -((-n) // d)


@cache
def exponential(t):
    """Enclose SCALE exp(-t) by reduction, positive series, inversion and squaring."""
    demand(t >= 0, t)
    squares = 0
    while 16 * t > 1:
        squares += 1
        t /= 2
    n, d = t.numerator, t.denominator
    lo = hi = v = w = SCALE
    for k in range(1, 65):
        v = v * n // (d * k)
        w = up(w * n, d * k)
        lo += v
        hi += w
    # First omitted term times two bounds the entire remainder, in grid units.
    hi += 1
    v, w = SCALE**2 // hi, up(SCALE**2, lo)
    for _ in range(squares):
        v, w = v * v // SCALE, up(w * w, SCALE)
    return v, w


def softplus(t):
    """Enclose log(1+exp(-t)) by the series for twice atanh."""
    lo, h = exponential(t)
    demand(0 <= lo <= h <= SCALE, ("exponential", t))
    x = lo * SCALE // (2 * SCALE + lo)
    y = up(h * SCALE, 2 * SCALE + h)
    v = x
    w = y
    a = b = 0
    for k in range(1, 216, 2):
        a += v // k
        b += up(w, k)
        v = v * x * x // SCALE**2
        w = up(w * y * y, SCALE**2)
    # First omitted power is 217 and exp(-t)/(2+exp(-t)) <= 1/3.
    return R(2 * a, SCALE), R(2 * b + 1, SCALE)


@cache
def two(t, p):
    demand(t >= 0 and p > 1, (t, p))
    a, b = softplus(t)
    c, d = softplus(p * t)
    return p * a - d, p * b - c


def verify(cert):
    a, b = cert["start"], cert["finish"]
    s, g = R(cert["cap"]), R(cert["gap"])
    demand(type(a) is int and type(b) is int and 3 <= a < b and s > 0 and g > 0, "data")
    boxes = [(a,) * 4, (b,) * 4]
    cost = [s]

    def accumulated(h, k):
        """V_k times the telescoping drop in log partition function per volume."""
        return prod(boxes[k]) * sum(cost[i] / prod(boxes[i + 1]) for i in range(h, k))

    for k, (to, j, t, u) in enumerate(cert["path"], start=1):
        i = (k - 1) % 4
        x = boxes[k]
        demand(type(to) is int and to > x[i] and type(j) is int and 0 <= j < k, ("step", k))
        p, q = R(x[i], boxes[j][i]), R(to, x[i])
        t, u = R(t), R(u)
        demand(p > 1 and t > 0 and u > 0, ("predecessor", k))
        demand(accumulated(j, k) < two(t, p)[0], ("input", k, t, p))
        demand(two(p * t, q)[1] < u, ("output", k, t, p, q))
        boxes.append(x[:i] + (to,) + x[i + 1 :])
        cost.append(u)

    # The last seven comparisons start at a spatial cube, and double four
    # coordinates in sequence, then the first three of them again.
    n = len(boxes) - 8
    x = boxes[n]
    demand(n >= 1 and (n - 1) % 4 == 0 and len(set(x[1:])) == 1, "tail geometry")
    for j in range(7):
        y, z = boxes[n + j : n + j + 2]
        demand(z == tuple(c * 2 if i == j % 4 else c for i, c in enumerate(y)), "tail step")
    m = max(accumulated(j, j + 4) for j in range(n, n + 4))
    demand(0 < m <= R(1, 32), ("basin", m))
    demand(8 * m * SCALE < exponential(g * x[0] / a)[0], ("tail rate", m))

    last = a - 1
    for first, high, i, j in cert["coverage"]:
        demand(all(type(t) is int for t in (first, high, i, j)), "integer endpoints")
        demand(0 <= i < j < len(boxes) and last + 1 == first <= high, "interval")
        y, z = boxes[i], boxes[j]
        demand(
            max(y[1:]) <= first <= high <= min(z[1:]) and z[0] > y[0], ("interpolation", first, high)
        )
        v = accumulated(i, j) * high**3 / prod(z[1:])
        demand(v < two(g * y[0] / a, R(z[0], y[0]))[0], ("gap", first, high))
        last = high
    demand(last == x[-1] - 1, ("missing sizes", last, x))
    return n, x, m


def run(path):
    demand(2 * SCALE < factorial(65) * 16**65, "exponential remainder")
    demand(9 * SCALE < 4 * 3**217, "log remainder")
    book = json.loads(path.read_text())
    print("a b S_max Tgap steps coverage_rows tail_time tail_space M_ceiling_times_1e27")
    for c in book:
        n, x, m = verify(c)
        print(
            c["start"],
            c["finish"],
            c["cap"],
            c["gap"],
            n + 6,
            len(c["coverage"]),
            x[0],
            x[-1],
            up(m.numerator * 10**27, m.denominator),
        )
    print(
        "certificates",
        len(book),
        "propagated edges",
        sum(len(c["path"]) for c in book),
        "size intervals",
        sum(len(c["coverage"]) for c in book),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", type=Path, nargs="?", default=Path(__file__).with_name("paths.json"))
    run(ap.parse_args().path)
