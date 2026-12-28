"""Spatial half-shift inequality and path verifier, using rational enclosures only."""

import argparse
from functools import cache
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "separate"))
from prove import verify, demand, SCALE, exponential  # noqa: E402
from check import up  # noqa: E402


def mantissa(v):
    """Bounds for log(v) on [1,2] in units 1/SCALE."""
    demand(1 <= v <= 2, "mantissa")
    s = (v - 1) / (v + 1) * SCALE
    a = b = s // 1
    c = d = -(-s // 1)
    low, high = a * a, c * c
    for j in range(3, 216, 2):
        b = b * low // (SCALE * SCALE)
        d = up(d * high, SCALE * SCALE)
        a += b // j
        c += up(d, j)
    return 2 * a, 2 * c + 1


LOG2 = mantissa(Q(2))


@cache
def log_bounds(x):
    """Exact dyadic normalization. The first omitted power of the atanh series is 217."""
    demand(0 < x <= 2, "log range")
    x = Q(x)
    n = max(0, x.denominator.bit_length() - x.numerator.bit_length())
    if x * 2**n < 1:
        n += 1
    a, b = mantissa(x * 2**n)
    return Q(a - n * LOG2[1], SCALE), Q(b - n * LOG2[0], SCALE)


def exp_up(z):
    demand(0 <= z <= 1, "exp range")
    v = exponential(z)[0]
    demand(v > 0, "positive denominator")
    return Q(up(SCALE * SCALE, v), SCALE)


@cache
def power(x, p):
    demand(0 <= x <= 1 and p > 0, "power range")
    if not x:
        return Q(0), Q(0)
    a, b = log_bounds(x)
    return Q(exponential(-p * a)[0], SCALE), Q(exponential(max(0, -p * b))[1], SCALE)


def root_lo(x):
    if x <= 0:
        return Q()
    return Q(isqrt(x * SCALE**2 // 1), SCALE)


def refine(cost, H, p, q, w):
    """All masses here are ratios to the top spatial weight before the p-th power."""
    demand(1 < p <= 2 and q > 1 and w > 0 and min(cost, H) >= 0, "parameters")
    z = Q(exponential(p * w)[1], SCALE)

    def caps(z):
        v = log_bounds(1 + z)[1]
        m = exp_up((cost + v) / p) - 1
        e = exp_up((2 * H + v) / p)
        left = max(Q(), (m + 1 - e) / 2)
        right = min(m, (m + 1 - root_lo(2 - e * e)) / 2)
        demand(0 <= left <= right <= m <= 1, "sector masses")
        return m, left, right

    def moment(m, y, b, index):
        return power(m - y, b)[index] + 2 * power(y / 2, b)[index]

    for _ in range(8):
        m, lo, hi = caps(z)
        z = min(z, max(moment(m, y, p, 1) for y in (lo, hi)))
    m, lo, hi = caps(z)
    a = power(m, p)[1]
    demand(p - 1 - a > (p * q - 1) * (1 + a) ** 2 * power(m, p * (q - 1))[1], "convexity")

    def endpoint(y):
        x = moment(m, y, p, 1)
        X = moment(m, y, p * q, 0)
        return q * log_bounds(1 + x)[1] - log_bounds(1 + X)[0]

    return max(endpoint(lo), endpoint(hi))


def check(item):
    return verify(item, refine=refine)


def book(path=HERE / "paths.json"):
    return json.loads(path.read_text())


def run(path):
    print("s g steps heat spatial shifted start_of_doubling S_ceiling_x1e30 first_use")
    for item in book(path):
        n, m, k, h, v = check(item)
        count = sum(len(row) == 6 for row in item["space"])
        first = min(Q(row[1]) for row in item["space"] if row[2] == -1)
        demand(first >= 2 and count > 0, "shifted path")
        print(item["budget"], item["gap"], n, m, k, count, h, v, first, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, nargs="?", default=HERE / "paths.json")
    run(parser.parse_args().path)
