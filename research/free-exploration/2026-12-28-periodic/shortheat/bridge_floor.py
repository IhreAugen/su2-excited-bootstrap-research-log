"""No single pressure transfer of the two specified forms from r_aux<=0.83.
The residual pressure and the auxiliary heat input may both be exact.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import floor
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / n) for n in ("ratios", "eighth")]
from check import SCALE, exponential, demand
from moments8 import inputs

Y = [
    [100000, 82999, 68887, 57165, 47463, 39565, 32688, 26286, 19052],
    [100000, 144668, 208647, 299379, 430247, 622087, 843901, 1045798, 1056151],
    [0, 100000, 152807, 194459, 233104, 273263, 305819, 320319, 284949],
]
R = Q(".83")
C = Q(".46314")
B = Q("4.51736")


@cache
def lower(x):
    if x > 0:
        return Q(SCALE, exponential(x)[1])
    return Q(exponential(-x)[0], SCALE)


def upper(x):
    return 1 / lower(-x)


def vectors():
    _, N, H, W = inputs(8, 0)[0]
    demand(
        54 * Q(".0836548") < B
        and 9 * C < Q(json.loads((ROOT / "trace60/path775.json").read_text())["start"]),
        "inputs",
    )
    out = []
    for i, y in enumerate(Y):

        def q(M):
            return sum(
                a * b * M[j, k] for j, a in enumerate(y) for k, b in enumerate(y)
            )

        s = q(N)
        demand(
            s > 0 and (i != 2 or sum(y[j] * N[j, 0] for j in range(9)) == 0), "trial"
        )
        a, b = q(H) / s, q(W) / s
        print("trial", i, "h W floors x1e10", floor(a * 10**10), floor(b * 10**10))
        out.append((a, b))
    (h0, w0), (h1, w1), (h2, w2) = out
    v = R * w0 - h0
    demand(min(w1, w2) > w0 > 0, "order")
    demand(B + h1 - w1 < Q(".814") and h1 - R * w1 + v > Q("1.5"), "full")
    demand(
        B + h2 - w2 < Q(".99879")
        and h2 - R * w2 > -Q("1.60145")
        and h2 - R * w2 + v > Q("1.4841"),
        "compression",
    )


def winding():
    for M, x in [(6, Q("2.81")), (9, Q("3.05"))]:
        demand(
            x > 2 and lower(x * (M - 1) / (x + M - 1)) > M, "single large eigenvalue"
        )

    def m(t):
        return 9 * lower(-max(Q("3.05"), Q("1.5") * t)) + 12 * lower(
            -max(Q("2.81"), Q("2.25") * t)
        )

    for s, t in [(0, Q("1.25")), (Q("1.25"), Q("1.50")), (Q("1.5"), Q(61, 30))]:
        demand(m(t) > upper(-C * s), "early")
    demand(9 * lower(-6 * (Q(".814") - C)) > 1, "full time")
    print("full ratio at 6 floor x1e8", floor(9 * lower(-6 * (Q(".814") - C)) * 10**8))


def axis(t, w):
    # At most one eigenvalue > x/2 at a minimum. If there is one,
    # the other eight are bounded from below as a group by Jensen.
    x = Q("1.5") * t
    demand(x >= 2 and 9 * lower(-x) > w, "equal")
    cells = [(x / 2, Q(9))]
    done = 0
    while cells:
        left, r = cells.pop()
        a = lower(-x / left)
        b = 8 * lower(-8 * x / (9 - r)) if r < 9 else 0
        if a + b > w:
            done += 1
            continue
        demand(r - left > Q("1e-8"), "winding split")
        mid = (left + r) / 2
        cells.extend([(left, mid), (mid, r)])
    return done


def counts():
    n = Counter()
    for line in (ROOT / "trace60/flux60.txt").read_text().splitlines():
        q, _, _, m = map(int, line.split())
        n[q] += m
    total = sum(m for q, m in n.items() if q < 16)
    slope = sum(m * (4 - Q(q, 4)) for q, m in n.items() if q < 16)
    demand(
        total == 508 and slope == Q(527, 2) and slope > 22 * (4 + B), "tangent budget"
    )
    print("below q=16", total, "slope", slope)
    return [(m, -Q("1.60145") - Q(q, 4)) for q, m in n.items() if 16 <= q <= 60]


def tangent(terms, s, t, v):
    def test(y):
        res = Q(0)
        for m, p in terms:
            a = m * (1 + p * (y - v))
            x = p * v - 6 * (Q(".99879") - C)
            res += a * (lower(x) if a > 0 else upper(x))
        return res

    return min(test(s), test(t))


def main():
    vectors()
    winding()
    F = counts()
    print("left right winding_floor axis_cells tangent_time bound_floor_x1e9")
    for s, t, m, v in [
        ("0", "1.45", "0", "1.45"),
        ("1.45", "1.70", ".647", "1.6606"),
        ("1.7", "1.75", ".628", "1.70"),
        ("1.75", "1.82", ".578", "1.75"),
        ("1.82", "1.90", ".500", "1.82"),
        ("1.90", "2.20", ".320", "1.90"),
    ]:
        s, t, m, v = map(Q, (s, t, m, v))
        k = axis(t, m) if m else 0
        exp_list = F + (
            [(1 + m, Q("1.4841")), (12, Q("1.4841") - Q("2.25"))] if m else []
        )
        demand(not m or Q("2.25") * s >= Q("2.81"), "long")
        lb = tangent(exp_list, s, t, v)
        demand(lb > Q("1.002"), "tangent")
        print(s, t, m, k, v, floor(lb * 10**9))
    tail = lower(Q("1.4841") * Q("2.2") - 6 * (Q(".99879") - C))
    demand(tail > Q("1.05"), "last")
    print("from 2.2 floor x1e9", floor(tail * 10**9))
    print("PASS two scalar comparisons fail for all t, r_aux<=0.83, T<=6")


if __name__ == "__main__":
    main()
