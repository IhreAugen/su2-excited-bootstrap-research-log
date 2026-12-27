"""Cross-check one-link bounds by Horner intervals and a finite Taylor enclosure;
regroup derivative incidences by the fixed edge and compare rational slack.
"""

from collections import Counter
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json


def verify(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def multiply(x, y):
    v = [i * j for i in x for j in y]
    return min(v), max(v)


def horner(p, x):
    a = b = F(0)
    for c in p[::-1]:
        v, w = multiply((a, b), x)
        a, b = c + v, c + w
    return a, b


def exp_bound(u, sign):
    # Taylor, with all |u| <= 1 and exp(1)<3.
    return sum(u**i / factorial(i) for i in range(13)) + sign * 3 * abs(u) ** 13 / factorial(13)


def check_shape():
    a = json.loads((Path(__file__).resolve().parents[1] / "face" / "trial.json").read_text())
    p = [F(0)] * 9
    for n, x in enumerate(a["integers"]):
        for j in range(n // 2 + 1):
            p[n - 2 * j] += F((-1) ** j * comb(n - j, j) * x * 2 ** (n - 2 * j), a["grid"])
    pd = [i * c for i, c in enumerate(p) if i]
    stack = [(F(-1), F(1))]
    accepted = 0
    while stack:
        lft, rgt = stack.pop()
        x = (lft, rgt)
        u, v = horner(p, x)
        c, d = horner(pd, x)
        b = F(331, 1000)
        if u > 0 and c >= 0:
            minimum = c / v
            maximum = d / u
            amplitude = max(abs(3 * f - F(".99")) for f in (minimum, maximum))
            if (
                u >= F(".976") * exp_bound(b * rgt, 1)
                and v <= F(".990") * exp_bound(b * lft, -1)
                and 2 * maximum <= F(".722")
                and amplitude**2 * (1 - multiply(x, x)[0]) <= F(".046") ** 2
            ):
                accepted += 1
                continue
        verify(rgt - lft > F(1, 2**15), "failed to enclose interval")
        mid = (lft + rgt) / 2
        stack.extend(((lft, mid), (mid, rgt)))
    # Independent ratio Z'/Z and the spherical radial equation at lambda=2.648.
    r = F("2.648")
    v = [(r / 2) ** (2 * i) / factorial(i) / factorial(i + 1) for i in range(17)]
    rem = v[-1]  # both sequences have omitted-tail ratio < 1/2 after term 16
    lo = sum(2 * i * w for i, w in enumerate(v)) / r / (sum(v) + rem)
    hi = (sum(2 * i * w for i, w in enumerate(v)) + 32 * rem) / r / sum(v)
    verify(hi < F(".527") and lo / r > F(".1988") and 1 - 3 * hi / r - hi**2 > F(".126"), "tilt")
    print("independent interval leaves", accepted, "radial, transverse and mean checked")


def graph():
    from itertools import product

    def shift(x, i, t):
        return tuple((u + t * (i == j)) % 4 for j, u in enumerate(x))

    def nbr(x):
        return {shift(shift(x, 0, t), d, s) for d in (1, 2) for t in (-1, 1) for s in (-1, 1)}

    def exterior(x):
        return {(shift(x, d, t), 0) for d in (1, 2) for t in (-1, 1)} | {
            (shift(shift(x, d, t), 0, k), d) for d in (1, 2) for t in (-1, 0) for k in (0, 1)
        }

    sites = list(product(range(4), repeat=3))
    S = [x for x in sites if not sum(x) % 2]
    entries = [(y, d) for y in sites for d in range(3) if d or y not in S]
    exterior_map = {x: exterior(x) for x in S}
    use = Counter()
    for idx, e in enumerate(entries):
        u = {x for x in S if e in exterior_map[x]}
        for x in S:
            n = len(nbr(x) & u)
            if n:
                use[n] += 1
        verify(len(u) == (4 if e[1] == 0 else 2), ("score class", idx))
    verify(sum(k * k * v for k, v in use.items()) == 4608, "overlaps")
    print("regrouped mean derivative counts", sorted(use.items()))


def constants():
    # Use round-number one-sided substitutions, with no square root rounding routine.
    u = F(".281")
    v = F(".176") * F(".400")
    verify(u * v < F(".141") ** 2 and u < F(".531") ** 2, "squares")
    linear = F(".99") ** 2 * v - 2 * F(".99") * F(".046") * F(".141") - u * F(".046") ** 2
    verify(linear >= 18 * F(".00308"), "single slope")
    b = F("1.59")
    k = F(".722")
    peak = (
        32 * (8 * b) ** 2
        + 32 * (8 * b * b + 32 * b * k * F(".531")) ** 2
        + 128 * (3 * b * b + 16 * b * k * F(".531")) ** 2
    )
    verify(peak < 95000 and 128 * 3 * u * u < 31 and 128 * b * b < 324, "peak")
    verify(128 * (6 * u + 42 * u * u) + 4608 * k * k * u * u < 830, "mean")
    verify(31 * 95000 * 830 < 49500**2, "cross")
    total = F(128, 500) * F(".00308") - (830 + F(49500, 500 - 324)) / 4000000
    verify(total > F(".00051"), "gain")
    floor = F("0.00051") * F(648, 192) - F(212, 10**6 - 212)
    verify(floor > F(".00150"), "exclusion")
    print("conservative gain > .00051 and difference > .00150")


if __name__ == "__main__":
    check_shape()
    graph()
    constants()
