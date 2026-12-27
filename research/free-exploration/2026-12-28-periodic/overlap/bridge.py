"""Prove a pressure comparison on the full coupling interval using rational Bernstein coefficients."""

from pathlib import Path
from math import ceil
from fractions import Fraction as Q
import sys
import argparse

from inputs import guard
from assemble import read
from forms import r, large, upper

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from check import exponential, SCALE  # noqa: E402

K = 1 - 2 * r
SHIFT = 162 * Q(".02538") * r


def exp_upper(t):
    return Q(exponential(t)[1], SCALE)


def charged(high, mu):
    """Clear the three positive denominators of the straight-loop Schur bound."""
    kinetic = 1 - Q(4, 3) * r
    shift = 108 * Q(".06376") * r
    d = [kinetic * Q(e, 4) + high - shift - mu for e in (15, 21, 23)]
    x, y, z = d
    a = (Q(9, 4) + high - mu) * x * y * z - Q(1, 4) * r * r * (3 * y * z + 69 * x * z + 9 * x * y)
    return d, a


def heat(R, T, delta3, mu):
    """All singly wound bottom states, then the full electric spectrum above them."""
    x = exp_upper(Q(3, 4) * (1 - 2 * R) * T)
    guard(5 * x < 1, "nonreturning walk series")
    h = 81 + 101250 * x / (1 - 5 * x)
    z = 27 + x * h
    guard(x**3 * z < 1, "multiset series")
    rem = h + x * x * z * z / (1 - x**3 * z)
    return 27 * exp_upper(mu * T), exp_upper(T * delta3) * rem


def check(entry, values, cut=13, show=True):
    R, T, loss, a, mu, delta3, err = map(Q, entry)
    if show:
        print("R T loss a7 charge higher difference", R, T, loss, a, mu, delta3, err)
    high, small, coef = upper(values, loss, K, SHIFT, cut)
    norm, energy = large(values, a, cut)
    den, loop = charged(high, mu)

    def positive(name, p, scale=10**10):
        row = p.bernstein(R)
        bottom = min(row)
        guard(bottom > 0, (name, float(bottom)))
        if show:
            print(name, "degree", len(row) - 1, "Bernstein floor x", scale, scale * bottom // 1)

    guard(T > 0 and err > 0 and 0 < mu <= delta3 and 0 < R < Q(1, 2), "range")
    positive("electric shift sign/r", (SHIFT - high).drop(1))
    positive("small-box Schur multiplier", coef)
    positive("small-box Schur difference/r^14", small)
    positive("large-box norm upper", norm)
    positive("negative large-box energy/r^2", (-energy).drop(2))
    positive("large-box comparison", norm * (err - high) - energy * Q(81, 192), 10**15)
    positive("larger electric energies", 3 * K + high - SHIFT - delta3)
    for i, d in enumerate(den):
        positive("loop denominator " + str(i), d)
    positive("loop Schur", loop)
    lo, hi = heat(R, T, delta3, mu)
    charge = Q(256, 81) * (T * err + lo + hi)
    if show:
        print("excited x 1e12 charged and higher", ceil(lo * 10**12), ceil(hi * 10**12))
        print(
            "S upper x 1e12",
            ceil(charge * 10**12),
            "slack floor x 1e12",
            (Q(".0039") - charge) * 10**12 // 1,
            "implied gap",
            Q(3, 20) / T,
        )
    return charge


def load():
    import json

    return json.loads((HERE / "entries.json").read_text())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    args = p.parse_args()
    vals = read(args.work, 13)
    for entry in load():
        guard(check(entry, vals) < Q(".0039"), entry)
