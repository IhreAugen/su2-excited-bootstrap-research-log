"""Search for finite supersolutions. This program uses no thermodynamic data.

Only the rational and interval checkers decide whether a candidate works.
"""

from math import hypot, log
from argparse import ArgumentParser
import csv
from pathlib import Path

TIMES = (4, 5, 6, 8, 10, 12, 16, 24)


def iterate(T, alpha, y2):
    """Damp the inequalities for n=3..10 with fixed level two."""
    y = [0.0, 0.0, y2] + [0.2] * 8
    for _ in range(500):
        old = y.copy()
        for i in range(3, 11):
            nxt = y[i + 1] if i < 10 else 10 * y[i] / 143
            diagonal = alpha * i * (i + 2) / 4 + 0.232 + 2 * log(y[i] / (i + 1)) / T
            if diagonal <= 0:
                raise ValueError(("nonpositive effective energy", i))
            target = 2.00005 * (y[i - 1] + nxt) / diagonal
            y[i] = (y[i] + target) / 2
        if max(abs(old[i] / y[i] - 1) for i in range(3, 11)) < 1e-12:
            return y
    raise RuntimeError(("damping did not converge", T, alpha, y2))


def energy(y, T):
    # Try to make the coefficients of levels zero and one equal.
    factor = 1 - 0.64 * 0.7 / T
    best = -100
    for j in range(495, 601):
        r1 = y[2] / (j * 0.001)
        h = 2 * (0.75 - 1.2 / T) / factor - r1
        r0 = round((hypot(h, 2) - h) / 2, 6)
        trial = [r0, r1, y[3] / y[2], y[4] / y[3], 0.2]
        terms = [
            k * (k + 2) / 4 - z / T - 0.5 * factor * (trial[k] + (1 / trial[k - 1] if k else 0))
            for k, z in enumerate([0, 1.2, 1.8, 3.15, 5.3])
        ]
        m = min(terms[:2])
        value = m + sum((terms[i] - m) * y[i] ** 2 for i in range(2, 5))
        value += 0.08 - (0.64 * 0.7**2 / 2 + 0.345) / T
        if value > best:
            best = value
            chosen = (r0, r1)
    return best, chosen


def proposal(T, alpha):
    for i in range(375, 601):
        y = iterate(T, alpha, 0.001 * i)
        credit, (r0, r1) = energy(y, T)
        if credit > 0.002:
            return [format(q, ".12g") for q in (r0, r1, *y[2:])]
    raise RuntimeError(("no candidate", T, alpha))


def write(path):
    with path.open("x", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["min_L", "T", "ratio_0", "ratio_1"] + ["y%d" % i for i in range(2, 11)])
        for L, alpha in ((3, 13 / 9), (4, 22 / 15)):
            for T in TIMES:
                out.writerow([L, T, *proposal(T, alpha)])


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path)
    write(p.parse_args().destination)
