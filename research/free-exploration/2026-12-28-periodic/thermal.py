"""Produce trial spin barriers, without consulting heat-trace data or saved certificates.

Only this search uses floating point. thermal_audit.py verifies the printed
integers from the inequalities in THERMAL.md.
"""

from math import log, ceil
from fractions import Fraction
import argparse
import csv
from pathlib import Path

SCALE = 10**23
LAST = 10


def barrier(T, a, h):
    """Solve a near-equality in levels 2..LAST by damped scalar updates."""
    y = [0, h] + [1.0] * (LAST - 1)
    for _ in range(1200):
        previous = y.copy()
        for k in range(2, LAST + 1):
            right = y[k + 1] if k < LAST else 10 * y[k] / ((k + 1) * (k + 3))
            effective = a * k * (k + 2) / 4 + 2 * log(y[k] / (k + 1)) / T
            # Leave a strict residual for rational printing.
            target = 2.00002 * (y[k - 1] + right) / max(effective, 0.01)
            y[k] = (y[k] + target) / 2
        if max(abs(y[i] - previous[i]) / y[i] for i in range(1, LAST + 1)) < 1.0e-13:
            return y
    raise ArithmeticError("failed to locate candidate")


def search(time, kappa):
    low, high = 0.001, 1.0
    for _ in range(40):
        y = barrier(time, kappa, (low + high) / 2)
        if sum(z * z for z in y[1:4]) > 1.00001:
            high = y[1]
        else:
            low = y[1]
    y = barrier(time, kappa, high)
    return [ceil(Fraction(format(z, ".10g")) * SCALE) for z in y[1:]]


def write(path):
    with path.open("x", newline="") as fp:
        out = csv.writer(fp, lineterminator="\n")
        out.writerow(["T", "min_L", "alpha"] + ["y%d_times_1e23" % k for k in range(1, LAST + 1)])
        for cutoff, a, label in [(3, 13 / 9, "13/9"), (4, 22 / 15, "22/15")]:
            for time in [4, 5, 6, 8, 10, 12, 16, 24]:
                out.writerow([time, cutoff, label, *search(time, a)])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("path", type=Path)
    write(ap.parse_args().path)
