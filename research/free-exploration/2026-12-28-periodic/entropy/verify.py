"""Rational checks of the six-link entropy estimate, the Young bounds and spin barriers."""

from pathlib import Path
from fractions import Fraction as F
from math import ceil
from collections import defaultdict
from itertools import product
import csv
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(1, str(BASE.parent))
from thermal_audit import exp_above, loss  # noqa: E402

FIELD = list(map(F, ("0", "1.20", "1.80", "3.15", "5.30", "8")))
SIGN = F(".64")
THETA = F(".70")
LOG = F(".345")
GAIN = F(".232")
VAC = F(".08")


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def truncated_exponential(x):
    # This is a rational *lower* bound on exp(x), for x>=0.
    acc = term = F(1)
    for j in range(1, 42):
        term *= x / j
        acc += term
    return acc


def star():
    """Weight the pair of independent Clebsch-Gordan walks, requiring both to end at zero."""
    n = 10**11
    z = [ceil(n / truncated_exponential(e)) for e in FIELD]
    terms = {(0, 0): 1}
    for _ in range(6):
        out = defaultdict(int)
        for i, w in enumerate(z):
            for (j, k), v in terms.items():
                for m in range(abs(i - j), i + j + 1, 2):
                    for l2 in range(abs(i - k), i + k + 1, 2):
                        out[m, l2] += v * w
        terms = out
    sixth = F(terms[0, 0], n**6)
    # The omitted terms are bounded in L^infinity by (n+1)^2 exp(-2n).
    r = 1 / truncated_exponential(F(2))
    ratio = F(64, 49) * r
    require(ratio < 1, "tail ratio")
    tail = 49 * r**6 / (1 - ratio)
    goal = truncated_exponential(LOG) - tail
    require(goal > 0 and goal**6 > sixth, "star")
    print("first six upper weights times", n, *z)
    print(
        "sixth moment ceiling times 1e10",
        ceil(sixth * 10**10),
        "tail ceiling times 1e10",
        ceil(tail * 10**10),
    )
    print("sixth-power slack times 1e8 (floor)", (goal**6 - sixth) * 10**8 // 1)


def scalar():
    # Endpoint interpolation at staple strength squared B=0,4.
    p = F(1, 5)
    x = 2 * p - F(3, 4) * p**2
    z = F(9, 4) * p**2
    floor_gain = (x + z * p**2) / (1 + 4 * p**2) - z
    require(x * 4 > z and floor_gain > GAIN, "restoring an edge")
    require(F(1, 12) * (1 - F(1, 18)) * (1 + F(1, 27)) > VAC, "vacuum trial")
    require(F(52, 81) > SIGN, "independent signs")
    print("return gain", floor_gain, "used", GAIN)


def check_barrier(L, T, row):
    require(L in (3, 4) and T >= 4, "regime")
    alpha = F(13, 9) if L == 3 else F(22, 15)
    r0, r1, *rest = map(F, row)
    require(0 < min(rest) <= max(rest) <= 1 and len(rest) == 9 and min(r0, r1) > 0, "shape")
    y = [F(0), F(0)] + rest
    y.append(10 * y[10] / 143)
    for n in range(3, 11):
        need = max(2 * (y[n - 1] + y[n + 1]) / y[n], 4 if n >= 4 else 1)
        if n == 10:
            need = max(need, F(25))
        arg = (alpha * n * (n + 2) / 4 + GAIN - need) * T / 2
        require(exp_above(arg, (n + 1) / y[n]), ("recurrence", L, T, n))
    # Tangent coefficients for the magnetic observable.
    slopes = [r0, r1, y[3] / y[2], y[4] / y[3], F(1, 5), F(1, 2), F(1, 2)]
    elec = [F(n * (n + 2), 4) - h / T for n, h in enumerate(FIELD + [F(12)])]
    J = 1 - SIGN * THETA / T
    C = VAC - SIGN * THETA**2 / (2 * T)
    a = [
        f - J * (s + (1 / slopes[i - 1] if i else 0)) / 2 for i, (f, s) in enumerate(zip(elec, slopes))
    ]
    m = min(a[:2])
    require(min(elec) >= 0 and min(a[2:]) >= m and 0 < C < VAC and J > 0, "coefficient signs")
    cold = sum(elec[n] * y[n] ** 2 for n in range(2, 5)) - LOG / T - C
    hot = m + sum((a[n] - m) * y[n] ** 2 for n in range(2, 5)) + C - LOG / T
    require(min(cold, hot) > 0, ("energy", L, T, cold, hot))
    return y, cold, hot


def rows(path):
    with path.open() as stream:
        sheets = list(csv.reader(stream))
    require(sheets[0][:4] == ["min_L", "T", "ratio_0", "ratio_1"], "columns")
    records = {}
    for ell, t, *vals in sheets[1:]:
        key = int(ell), int(t)
        require(key not in records, "duplicate")
        records[key] = check_barrier(*key, vals)
    require(set(records) == set(product((3, 4), (4, 5, 6, 8, 10, 12, 16, 24))), "records")
    return records


def report(path):
    scalar()
    star()
    records = rows(path)
    print("L T y2 cold*1e6 hot*1e6 (floors), trace loss *1e12 K=6 7 8 9 (ceilings)")
    for ell in (3, 4, 6):
        for T in (4, 5, 6, 8, 10, 12, 16, 24):
            y, cold, hot = records[min(ell, 4), T]
            print(
                ell,
                T,
                y[2],
                cold * 10**6 // 1,
                hot * 10**6 // 1,
                *(ceil(loss(T, ell, y, K) * 10**12) for K in (6, 7, 8, 9)),
            )
    print("No interacting heat trace used.")


if __name__ == "__main__":
    report(Path(sys.argv[1]) if len(sys.argv) > 1 else BASE / "barriers.csv")
