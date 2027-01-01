"""Independent interval arithmetic for the early comparison and the T=5 example.

Inputs for the three certified intervals are the published upward-rounded
heat ceilings, not the true heat traces. At unit coupling they are hypotheses.
"""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
from zipfile import ZipFile

P = Q(3, 2)
SCALE = 10**30
ROOT = "research/free-exploration/2026-12-28-periodic/trace60/"


def exp_bounds(x):
    """80 terms beyond the constant. Bound the rest by a geometric sum."""
    if x < 0:
        lo, hi = exp_bounds(-x)
        return 1 / hi, 1 / lo
    if x > 5:
        raise ValueError(x)
    term = total = Q(1)
    for i in range(1, 81):
        term *= x / i
        total += term
    return total, total + term * x / 81 / (1 - x / 82)


def power_bounds(x):
    if x < 0:
        raise ArithmeticError("negative mass")
    y = x**3 * SCALE**2
    n = isqrt(y.numerator // y.denominator)
    return Q(n, SCALE), Q(n + 1, SCALE)


def early(t, u, exponent, eps, full, plus):
    weights = [exp_bounds(u * e / P) for e in eps]
    a = [(1 + full) * v for v in weights[0]]
    d = [(1 + plus) * (x + 2 * y + z) / 4 for x, y, z in zip(*weights)]
    if not 1 <= d[0] <= d[1] <= a[0] <= a[1] <= 2 * d[0]:
        raise ArithmeticError("cap order")
    target = exp_bounds(-exponent * u / t)
    # d**p + (a-d)**p is increasing in a and d on this rectangle.
    return tuple(1 + target[1-i] - power_bounds(d[i])[i]
                 - power_bounds(a[i] - d[i])[i] for i in (1, 0))


def report(label, interval):
    low, high = interval
    scale = 10**12
    print(label, "early margin x 10^12 in", low * scale // 1, -(-high * scale // 1))
    if not low <= high or low <= 0 <= high:
        raise ArithmeticError("inconclusive interval")


def run():
    with ZipFile(Path(__file__).with_name("supplement.zip")) as src:
        for key in ("770", "774s", "775"):
            row = json.loads(src.read(ROOT + key + ".json"))
            route = json.loads(src.read(ROOT + row["route"]))
            trial = json.loads(src.read(ROOT + "trials" + key + ".json"))
            eps = [Q(x, 10**9) for x in trial["delta_1e9"]]
            data = src.read(ROOT + "proof" + key + ".txt").decode().splitlines()
            idx = next(i for i, line in enumerate(data) if line.startswith("R T u full"))
            fields = data[idx + 1].split()
            t, u = map(Q, row["times"])
            if list(map(Q, fields[:3])) != [Q(row["R"]), t, u]:
                raise ArithmeticError("route mismatch")
            full, plus = (Q(int(v), 10**12) for v in fields[3:5])
            margin = early(t, u, Q(route["start"]), eps, full, plus)
            report(key, margin)
            if margin[0] <= 0 or Q(route["gap"]) / t != Q(data[-1].split()[-1]):
                raise ArithmeticError("finite seed")
        route = json.loads(src.read(ROOT + "path775.json"))
    x, s, gamma, g = (Q(route[k]) for k in ("start", "budget", "ratio", "gap"))
    # Assumptions for the sensitivity test only. No r=1 pressure or trace is inferred.
    t = Q(5)
    eps = list(map(Q, ("0.003", "0.0012", "0.0001")))
    full = Q("0.020")
    tight = early(t, t, x, eps, full, Q("0.003"))
    loose = early(t, t, x, eps, full, Q("0.004"))
    report("conditional 0.003", tight)
    report("conditional 0.004", loose)
    late = 2 * s - 2 * t * eps[0] - P * full**2
    double = 2 * gamma * s - 2 * t * eps[2] - P * full**2
    print("conditional late, double, g/T", late, double, g / t)
    if min(tight[0], late, double) <= 0 or loose[1] >= 0:
        raise ArithmeticError("sensitivity test")


if __name__ == "__main__":
    run()
