"""Exact check of the local heat-trace comparison for r <= 1.

This file reads rational candidates only. Test logs by lower Taylor sums for exp.
An auxiliary check constructs the actual neighbors on periodic boxes.
"""

import csv
from fractions import Fraction as F
from pathlib import Path
import argparse
from itertools import product
from math import ceil


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def check_geometry(L):
    def adjacent(x):
        for i, d in product(range(3), (-1, 1)):
            y = list(x)
            y[i] = (y[i] + d) % L
            yield tuple(y)

    ends = {(0, 0, 0), (1, 0, 0)}
    spokes = [set(adjacent(x)) - ends for x in sorted(ends)]
    require([len(s) for s in spokes] == [5, 5], "missing spokes")
    shared = spokes[0] & spokes[1]
    require(len(shared) == int(L == 3), "common neighbors")
    active = (spokes[0] | spokes[1]) - shared
    charges = []
    for group in spokes:
        total = F()
        for v in group:
            if v in shared:
                total += 1
                continue
            outward = set(adjacent(v)) - ends
            m = sum(1 + (w in active) for w in outward)
            require(len(outward) == 5 and m <= (7 if L == 3 else 6), (L, v, m))
            total += F(m, m + 1)
        charges.append(1 / total)
    return 1 + sum(charges)


def exp_above(s, ratio):
    """Prove exp(s) >= ratio, without logs, floats or an assumed remainder."""
    if s < 0:
        return False
    term = acc = F(1)
    for i in range(1, 97):
        term = term * s / i
        acc += term
        if acc >= ratio:
            return True
    return False


def audit(T, L, a, u):
    require(T >= 4 and L in [3, 4] and a == {3: F(13, 9), 4: F(22, 15)}[L], (T, L, a))
    require(len(u) == 10 and min(u) > 0 and max(u) <= 10**23, "scale")
    y = [F(0)] + [F(v, 10**23) for v in u]
    require(sum(x * x for x in y[1:4]) >= 1, "normalization")
    y.append(10 * y[10] / (11 * 13))
    for n in range(2, 11):
        electro = a * n * (n + 2) / 4
        target = 2 * (y[n - 1] + y[n + 1]) / y[n]
        if n >= 4:
            target = max(target, 4)
        if n == 10:
            target = max(target, F(n * (n + 2), 5) + 1)
        require(exp_above((electro - target) * T / 2, (n + 1) / y[n]), ("spin comparison", T, L, n))
    return y


def loss(T, L, y, K):
    """K is the first discarded twice-spin. Bound 1-Z_kept/Z by projections."""
    tail = sum(z * z for z in y[K:11]) + y[11] ** 2 / (1 - F(1, 14) ** 2)
    return 3 * L**3 * (tail + 2 * T * y[K - 1] * y[K])


def mean_bounds(path):
    with path.open() as f:
        data = list(csv.reader(f))
    require(data[0] == ["T", "min_L", "alpha"] + ["y%d_times_1e23" % k for k in range(1, 11)], "header")
    records = {}
    for t, ell, alpha, *values in data[1:]:
        T, L = int(t), int(ell)
        numbers = list(map(int, values))
        require((T, L) not in records, "duplicate")
        records[T, L] = audit(T, L, F(alpha), numbers)
        for k in (1, 4, 7, 9):
            perturbed = numbers.copy()
            perturbed[k] = perturbed[k] * 999 // 1000
            try:
                audit(T, L, F(alpha), perturbed)
            except ArithmeticError:
                continue
            raise ArithmeticError("mutation accepted")
    require(set(records) == set(product((4, 5, 6, 8, 10, 12, 16, 24), (3, 4))), "missing samples")
    return records


def report(path):
    for L in range(3, 13):
        require(check_geometry(L) >= (F(13, 9) if L == 3 else F(22, 15)), L)
    records = mean_bounds(path)
    print("Geometry checked L=3..12. 16 rational barriers verified. 64 downward mutations rejected.")
    print("r in [0,1]. No interacting heat traces computed. K = first omitted 2j.")
    print("L T K   upper on 1-Z_kept/Z (units 1e-12)    sufficient Q_kept (units 1e-8) for Q >= 47/48")
    for L, T, K in [
        (3, 6, 7),
        (3, 8, 7),
        (4, 8, 7),
        (4, 10, 7),
        (4, 6, 8),
        (6, 6, 7),
        (6, 6, 8),
        (6, 6, 9),
        (6, 8, 8),
        (6, 12, 8),
        (12, 12, 8),
        (12, 12, 9),
    ]:
        y = records[T, min(4, L)]
        delta = F(ceil(loss(T, L, y, K) * 10**12), 10**12)
        target = F(47, 48) / (1 - delta) ** 16
        print(L, T, K, int(delta * 10**12), ceil(target * 10**8))
    delta = loss(6, 6, records[6, 4], 8)
    require(delta < F(1, 20000) and (1 - F(1, 20000)) ** 16 * F(49, 50) > F(47, 48), "headline")
    print("For L=T=6, K=8: loss < 1/20000. A finite ratio >= 49/50 would suffice.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, nargs="?", default=Path(__file__).with_name("thermal.csv"))
    report(parser.parse_args().data)
