"""Independent traversal. Propagate products instead of log costs, and check each period."""

from fractions import Fraction
from itertools import permutations
from math import prod
from pathlib import Path
import sys
import json
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from interval import exact, moment, check  # noqa: E402

ctx.prec = 512


def audit(item, *, refine=None, first=None):
    s, g, x = map(exact, (item["budget"], item["gap"], item["start"]))
    check(s > 0 and g > 0 and x > 0 and s.exp() < 1 + (-x).exp(), "initial heat")
    X = [(3, 3, 3)]
    for length in item["sides"][1:]:
        for i in range(3):
            y = list(X[-1])
            check(length > y[i], "direction")
            y[i] = length
            X.append(tuple(y))
    N = len(X) - 1
    check(item["sides"][0] == 3 and N == len(item["energy"]) >= 6, "sizes")
    y = {}
    ratios = {}
    increments = []

    def Z(j, t):
        if j == 0:
            return 1 + (-x * exact(t)).exp()
        return y[j, t]

    def stretch(a):
        i = (a - 1) % 3
        return arb(X[a][i]) / X[a - 1][i]

    def accumulation(j, k, t):
        z = arb(1)
        for a in range(j + 1, k + 1):
            z = z ** stretch(a) * (increments[a - 1] * t).exp()
        return z

    for a, (t0, t1, z, d) in enumerate(item["energy"], 1):
        for b, time, j, i, w, *extra in item["space"]:
            if b != a:
                continue
            t = exact(time)
            check(t >= 1 and -1 <= j <= i < b and i >= 0 and exact(w) > 0, "spatial times")
            base = X[b - 1]
            axis = (b - 1) % 3
            before = (2, 3, 3) if j == -1 else X[j]
            length = min(v[axis] for v in permutations(before) if all(p <= q for p, q in zip(v, base)))
            p = arb(base[axis]) / length
            check(p > 1, "relabelling")
            if j == -1:
                cost = (s * t).exp() ** (arb(prod(X[i])) / 27)
            elif i == j:
                cost = arb(1)
            else:
                cost = Z(j, time) ** (arb(prod(X[i])) / prod(X[j]))
            cost *= accumulation(max(j, 0), i, t)
            for step in range(i + 1, b):
                cost = cost ** stretch(step) * ratios[step, time]
            r = (-exact(w)).exp()
            check(cost * moment(r, p) < 1, ("spatial", b, time))
            bound = 1 / moment(r**p, stretch(b))
            if extra:
                check(len(extra) == 1 and refine is not None, "refinement")
                check(1 <= Fraction(extra[0]) <= Fraction(time) / 2 and base[axis] <= 2 * length, "half-period")
                improved = first if a == 1 and first is not None else refine
                new = improved(cost, Z(a - 1, extra[0]), p, stretch(b), r)
                if new < bound:
                    bound = new
            ratios[b, time] = bound
        u, t, r, d = exact(t0), exact(t1), (-exact(z)).exp(), exact(d)
        check(1 <= u < t and 0 < r < 1 and d > 0, "temporal data")
        r1 = t / u
        P = ratios[a, t1]
        check(Z(a - 1, t0) ** (stretch(a) * r1) * P * moment(r, r1) < 1, ("temporal moment", a))
        check(P * (1 + r**r1) < (t * d).exp(), "energy")
        increments.append(d)
        for b, time, source, xi in item["heat"]:
            if b != a:
                continue
            u, t = exact(source), exact(time)
            z = Z(a - 1, source) ** stretch(a) * (u * d).exp()
            if time != source:
                check(1 <= u < t and exact(xi) > 0 and z - 1 < (-exact(xi)).exp(), "cooling")
                z = 1 + (-exact(xi) * t / u).exp()
            else:
                check(u >= 1 and exact(xi) == 0, "direct heat")
            y[a, time] = z
    periods = set()
    check(len(item["cover"]) == N // 3 - 1, "cover")
    for k, time in enumerate(item["cover"]):
        a = 3 * k
        h, b = max(X[a]), min(X[a + 3])
        t = exact(time)
        bound = Z(a, time) ** stretch(a) ** 3 * accumulation(a, a + 3, t)
        for L in range(h, b):
            check(bound ** (arb(L**3) / b**3) < 1 + (-g * t).exp(), ("period", L))
            periods.add(L)
    h = min(X[N - 3])
    check(periods == set(range(3, h)) and X[-1] == (2 * h,) * 3, "doubling")
    time = item["tail"]
    t = exact(time)
    A = Z(N - 3, time) ** 16 * accumulation(N - 3, N, 2 * t)
    base = A.log()
    check(512 * base < 1 and base * 72 < (-g * t).exp(), "tail criterion")
    # Recheck the first three slides directly with the nonlinear majorant.
    v = base
    for _ in range(3):
        v = 2 * v - (1 - (v.exp() - 1) ** 2 / 2).log()
        check(32 * v < 1 and 8 * v < (-g * t).exp(), "initial slides")
    return len(periods)


if __name__ == "__main__":
    table = json.loads((HERE / "paths.json").read_text())
    counts = [audit(item) for item in table]
    print(ctx.prec, "bits", len(counts), "paths", sum(len(i["energy"]) for i in table), "secants")
    print(sum(counts), "finite periods", *counts)
