"""Join the short-torus operator certificates to the half-shift paths."""

from occupation import Q, RHO, THIS, cost, levels, need
from uniform_gap import polynomial, prove  # noqa: E402
from combined import pen, cost_bound  # noqa: E402
from rational import book, check  # noqa: E402
from prove import phi  # noqa: E402
from functools import cache
import csv
import sys


@cache
def routes():
    d = {}
    for row in book():
        s, x, g = (Q(row[k]) for k in ("budget", "start", "gap"))
        need(s not in d and min(s, x, g) > 0, "budgets")
        d[s] = (x, g, row)
    return d


@cache
def propagated(s):
    x, g, row = routes()[s]
    first = min(Q(a[1]) for a in row["space"] if a[2] == -1)
    need(first >= 2, "spatial anchor")
    check(row)
    return x, g, first


def test(R, e, u, T, s):
    need(0 < u <= T, "time order")
    x, g, m = propagated(s)
    return phi(x * u / T)[0] - cost(R, e, u), 2 * s - cost(R, e, 2 * T), g / T, m


def suggest(R):
    # Search only. Recompute the selected row without floats in test().
    from math import exp, log, expm1

    w = pen(R, polynomial)
    e = cost_bound(R, polynomial(R, w))
    data, coef, threshold, slope = levels(R)
    options = []
    xs = [(c, float(a)) for c, a in data]
    anchors = []
    for i in range(1400, 3601):
        v = i / 200
        z = exp(-float(slope) * v)
        if z >= float(RHO):
            continue
        total = 2 * 7**48
        for a in reversed(coef):
            total = total * z + a
        d = v * float(e) + 1.5 * (
            sum(c * exp(-a * v) for c, a in xs) + total * exp(-float(threshold) * v)
        )
        if 0 < d < 0.6:
            anchors.append((Q(i, 200), -log(expm1(d))))
    for s, (x, g, row) in routes().items():
        time, u = min((max(float(v), float(x * v) / y), v) for v, y in anchors)
        T = Q(int(1000 * time) + 1, 1000)
        ok = cost(R, e, T * 2) < 2 * s
        options.append((not ok, -g / T if ok else -s, T, u, s))
    failed, neg, T, u, s = min(options)
    return R, T, u, w, e, s, Q() if failed else -neg


def run():
    print("R T early first_use floor_1e12 (polynomial early late) budget gap")
    last = Q(0)
    with (THIS / "table.csv").open() as f:
        for raw in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(Q, raw)
            need(last < R <= Q(".8") and min(T, u, w, e, s) > 0, "domain")
            last = R
            m = prove(polynomial(R, w), R, e)
            a, b, gap, first = test(R, e, u, T, s)
            need(a > 0 and ((g == 0 and b < 0) or (0 < g <= gap and b > 0)), "verdict", R)
            print(R, T, u, first, *(z * 10**12 // 1 for z in (min(m), a, b)), s, g, flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("R,T,early,loss,eps,budget,gap")
        for r in sys.argv[1:]:
            print(*suggest(Q(r)), sep=",", flush=True)
    else:
        run()
