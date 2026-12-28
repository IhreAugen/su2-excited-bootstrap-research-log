"""Separate the initial cube heat from the late spatial pressure input."""

import sys
from pathlib import Path
from functools import cache
import csv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tiers"))
from combined import Q, need, pen, polys, cost_bound, tail, paths, prove, verify  # noqa: E402
from prove import phi  # noqa: E402

DELAY = Q(19, 10)


@cache
def witness(s):
    (item,) = [p for p in paths() if Q(p["budget"]) == s]
    times = [Q(t) for _, t, j, _, _ in item["space"] if j == -1]
    need(times and min(times) >= DELAY, "delay", s)
    verify(item)
    return Q(item["start"]), Q(item["gap"]), min(times)


def cost(R, e, u):
    return e * u + Q(3, 2) * sum(tail(R, u))


def tests(R, e, u, T, s, fee=cost):
    x, g, z = witness(s)
    need(T >= u > 0 and DELAY >= 1, "order")
    first = phi(x * u / T)[0] - fee(R, e, u)
    second = DELAY * s - fee(R, e, DELAY * T)
    return first, second, z, g / T


def propose(R, *, polynomial=polys, fee=cost, minimum=120):
    """Float proposal only. A rejected proposal need not minimise either inequality."""
    from math import expm1, log

    w = pen(R, polynomial)
    e = cost_bound(R, polynomial(R, w))
    choices = []
    anchors = []
    for m in range(minimum, 320):
        u = Q(m, 10)
        f = float(fee(R, e, u))
        if f < 0.6:
            anchors.append((u, -log(expm1(f))))
    for item in paths():
        s, x, g = map(Q, (item["budget"], item["start"], item["gap"]))
        b, u = min((max(float(v), float(v * x) / y), v) for v, y in anchors)
        T = Q(int(1000 * b) + 1, 1000)
        f, z, _, gap = tests(R, e, u, T, s, fee)
        need(f > 0 and gap == g / T, "rounding")
        choices.append((z <= 0, -gap if z > 0 else -s, -z, u, T, s))
    fail, neg, _, u, T, s = min(choices)
    return R, T, u, w, e, s, (Q() if fail else -neg)


def run():
    print("R T early min_use floors_x1e12 (polynomial heat late) budget gap")
    prev = Q()
    with (HERE / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, u, w, e, s, g = map(Q, row)
            need(prev < R <= Q(".67") and min(T, u, w, e, s) > 0, "input")
            prev = R
            margins = prove(polys(R, w), R, e)
            a, b, m, gap = tests(R, e, u, T, s)
            need(a > 0 and ((0 < g <= gap and b > 0) or (g == 0 and b < 0)), "decision", R)
            print(R, T, u, m, *(v * 10**12 // 1 for v in [min(margins), a, b]), s, g, flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("R,T,early,loss,eps,budget,gap")
        for v in sys.argv[1:]:
            print(*propose(Q(v)), sep=",", flush=True)
    else:
        run()
