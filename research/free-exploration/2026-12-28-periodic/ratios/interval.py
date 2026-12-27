"""Second verification of the supplied routes, with Arb instead of a hand-coded series.

No imports from the generator or integer checker. Store cumulative pressure
losses per unit volume and check the unlogged binary probabilities.
"""

from pathlib import Path
from flint import arb, fmpq, ctx
from fractions import Fraction
import json
import sys
from math import prod

ctx.prec = 416


def exact(z):
    q = Fraction(z)
    return arb(fmpq(q.numerator, q.denominator))


def check(ok, item):
    if not ok:
        raise ArithmeticError(item)


def moment(r, p):
    u = 1 / (1 + r)
    return u**p + (r * u) ** p


def audit(cert):
    a, b = cert["start"], cert["finish"]
    check(3 <= a < b, "boxes")
    gap = exact(cert["gap"])
    loss = [arb(0), exact(cert["cap"]) / b**4]
    path = [[a] * 4, [b] * 4]
    check(gap > 0 and loss[1] > 0, "positive seed")
    for k, (length, j, energy, bound) in enumerate(cert["path"]):
        x = path[-1]
        i = k % 4
        check(0 <= j < len(path) - 1 and x[i] > path[j][i] and length > x[i], "history")
        r = (-exact(energy)).exp()
        p = arb(x[i]) / path[j][i]
        q = arb(length) / x[i]
        earlier = (-(loss[-1] - loss[j]) * prod(x)).exp()
        check(0 < r < 1 and earlier > moment(r, p), ("incoming", k))
        check(moment(r**p, q) > (-exact(bound)).exp(), ("outgoing", k))
        w = x.copy()
        w[i] = length
        path.append(w)
        loss.append(loss[-1] + exact(bound) / prod(w))

    n = len(path) - 8
    t, u, v, w = path[n]
    check(u == v == w and n % 4 == 1, "cube")
    for i in range(n, n + 4):
        check(path[i + 4] == [h * 2 for h in path[i]], "dyadic tail")
        d = (loss[i + 4] - loss[i]) * prod(path[i + 4])
        check(0 < d < arb(1) / 32 and (gap * t / a).exp() * 8 * d < 1, ("basin", i))

    covered = set()
    for low, high, i, j in cert["coverage"]:
        x, y = path[i], path[j]
        r = (-gap * x[0] / a).exp()
        check(i < j and x[0] < y[0], "time")
        for period in range(low, high + 1):
            check(max(x[1:]) <= period <= min(y[1:]), "outside bracket")
            h = (loss[j] - loss[i]) * period**3 * y[0]
            check((-h).exp() > moment(r, arb(y[0]) / x[0]), ("finite", period))
            check(period not in covered, "repeated")
            covered.add(period)
    check(covered == set(range(a, u)), "missing")
    return len(covered)


def run(path):
    rows = json.loads(path.read_text())
    totals = [audit(c) for c in rows]
    print(
        "Arb", ctx.prec, "bits, verified", len(totals), "routes and", sum(totals), "individual periods"
    )
    print("finite prefix counts", *totals)


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("paths.json"))
