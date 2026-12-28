"""Sixth order on the short box with the sharper 36-quarter estimates."""

from trace37 import tail, supports, HERE, Q, need
import csv
import sys
from functools import cache

sys.path.insert(0, str(HERE.parent / "sixth"))
from candidate import data, comparison, trial, SHORT, LONG, Poly, mon, r, pen, cost_bound  # noqa: E402
from margins import budgets  # noqa: E402
from estimate import paths, prove, verify  # noqa: E402


def polys(R, loss):
    A, B, J = data()
    b = Poly(A[0][:15]) + loss * mon(14) * (3 - 2 * r * r / (R * R))
    test = comparison(A, B, J, trial(6, SHORT), trial(7, LONG), b, R, supports(R)["slope"], Q(".92"))
    return [f.drop(i) for f, i in test]


def choose(R, eps, lo=145, hi=320):
    opt = []
    for i in range(lo, hi + 1):
        T = Q(i, 10)
        cost = T * eps + Q(3, 2) * sum(tail(R, T))
        gap, s = max([(g / T, s) for s, g in budgets() if s > cost] + [(Q(0), Q(0))])
        opt.append((-gap, cost, T, s))
    neg_gap, _, T, s = min(opt)
    return T, s, -neg_gap


def suggest(R):
    x = pen(R, polys)
    eps = cost_bound(R, polys(R, x))
    T, s, g = choose(R, eps)
    return R, T, x, eps, s, g


@cache
def route(s):
    (entry,) = [p for p in paths() if Q(p["budget"]) == s]
    verify(entry)
    return Q(entry["gap"])


def run():
    prev = Q()
    print("R T floors 1e12 (lower upper Schur norm trial bias) delta_ceil_1e12 gap")
    with (HERE / "six.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            R, T, y, eps, s, g = map(Q, line)
            need(prev < R <= Q(".67") and min(T, y, eps) > 0, "table")
            prev = R
            m = prove(polys(R, y), R, eps)
            d = T * eps + Q(3, 2) * sum(tail(R, T))
            if g or s:
                need(d < s and g > 0 and g * T <= route(s), "propagation", R)
            else:
                need(d >= max(x for x, _ in budgets()), "rejected test", R)
            print(R, T, *(x * 10**12 // 1 for x in m), -(-d * 10**12 // 1), g, flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("R,T,loss,eps,budget,gap")
        for value in sys.argv[1:]:
            print(*suggest(Q(value)), sep=",", flush=True)
    else:
        run()
