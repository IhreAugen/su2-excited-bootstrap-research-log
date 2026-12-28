"""Two-moment heat ceilings and the polarized residual, with fixed spatial paths."""

import csv
import sys
from damping import fee, classes, Q, MAX, HERE, RHO, need
from polarized import propose, prove, polynomial
from model import routes, propagated
from prove import phi


def design(R):
    from math import exp, expm1, log

    w, e = propose(R)
    pairs, coef, m, k = classes(R)
    data = [(float(c), float(v)) for c, v in pairs]
    possible = []
    for i in range(1600, 3601):
        t = i / 200
        z = exp(-float(k) * t)
        if z >= float(RHO):
            continue
        rem = 2 * 7**48
        for c in reversed(coef):
            rem = c + z * rem
        val = t * float(e) + 1.5 * (sum(c * exp(-t * v) for c, v in data) + rem * exp(-t * float(m)))
        if 0 < val < 0.6:
            possible.append((t, -log(expm1(val))))
    scores = []
    for s, (x, g, _) in routes().items():
        T, u = min((max(t, t * float(x) / d), t) for t, d in possible)
        T = Q(int(1000 * T) + 1, 1000)
        ok = fee(R, e, 2 * T) < 2 * s
        scores.append((not ok, -g / T if ok else -s, T, Q(round(u * 200), 200), s))
    rejected, neg, T, u, s = min(scores)
    return R, T, u, w, e, s, Q() if rejected else -neg


def verify(R, T, u, w, e, s, g):
    need(Q(".5") <= R <= MAX and 8 <= u <= T and min(w, e, s) > 0, "range")
    poly = prove(polynomial(R, w), R, e)
    x, h, first = propagated(s)
    need(first >= 2, "late time")
    early = phi(x * u / T)[0] - fee(R, e, u)
    late = 2 * s - fee(R, e, 2 * T)
    need(early > 0 and ((0 < g == h / T and late > 0) or (g == 0 and late < 0)), "verdict", R)
    return poly, early, late


def run(path):
    print("R T u floor_x1e12 (b_lo b_hi remainder norm reward energy early late) budget gap")
    last = Q()
    with path.open() as f:
        for row in list(csv.reader(f))[1:]:
            spec = list(map(Q, row))
            R, T, u, _, _, s, g = spec
            need(R > last, "order")
            p, a, b = verify(*spec)
            print(R, T, u, *(x * 10**12 // 1 for x in [*p, a, b]), s, g, flush=True)
            last = R


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print("R,T,early,loss,eps,budget,gap")
        for a in sys.argv[1:]:
            print(*design(Q(a)), sep=",", flush=True)
    else:
        run(HERE / "table.csv")
