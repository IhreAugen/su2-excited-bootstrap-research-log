"""The inverse multiplier of the two-slope lower bound on each energy eigenspace."""

from graded import data, HERE, Q, defaultdict, cache
from split import tail
from trace37 import supports
from support import GAIN, need
import csv
import sys

sys.path[:0] = [str(HERE.parent / j) for j in ("kinetic", "fullgram")]
from estimate import trial, mon, r, Poly, bilinear, cube, LONG, paths, prove, verify  # noqa: E402
from margins import cost_bound, pen, budgets  # noqa: E402


@cache
def inputs():
    A, C = data()
    return A, C, cube(3)


@cache
def weights(R, electric=None):
    A, C, B = inputs()
    t = supports(R)["slope"] if electric is None else None
    pairs = [defaultdict(Q) for _ in range(3)]
    for (i, j, e), c in C.items():
        if not e:
            continue
        s = (t * e + GAIN * max(0, e - 37)) / 4 if electric is None else electric(R, e)
        value = c / s
        for tab in pairs:
            tab[i, j] += value
            value *= Q(e, 4)
    return pairs


SHORT = ("0", ".00595", ".01375", ".01034", ".06539", ".1276", ".59977")


def polys(R, loss, amplitude=4, *, electric=None, short=SHORT, long=LONG):
    A, C, B = inputs()
    p, N, H, W = A
    B0, B1, B2 = weights(R, electric)
    b = Poly(p[:15]) + loss * mon(14) * (amplitude - (amplitude - 1) * r * r / (R * R))
    k = 6
    a = trial(k, short)
    u = trial(7, long)
    v = a + [Poly(0)]
    Y = [Poly(0)] + [v[i] - r * v[i - 1] for i in range(1, k + 2)]
    Z = [Poly(0)] + [
        b * v[i] - r * sum(p[j] * v[i + j - 1] for j in range(2, k + 2 - i)) for i in range(1, k + 2)
    ]
    rem = bilinear(B2, Y, Y) + 2 * bilinear(B1, Y, Z) + bilinear(B0, Z, Z)
    f = bilinear(H, a, a) - r * bilinear(W, a, a) + b * bilinear(N, a, a)
    _, G, K, D = B
    n = bilinear(G, u, u)
    rew = r * bilinear(D, u, u) - bilinear(K, u, u)
    return [
        (b - Q("4.46") * r * r).drop(2),
        (Q("4.54") * r * r - b).drop(2),
        (f - rem).drop(14),
        n,
        rew.drop(2),
        rew - Q(3, 2) * b * n,
    ]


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
    with (HERE / "table.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            R, T, y, eps, s, g = map(Q, line)
            need(prev < R <= Q(".67") and Q(".55") <= R and min(T, y, eps) > 0, "table")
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
