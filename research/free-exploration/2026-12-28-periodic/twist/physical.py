"""Check the two physical times, the signed quadratic forms and all required lattice sizes."""

from pressure import Q, HERE, need, propose, checked, FIRST, LAST
from fourth import heat, preparation, up, LARGE, RHO, ORDER
from transport import one, paths, exp_up, SCALE, exponential
from functools import cache
from math import isqrt
import csv
import sys

P = Q(3, 2)


def raised(q):
    need(q >= 0, "nonnegative mass")
    return q * Q(isqrt(q * SCALE**2 // 1) + 1, SCALE)


def early(R, t, e, magnetic=True, electric=True):
    # The removed term is exactly the first summand of the certified majorant.
    u = heat(R, t)
    (gap, n, z) = preparation(R)[0][0]
    need(n == 9 and not z, "first nine")
    plus = u - 9 * up(t * gap) if electric else u
    need(0 < plus <= u, "charge-restricted trace")
    w = [exp_up(t * v / P) for v in e]
    total = w[0] * (1 + u)
    peak = (1 + plus) * ((w[0] + 2 * w[1] + w[2]) / 4 if magnetic else w[0])
    need(1 <= peak <= total <= 2 * peak, "majorization")
    return raised(peak) + raised(total - peak)


@cache
def trial_search(R, e):
    from math import exp, log

    rows, cs, m, k = preparation(R)
    shape = [tuple(map(float, row)) for row in rows]
    out = []
    for j in range(1800, 2441):
        t = j / 200
        z = exp(-t * float(k))
        if z > float(RHO):
            continue
        rest = 2 / float(RHO) ** ORDER
        for val in reversed(cs):
            rest = float(val) + rest * z
        plus = float(LARGE) * rest * exp(-float(m) * t) + sum(
            (a + b * t) * exp(-v * t) for v, a, b in shape[1:]
        )
        full = plus + 9 * exp(-t * shape[0][0])
        w = [exp(t * float(v) / 1.5) for v in e]
        total = w[0] * (1 + full)
        peak = (1 + plus) * (w[0] + 2 * w[1] + w[2]) / 4
        bound = peak**1.5 + (total - peak) ** 1.5
        if 1 < bound < 1.5:
            out.append((Q(j, 200), -log(bound - 1) / t))
    return out


def design(R, budgets=None):
    if budgets is None:
        budgets = [propose(R, k) for k in range(3)]
    e = tuple(b[1] for b in budgets)
    samples = trial_search(R, e)
    options = []
    for s, row in paths().items():
        x = float(row["start"])
        g = Q(row["gap"])
        t, u = min((max(float(u), x / v), u) for u, v in samples)
        T = Q(int(1000 * t) + 2, 1000)
        excess = P * heat(R, 2 * T)
        ok = T * e[0] + excess / 2 < s and T * e[2] + excess / 2 < 3 * s / 4
        options.append((not ok, -g / T if ok else -s, T, u, s))
    fail, neg, T, u, s = min(options)
    return [R, T, u, *(v for pair in budgets for v in pair), s, 0 if fail else -neg]


def verify(R, T, t, w0, e0, w1, e1, w2, e2, s, g):
    need(FIRST < R <= LAST and T >= t >= 8 and min(w0, w1, w2) > 0 and e0 > e1 > e2 > 0, "inputs")
    least = min(
        v for j, (w, e) in enumerate([(w0, e0), (w1, e1), (w2, e2)]) for v in checked(R, w, e, j)
    )
    x, speed, *_ = one(s)
    target = 1 + Q(exponential(x * t / T)[0], SCALE)
    a = target - early(R, t, (e0, e1, e2))
    b = 2 * s - 2 * T * e0 - P * heat(R, 2 * T)
    c = P * s - 2 * T * e2 - P * heat(R, 2 * T)
    need(least > 0 and a > 0 and c > 0, "pressure and time", R)
    need(
        (g > 0 and b > 0 and g * T == speed and g <= Q(75, 1136)) or (g == 0 and b < 0),
        "gap or failure",
        R,
    )
    return least, a, b, c


def run(table):
    print("R T early floor_x1e12 (forms early late double_twist) route gap")
    prev = 0
    with table.open() as f:
        for line in list(csv.reader(f))[1:]:
            row = list(map(Q, line))
            need(row[0] > prev, "order")
            prev = row[0]
            print(*row[:3], *[x * 10**12 // 1 for x in verify(*row)], *row[-2:], flush=True)


HEADER = "R,T,early,w0,e0,w1,e1,w2,e2,budget,gap"
if __name__ == "__main__":
    if sys.argv[1:2] == ["--design"]:
        print(HEADER)
        for item in sys.argv[2:]:
            print(*design(Q(item)), sep=",", flush=True)
    else:
        run(HERE / "table.csv")
