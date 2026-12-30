"""Arb check using the signed spectra, a separate rank table and
log-convex chord bounds on the Boltzmann weights."""

import sys
from collections import Counter
from flint import arb, ctx
from sector_rows import HERE, TESTS

sys.path.insert(0, str(HERE.parent / "eighth"))
from rebuild_wave import recover, require

ctx.prec = 256


def shifts():
    coeff = [10000, 9998, 9996, 9988, 9989, 10042, 9914, 9347, 7730]
    for j, d in enumerate([2518, 1403, 302]):
        _, N, H, W = recover("A", j, 8)[0]

        def form(M):
            return sum(x * coeff[i] * coeff[k] for (i, k), x in M.items())

        q = arb((form(W) - form(H)) / form(N))
        require(q > arb(4470000 + d) / 1000000, "shift")
        print("shift", j, (q - arb("4.47")).str(14))
        yield arb(d) / 1000000


def rank():
    t = Counter()
    for row in (HERE.parent / "trace60/flux60.txt").read_text().splitlines():
        q, k, odd, num = map(int, row.split())
        if q <= 12 and q > 0:
            t[q, odd] += num
    require(t == {(6, 1): 9, (9, 0): 12, (12, 1): 36, (12, 0): 90}, "short modes")


def evaluate(d, j, plus, auxiliary=18, budget=639):
    floor = {(s, q, l0): v for s, q, l0, v, _ in TESTS}
    vals = [floor[0, 0, -1]] * 90 + [floor[2, 0, -1]] * 12
    tail = min(floor[s, q, -1] for s, q in [(0, 12), (2, 9), (6, 0)])
    if not plus:
        labels = [
            [0, 3, 3, 3, 3, 6, 6, 6, 6],
            [1, 1, 4, 4, 4, 4, 4, 7, 7],
            [2, 2, 2, 2, 5, 5, 5, 5, 8],
        ][j]
        vals += [floor[1, 0, k] for k in labels] + 36 * [floor[1, 6, -1]]
        tail = min(tail, *(floor[s, q, -1] for s, q in [(1, 12), (3, 0), (7, 0)]))
    require(max(vals) < tail, "ordering")
    summary = Counter(vals)
    ceiling = (-arb(tail) * auxiliary / 100000).exp()
    start = [((arb(-m) * auxiliary / 100000).exp(), n) for m, n in summary.items()]

    def obj(t):
        p = arb(t) / auxiliary
        slope = ceiling ** (p - 1)
        # For x^p - slope*x, the maximum on [0,y] is attained at y>=ceiling.
        return (budget * slope + sum(n * (y**p - slope * y) for y, n in start)) * (
            -d * t
        ).exp()

    goal = arb("0.003" if plus else "0.02")
    a, b = auxiliary + 1, 200
    while b - a > 1:
        k = (a + b) // 2
        if obj(k) > goal:
            a = k
        else:
            b = k
    require(obj(a) > goal > obj(b), "threshold")
    print(j, int(plus), b, obj(b).str(13), "previous", obj(a).str(13))
    return b


def main():
    rank()
    d = list(shifts())
    for p, t in [(False, 98), (True, 107)]:
        require(max(evaluate(x, j, p) for j, x in enumerate(d)) == t, "common time")
    print("PASS rank count, vacuum shifts and upper chords")


if __name__ == "__main__":
    main()
