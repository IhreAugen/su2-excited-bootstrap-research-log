"""Uniform supports and an unbounded-spin thermal tail for the short torus."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb
import sys

from dominance import CUT, HERE, LAMBDA, COST, cases, require

sys.path.insert(0, str(HERE.parent / "ratios"))
sys.path.insert(0, str(HERE.parent / "projections"))
from check import SCALE, exponential  # noqa: E402
from free import graph  # noqa: E402

BASE = Q("4.46")
RHO = Q(1, 10)
M = 24
START = 11


@cache
def ladder():
    table = {}
    for r, name, x in cases():
        table.setdefault(r, {})[name] = x
    result = {}
    free = {"first": Q(3, 2), "other": Q(9, 4), "bulk": Q(15, 4), "slope": Q(1)}
    prev = free
    last = Q(0)
    for r, row in table.items():
        require(last < r < LAMBDA, "endpoints")
        values = []
        for k, y in row.items():
            z = prev[k]
            # The chord defect divided by the identity (slope: by h>=3).
            a = BASE * (r - last) ** 2 / (3 if k == "slope" else 1)
            require(z >= y > 0, "decreasing endpoints", k, r)
            m = y - max(Q(), a + y - z) ** 2 / (4 * a)
            if last:
                m = min(m, result[last][k])
            values.append((k, m))
        d = dict(values)
        require(0 < d["first"] <= d["other"] <= d["bulk"] and d["slope"] > 0, "ladder")
        result[r] = d
        prev = row
        last = r
    return result


def supports(R):
    require(R >= 0, "coupling")
    R = Q(R)
    table = ladder()
    hi = next(r for r in table if R <= r)
    if hi == R or hi == min(table):
        return table[hi]
    lo = max(r for r in table if r < R)
    v = (R - lo) / (hi - lo)
    out = {}
    raw = {(r, name): y for r, name, y in cases()}
    for k in table[hi]:
        start, end = raw[lo, k], raw[hi, k]
        a = BASE * (hi - lo) ** 2 / (3 if k == "slope" else 1)
        require(start - end >= a, "chord monotonicity")
        out[k] = min(table[lo][k], (1 - v) * start + v * end - a * v * (1 - v))
    require(out["first"] <= out["other"] <= out["bulk"], "order")
    return out


@cache
def census():
    by_size = Counter()
    by_h = Counter()
    for raw in (HERE / "census.txt").read_text().splitlines():
        s, q, n, count, dim = map(int, raw.split())
        require(
            0 < q <= CUT
            and 0 < count <= dim
            and n < START
            and 3 * n <= q
            and (s == 1 if q == 6 else q >= 9),
            "census",
        )
        require(q <= 12 or q >= 15, "bulk")
        by_size[n] += dim
        by_h[q] += dim
    return by_size, by_h


@cache
def loops():
    adj = graph()
    next_edge = {e: [q for _, q in adj[y] if q != -e] for x, legs in adj.items() for y, e in legs}
    trace = [0] * M
    for initial in next_edge:
        counts = {initial: 1}
        for n in range(1, M):
            updated = Counter()
            for e, v in counts.items():
                for u in next_edge[e]:
                    updated[u] += v
            counts = updated
            trace[n] += counts[initial]
    primitive = [0] * M
    cycles = [0] * M
    series = [1] + [0] * (M - 1)
    for k in range(1, M):
        proper = [j for j in range(1, k) if k % j == 0]
        primitive[k], r = divmod(trace[k] - sum(2 * j * primitive[j] for j in proper), 2 * k)
        require(r == 0 and primitive[k] >= 0, "cycle")
        cycles[k] = primitive[k] + sum(primitive[j] for j in proper)
        if not cycles[k]:
            continue
        series = [
            sum(comb(cycles[k] + a - 1, a) * series[i - k * a] for a in range(i // k + 1))
            for i in range(M)
        ]
    bound = sum(v * RHO**k for k, v in enumerate(cycles)) + 108 * 5 ** (M - 1) * RHO**M / (1 - 5 * RHO)
    require(0 < bound < 1, "ordered majorant")
    low, _ = census()
    require(all(series[n] >= low[n] for n in low), "occupation")
    hidden = sum(series[n] - low[n] for n in range(1, START))
    return series, hidden, 1 / (1 - bound)


def up(t):
    return Q(exponential(t)[1], SCALE)


def tail(R, T):
    R = Q(R)
    T = Q(T)
    table = supports(R)
    _, h = census()
    a = h[6]
    b = sum(v for e, v in h.items() if 6 < e <= 12)
    c = sum(v for e, v in h.items() if e > 12)
    u = [n * up(T * table[k]) for k, n in zip(("first", "other", "bulk"), (a, b, c), strict=True)]
    k = 1 - R / LAMBDA
    d = 54 * COST * R / LAMBDA - BASE * R**2
    nu = k * Q(CUT + 1, 4) - d
    require(
        T > 0 and nu > 0 and 2 * BASE * R <= 54 * COST / LAMBDA and START * 3 == CUT + 1, "tail slope"
    )
    x = up(T * k * Q(3, 4))
    require(0 < x <= RHO, "series radius")
    coeff, hidden, majorant = loops()
    factor = (
        hidden
        + sum(v * x**j for j, v in enumerate(coeff[START:]))
        + majorant * x ** (M - START) / RHO**M
    )
    u.append(factor * up(T * nu))
    return tuple(u)


if __name__ == "__main__":
    print("free dimensions by occupation", sorted(census()[0].items()))
    print("free dimensions by 4h", sorted(census()[1].items()))
    print("cycle coefficients, hidden, ordered bound", *loops())
    print("R first other bulk slope T first other bulk tail total (last five columns ceil x 1e12)")
    for (r, row), t in zip(
        ladder().items(), (11, 12, 14, 15, 16, 17, 18, 20, 22, 26, 33, 58, 110), strict=True
    ):
        parts = tail(r, t)
        print(r, *row.values(), t, *[-(-u * 10**12 // 1) for u in (*parts, sum(parts))])
