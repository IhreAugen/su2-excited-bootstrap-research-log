"""Exact weighted diagonal dominance. Read all low rows and generate high rows by detailed balance."""

from fractions import Fraction as Q
from pathlib import Path
from math import isqrt, lcm
import csv
import gzip

HERE = Path(__file__).resolve().parent
CUT = 32
F = 1000
LAMBDA = Q(9, 10)
COST = Q(9743, 100000)


def require(test, *detail):
    if not test:
        raise ArithmeticError(detail)


def cases():
    with (HERE / "parameters.csv").open() as f:
        for row in csv.DictReader(f):
            r = Q(row["R"])
            for name in ("first", "other", "bulk", "slope"):
                yield (r, name, Q(row[name]))


def graph(path=None):
    if path is None:
        path = HERE / "graph.txt.gz"
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as f:
        nlow, n, b, scale = map(int, next(f).split())
        h = []
        mult = []
        charge = []
        for i in range(n):
            u, m, s, e, k, *w = map(int, next(f).split())
            require(
                i == u and len(w) == k and m > 0 and e > 0 and ((e <= CUT) == (i < nlow)), "label", i
            )
            h.append(e)
            charge.append(s)
            mult.append(m)
        rows = [{} for _ in h]
        for _ in range(b):
            i, j, t = map(int, next(f).split())
            require(
                0 <= i < nlow and 0 <= j < n and charge[i] == charge[j] and t > 0 and j not in rows[i],
                "edge",
                i,
                j,
            )
            rows[i][j] = t
            if j >= nlow:
                u, rem = divmod(t * mult[i], mult[j])
                require(rem == 0, "reverse")
                rows[j][i] = u
        require(not f.read(), "trailing")
    for i in range(nlow):
        for j, t in rows[i].items():
            require(t * mult[i] == mult[j] * rows[j][i], "balance")
    return h, charge, nlow, rows, scale


def factors(r, name, x, h, charge):
    mass, tau = (0, x) if name == "slope" else (x, 0)
    b = Q("4.46") * r * r
    alpha = r / LAMBDA

    # Outside the finite list all f=1. Ensure positivity for every omitted label.
    def diag(q, a):
        e = Q(q, 4)
        return (1 - tau) * e + b - mass - alpha * (e + 54 * COST) * Q(a * a, F * F)

    require(alpha + tau < 1 and diag(CUT + 1, F) > 0, "unseen labels", r, name)

    def f(q):
        if q > CUT:
            return F
        if name == "slope" or (name == "bulk" and r > Q(".5")) or (name == "other" and r > Q(".575")):
            return isqrt(F**2 * q // (CUT + 1))
        if name in ("bulk", "other"):
            return max(i for i in range(F + 1) if i**5 * (CUT + 1) ** 4 <= F**5 * q**4)
        return F * q // (CUT + 1)

    def take(q, s):
        if name == "slope":
            return s == 0
        if name == "first":
            return s == 1
        if name == "other":
            return q > 6
        if name == "bulk":
            return q > 12
        raise ValueError(name)

    a = {q: f(q) for q in set(h)}
    d = {q: diag(q, t) for q, t in a.items()}
    used = [i for i, (q, s) in enumerate(zip(h, charge, strict=True)) if take(q, s)]
    require(all(d[h[i]] > 0 for i in used), "diagonal", r, name)
    return used, a, d


def system(data, params):
    r, name, x = params
    h, s, nlow, rows, scale = data
    used, f, d = factors(*params, h, s)
    J = r / (scale * F**2)
    den = lcm(J.denominator, *(v.denominator for v in d.values()))
    t = int(J * den)
    D = {k: int(dk * den) for k, dk in d.items()}
    mask = bytearray(len(h))
    for i in used:
        mask[i] = 1
    return used, f, D, den, t, mask


def verify(data, params, low):
    h, s, nlow, rows, _ = data
    used, f, D, den, t, mask = system(data, params)
    w = [0] * len(h)
    small = [i for i in used if i < nlow]
    require(len(low) == len(small) and all(type(k) is int and k > 0 for k in low), "weights", params)
    for i, k in zip(small, low, strict=True):
        w[i] = k

    # For high labels choose the smallest integer strictly larger than the Schur solution.
    def off(i):
        a = f[h[i]]
        return t * sum(v * (F**2 - a * f[h[j]]) * w[j] for j, v in rows[i].items() if mask[j])

    for i in used:
        if i >= nlow:
            w[i] = off(i) // D[h[i]] + 1
            require(D[h[i]] * w[i] > off(i), "high", i)
    slack = []
    for i in small:
        gap = D[h[i]] * w[i] - off(i)
        require(gap > 0, "low", params, i, gap)
        slack.append(gap * 10**9 // (den * w[i]))
    return len(small), len(used) - len(small), min(slack), max(w)


def read(path=None):
    with gzip.open(path or HERE / "weights.txt.gz", "rt") as stream:
        for p in cases():
            r, k, x, *z = next(stream).split()
            require((Q(r), k, Q(x)) == p, "case")
            yield p, list(map(int, z))
        require(not stream.read(), "trailing weights")


if __name__ == "__main__":
    data = graph()
    print("R type bound low high low_slack_floor_times_1e9 largest_weight")
    for p, z in read():
        print(*p, *verify(data, p, z), flush=True)
