"""Integer row inequalities for the energy-dependent support on the short torus."""

from fractions import Fraction as Q
from math import isqrt, lcm
import csv
import gzip

from condense import HERE, need, CUT

F = 1000
BASE = Q("4.46")
LAMBDA = Q(".9")
COST = Q(".09743")
GAIN = Q(".244")


def parameters(path=None):
    with (path or HERE / "targets.csv").open() as f:
        for row in csv.DictReader(f):
            for name in ("first", "other", "bulk", "slope"):
                yield Q(row["R"]), name, Q(row[name])


def read(path=None):
    with gzip.open(path or HERE / "low.gz", "rt") as f:
        n, scale = map(int, next(f).split())
        labels = []
        rows = [[] for _ in range(n)]
        need(n > 0 and scale > 0, "header")
        for i in range(n):
            key, m, s, e, *tail = next(f).split()
            m, s, e = map(int, (m, s, e))
            need(i == int(key) and m > 0 and 0 < e <= CUT and s in (0, 1, 2, 3, 6, 7), "label", i)
            labels.append((m, s, e))
            prev = (-1, -1)
            for field in tail:
                j, q, w = map(int, field.split(":"))
                need(i <= j < n and (q == 0 or q > CUT) and prev < (j, q) and w > 0, "arc", i, j, q)
                rows[i].append((j, q, w))
                prev = j, q
        need(not f.read(), "end")
    # Rebuild the reflected half from the orbit measure. Append only to later rows.
    for i, line in enumerate(rows):
        m, s, e = labels[i]
        for j, q, w in line:
            if j <= i:
                continue
            z, rem = divmod(m * w, labels[j][0])
            need(rem == 0 and labels[j][1] == s, "detailed balance", i, j)
            rows[j].append((i, q, z))
    levels = sorted({q for row in rows for _, q, _ in row if q})
    return scale, labels, rows, levels


def factor(name, r, q):
    if q > CUT:
        return F
    if name in ("slope", "bulk", "gt24", "gt27") or (name == "other" and r >= Q(".64")):
        return isqrt(F * F * q // (CUT + 1))
    exp = 4 if name == "first" else 3
    a, b = 0, F + 1
    while a + 1 < b:
        i = (a + b) // 2
        if i**5 * (CUT + 1) ** exp <= F**5 * q**exp:
            a = i
        else:
            b = i
    return a


def take(name, s, e):
    if name == "slope":
        return s == 0
    if name == "first":
        return s == 1
    if name == "other":
        return e > 6
    if name == "bulk":
        return e > 12
    if name in ("gt24", "gt27"):
        return e > int(name[2:])
    raise ValueError(name)


def floor_value(name, x, q):
    return (x * q + GAIN * max(0, q - CUT - 1)) / 4 if name == "slope" else x


def system(data, case):
    scale, labels, _, high = data
    r, name, x = case
    need(r > 0 and x > 0 and r < LAMBDA, "positive")
    a = {q: factor(name, r, q) for q in range(CUT + 1)}

    def d(q):
        h = Q(q, 4)
        f = Q(a[q], F) if q <= CUT else 1
        return h + BASE * r * r - floor_value(name, x, q) - f * f * r * (h + 54 * COST) / LAMBDA

    need(d(CUT + 2) > d(CUT + 1) > 0, "outside", case)
    used = [i for i, (_, s, q) in enumerate(labels) if take(name, s, q)]
    need(used, "empty")
    w = [a[q] for _, s, q in labels]
    diag = {q: d(q) for q in {labels[i][2] for i in used}}
    need(min(diag.values()) > 0, "low diagonal", case)
    # Unified denominator. Elimination of two low-high couplings removes one F^2.
    direct = r / (scale * F * F)
    high_coeff = {q: (r / (scale * F)) ** 2 / d(q) for q in high}
    den = lcm(*(v.denominator for v in [direct, *diag.values(), *high_coeff.values()]))
    return (
        used,
        w,
        {q: int(t * den) for q, t in diag.items()},
        int(direct * den),
        {q: int(t * den) for q, t in high_coeff.items()},
        den,
    )


def verify(data, case, low):
    _, labels, rows, _ = data
    used, f, D, u, v, den = system(data, case)
    need(len(low) == len(used) and all(type(x) is int and x > 0 for x in low), "witness", case)
    w = [0] * len(rows)
    for i, x in zip(used, low, strict=True):
        w[i] = x
    z = [(F - f[i]) * x for i, x in enumerate(w)]
    margin = []
    for i in used:
        a = f[i]
        regular = 0
        through = 0
        for j, q, t in rows[i]:
            if q:
                through += t * z[j] * v[q]
            elif w[j]:
                regular += t * w[j] * (F * F - a * f[j])
        excess = D[labels[i][2]] * w[i] - u * regular - (F - a) * through
        need(excess > 0, "Schur", case, i)
        margin.append(excess * 10**9 // (den * w[i]))
    return len(used), min(margin), max(low)


def records(path=None):
    with gzip.open(path or HERE / "witness.gz", "rt") as f:
        for r, k, x in parameters():
            a, b, c, *tail = next(f).split()
            need((Q(a), b, Q(c)) == (r, k, x), "case")
            yield (r, k, x), list(map(int, tail))
        need(not f.read(), "trailing")


if __name__ == "__main__":
    data = read()
    print("R case target low slack_floor_1e9 max_weight")
    for case, weights in records():
        print(*case, *verify(data, case, weights), flush=True)
