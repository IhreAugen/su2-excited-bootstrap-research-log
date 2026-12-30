"""Spectral lower bounds from nonnegative rows on the short box.
The only modified bonds are the two-source ones checked in pair_blocks.py.
An optional design step writes a fresh file, and never certifies a row.
"""

from pathlib import Path
import sys
from fractions import Fraction as Q
from math import lcm
import gzip

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "profiles"))
from rows import read, need

DEN = 10**5
LAMBDA = Q(53, 50)
PRESSURE = 54 * Q("0.09459")
ORIGIN = Q("4.47")
# Electric sector (folding y,z), removed q<=cut, minimum signed Laplacian
# eigenvalue (or -1), floor above -4.47 and bond factor, each in 1e-5.
TESTS = [
    (0, 0, -1, 11270, 72000),
    (0, 12, -1, 14840, DEN),
    (1, 0, 0, 6425, DEN),
    (1, 0, 1, 6580, 93542),
    (1, 0, 2, 6740, 86603),
    (1, 0, 3, 6905, 79057),
    (1, 0, 4, 7085, 70711),
    (1, 0, 5, 7275, 61238),
    (1, 0, 6, 7500, 50000),
    (1, 0, 7, 7760, 35356),
    (1, 0, 8, 8330, 100),
    (1, 6, -1, 11660, DEN),
    (1, 12, -1, 14080, DEN),
    (2, 0, -1, 12050, DEN),
    (2, 9, -1, 14050, DEN),
    (3, 0, -1, 13925, DEN),
    (6, 0, -1, 16640, DEN),
    (7, 0, -1, 17350, DEN),
]
ARCHIVE = HERE / "sectors.gz"


def special(i, j, labels):
    if i in (3, 7) or j in (3, 7):
        return max(labels[i][2], labels[j][2]) < 32
    return (i, j) in ((0, 4), (4, 0))


def included(labels, trial):
    s, c = trial[:2]
    return [i for i, (_, a, b) in enumerate(labels) if a == s and b > c]


def design(data, path):
    import numpy as np
    from scipy.sparse import csr_matrix
    from iterate import edges

    scale, labels, _, levels = data
    src, dst, top, w = edges(data)
    sectors = np.array([s for m, s, q in labels])[src]

    def candidate(trial):
        s, cut, mode, gap, rho = trial
        use = included(labels, trial)
        h = np.array([labels[i][2] / 4 for i in use])
        a = float(ORIGIN) - gap / DEN
        L = float(LAMBDA)
        B = float(PRESSURE)
        P = h + a
        W = (h + B) / L

        def matrix(mask, v):
            b = csr_matrix((v, (src[mask], dst[mask])), shape=(len(labels),) * 2)
            return b[use, :][:, use]

        d = (sectors == s) & (top == 0)
        rates = w[d] / scale
        if rho != DEN:
            rates *= np.array(
                [
                    rho / DEN if special(i, j, labels) else 1
                    for i, j in zip(src[d], dst[d], strict=True)
                ]
            )
        K = matrix(d, rates)
        f = (sectors == s) & (top > 0)
        t = top[f] / 4
        G = matrix(f, (w[f] / scale**2) / (t + a - (t + B) / L))
        x = np.ones(len(use))
        y = 0.6 * x
        for it in range(1800):
            z = G @ (x - y)
            u = (K @ x + z + 1.0e-6) / P
            v = np.minimum(u, (K @ y + z) / W)
            v /= u.max()
            u /= u.max()
            move = max(np.max(abs(u - x)), np.max(abs(v - y)))
            x, y = u, v
            if move < 1.0e-12:
                break
        print("candidate", s, cut, mode, gap, it + 1, flush=True)
        return [
            f"{round(float(a) * 10**11)}:{round(float(b) * 10**11)}"
            for a, b in zip(x, y, strict=True)
        ]

    with (
        path.open("xb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out,
    ):
        for trial in TESTS:
            out.write((" ".join([*map(str, trial), *candidate(trial)]) + "\n").encode())


def records(path=ARCHIVE):
    with gzip.open(path, "rt") as data:
        for trial, row in zip(TESTS, data, strict=True):
            fields = row.split()
            need(trial == tuple(map(int, fields[:5])), "header")
            pairs = []
            for w in fields[5:]:
                a, b = map(int, w.split(":"))
                need(0 <= b <= a and a > 0, "weights")
                pairs.append((a, b))
            yield trial, pairs


def verify(data, trial, pairs):
    scale, labels, rows, levels = data
    sector, cut, nu, m, rho = trial
    need(scale == 10**9 and min(levels) == 37 and 0 < rho <= DEN, "graph")
    if nu >= 0:
        need(
            sector == 1
            and cut == 0
            and 0 <= nu <= 8
            and 8 * rho**2 >= (8 - nu) * DEN**2,
            "cycle",
        )
    elif rho < DEN:
        need((sector, cut) == (0, 0), "special")
    delta = ORIGIN - Q(m, DEN)

    def h(q):
        return Q(q, 4) + delta

    def w(q):
        return (Q(q, 4) + PRESSURE) / LAMBDA

    need(h(38) - w(38) > h(37) - w(37) > 0, "infinite")
    dd = {q: 1 / (scale**2 * (h(q) - w(q))) for q in levels}
    den = lcm(
        scale * DEN,
        delta.denominator,
        *(a.denominator for a in dd.values()),
        *(w(q).denominator for q in range(37)),
    )
    P = [int(den * h(q)) for q in range(37)]
    W = [int(den * w(q)) for q in range(37)]
    direct = den // (DEN * scale)
    U = {q: int(den * a) for q, a in dd.items()}
    ids = included(labels, trial)
    vals = dict(zip(ids, pairs, strict=True))
    margins = []
    for i in ids:
        q = labels[i][2]
        x, y = vals[i]
        score = P[q] * x * x - W[q] * y * y
        for j, k, v in rows[i]:
            if j not in vals:
                continue
            a, b = vals[j]
            if k:
                score -= v * U[k] * (x - y) * (a - b)
            else:
                score -= (
                    direct
                    * v
                    * (rho if special(i, j, labels) else DEN)
                    * (x * a - y * b)
                )
        need(score > 0, "negative row", trial, i, score)
        margins.append(score * 10**12 // (den * x * x))
    return vals, min(margins)


def main():
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--design", type=Path)
    ap.add_argument("--data", type=Path, default=ARCHIVE)
    opt = ap.parse_args()
    data = read()
    if opt.design:
        return design(data, opt.design)
    from pair_blocks import check_blocks

    print("charge cut eigenvalue gap rho #rows min_slack_floor_x1e12")
    for trial, pairs in records(opt.data):
        vals, slack = verify(data, trial, pairs)
        print(*trial, len(vals), slack, flush=True)
        if trial[:2] == (0, 0):
            check_blocks(data, vals, trial[4], DEN, PRESSURE / LAMBDA)
    print("PASS", len(TESTS), "spectral floors")


if __name__ == "__main__":
    main()
