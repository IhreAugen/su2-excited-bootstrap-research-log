"""Excited-state min-max bounds on A=(2,3,3). Compressed integer check.
Width is the last explicitly weighted q; all higher q enter through a Schur term.
Generate candidates separately with --design NEWFILE. Use --data to test them.
"""

import argparse
from fractions import Fraction as Q
from math import lcm
import gzip
import json
from pathlib import Path
from window_a import HERE, authenticate
from sector_rows import TESTS, DEN, ORIGIN, included, special, need
from pair_blocks import check_blocks

# Same ordered (sector, deleted through q, line eigenvalue) as the first table.
# The new entries are lower floors in 1e-5 units. They are inputs to be checked.
FLOORS = {
    36: [
        12570,
        16790,
        7210,
        7375,
        7545,
        7730,
        7920,
        8125,
        8360,
        8650,
        9260,
        13030,
        15890,
        13490,
        15860,
        15720,
        18930,
        19830,
    ],
    41: [
        16990,
        20395,
        9160,
        9320,
        9490,
        9670,
        9850,
        10050,
        10270,
        10540,
        11100,
        16520,
        18350,
        20110,
        23270,
        23270,
        22710,
        25310,
    ],
}


def specs(width):
    for (s, c, nu, _, rho), target in zip(TESTS, FLOORS[width], strict=True):
        if (s, c) == (0, 0) and width == 41:
            rho = 72700
        yield s, c, nu, target, rho


def reference(trial):
    name = "1065" if trial[:2] == (1, 0) else "1072"
    entry = json.loads((HERE / "cube60" / (name + ".json")).read_text())
    return Q(entry["lambda"]), 54 * Q(entry["upper"])


def read(width, raw):
    if width == 36:
        from sector_rows import read as read36

        return read36()
    if not raw:
        raise ValueError("Supply --raw DIR from window_a.py")
    path = raw / "low.gz"
    authenticate(path, width, True)
    with gzip.open(path, "rb") as f:
        n, scale = map(int, next(f).split())
        labels = []
        rows = [[] for i in range(n)]
        for i in range(n):
            k, m, s, q, *rest = next(f).split()
            m, s, q = map(int, (m, s, q))
            need(
                i == int(k) and m > 0 and 0 < q <= width and s in (0, 1, 2, 3, 6, 7),
                "label",
            )
            labels.append((m, s, q))
            previous = (-1, -1)
            for item in rest:
                j, e, v = map(int, item.split(b":"))
                need(
                    i <= j < n
                    and (e == 0 or e > width)
                    and previous < (j, e)
                    and v > 0,
                    "arc",
                )
                rows[i].append((j, e, v))
                previous = (j, e)
        need(not f.read(), "end")
    for i, edges in enumerate(rows):
        for j, q, w in edges:
            if j <= i:
                continue
            v, r = divmod(w * labels[i][0], labels[j][0])
            need(not r and labels[i][1] == labels[j][1], "balance")
            rows[j].append((i, q, v))
    levels = sorted({q for row in rows for _, q, _ in row if q})
    return scale, labels, rows, levels


def weights(width, path=None):
    with gzip.open(path or HERE / f"lift{width}.gz", "rt") as f:
        for trial, record in zip(specs(width), f, strict=True):
            fields = record.split()
            need(tuple(map(int, fields[:5])) == trial, "parameters")
            pairs = [tuple(map(int, item.split(":"))) for item in fields[5:]]
            need(all(0 <= b <= a and a > 0 for a, b in pairs), "weights")
            yield trial, pairs


def proposal(data, width, out):
    """Floating discovery only. One matrix per sector, preserving the actual low labels."""
    import numpy as np
    from scipy.sparse import csr_matrix
    from iterate import edges

    scale, labels, _, levels = data
    src, dst, q, val = edges(data)
    flux = np.array([s for m, s, h in labels])[src]

    def candidate(trial):
        s, c, nu, gap, rho = trial
        lam, B = map(float, reference(trial))
        use = included(labels, trial)
        a = float(ORIGIN) - gap / DEN
        h = np.array([labels[i][2] / 4 for i in use])
        p = h + a
        N = (h + B) / lam

        def block(flag, coeff):
            op = csr_matrix((coeff, (src[flag], dst[flag])), shape=(len(labels),) * 2)
            return op[use, :][:, use]

        low = (flux == s) & (q == 0)
        v = val[low] / scale
        if rho != DEN:
            v *= np.array(
                [
                    rho / DEN if special(i, j, labels) else 1.0
                    for i, j in zip(src[low], dst[low], strict=True)
                ]
            )
        K = block(low, v)
        high = (flux == s) & (q > 0)
        t = q[high] / 4
        d = t + a - (t + B) / lam
        need(d.min() > 0, "reference")
        G = block(high, (val[high] / scale**2) / d)
        x = np.ones(len(use))
        y = 0.6 * x
        for it in range(1800):
            tail = G @ (x - y)
            r = (K @ x + tail + 1.0e-6) / p
            z = np.minimum(r, (K @ y + tail) / N)
            z /= r.max()
            r /= r.max()
            move = max(np.max(abs(r - x)), np.max(abs(z - y)))
            x, y = r, z
            if move < 1.0e-12:
                break
        print(*trial, it + 1, flush=True)
        return [
            f"{round(float(u) * 10**12)}:{round(float(v) * 10**12)}"
            for u, v in zip(x, y, strict=True)
        ]

    with (
        out.open("xb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as f,
    ):
        for trial in specs(width):
            f.write((" ".join([*map(str, trial), *candidate(trial)]) + "\n").encode())


def certify(data, width, trial, pairs):
    scale, labels, rows, levels = data
    s, c, nu, gap, rho = trial
    need(scale == 10**9 and min(levels) > width and 0 < rho <= DEN, "scale")
    if nu >= 0:
        need(
            (s, c) == (1, 0) and nu <= 8 and 8 * rho**2 >= (8 - nu) * DEN**2,
            "signed cycle",
        )
    elif rho < DEN:
        need((s, c) == (0, 0), "shared targets")
    lam, B = reference(trial)
    delta = ORIGIN - Q(gap, DEN)

    def ref(q):
        return (Q(q, 4) + B) / lam

    def diag(q):
        return Q(q, 4) + delta - ref(q)

    need(diag(width + 2) > diag(width + 1) > 0, "infinite tail")
    schur = {e: 1 / (scale**2 * diag(e)) for e in levels}
    den = lcm(
        scale * DEN,
        delta.denominator,
        *(ref(e).denominator for e in range(width + 1)),
        *(v.denominator for v in schur.values()),
    )
    P = [int(den * (Q(q, 4) + delta)) for q in range(width + 1)]
    N = [int(den * ref(q)) for q in range(width + 1)]
    K = den // (scale * DEN)
    G = {e: int(den * v) for e, v in schur.items()}
    vals = dict(zip(included(labels, trial), pairs, strict=True))
    slack = []
    for i, (x, y) in vals.items():
        q = labels[i][2]
        margin = P[q] * x * x - N[q] * y * y
        for j, e, w in rows[i]:
            if j not in vals:
                continue
            a, b = vals[j]
            if e:
                margin -= G[e] * w * (x - y) * (a - b)
            else:
                margin -= (
                    K * w * (rho if special(i, j, labels) else DEN) * (x * a - y * b)
                )
        need(margin > 0, "row", trial, i, margin)
        slack.append((10**12 * margin) // (den * x * x))
    if (s, c) == (0, 0):
        check_blocks(data, vals, rho, DEN, B / lam)
    print(*trial, len(slack), min(slack), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("width", type=int, choices=sorted(FLOORS))
    p.add_argument("--raw", type=Path)
    p.add_argument("--design", type=Path)
    p.add_argument("--data", type=Path)
    args = p.parse_args()
    data = read(args.width, args.raw)
    if args.design:
        return proposal(data, args.width, args.design)
    print("sector cut nu floor rho #low min_slack_floor_x1e12")
    for trial, pairs in weights(args.width, args.data):
        certify(data, args.width, trial, pairs)
    print("PASS", args.width, "all compressed rows and shared targets")


if __name__ == "__main__":
    main()
