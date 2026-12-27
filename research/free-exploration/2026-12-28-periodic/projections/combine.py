"""Assemble the high channels of U=QWP, V=QWU without forming a dense array.
P is a column map. Q removes both its range and the vacuum.
Entries with identical lists of coefficients share only the scalar evaluation.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path
import argparse
import json
from integrity import SCALE, read, SOURCE
from basis import check
from extend import larger

# All entries of L=N^{-1}K will be verified on this integer grid.
UNIT = 48
FACTOR = SCALE * UNIT**2
# Per column: channels 3e,3e+1,3e+2 with e=four times the electric energy.
# Zero is reserved for the unprojected K.
STRIDE = 256


@dataclass
class Catalog:
    labels: list
    patterns: list
    pairs: list

    def dump(self, path):
        with path.open("x") as f:
            print(json.dumps([self.labels, self.patterns, self.pairs], separators=(",", ":")), file=f)

    @classmethod
    def load(cls, path):
        return cls(*json.loads(path.read_text()))


def low(rows, path):
    L = [{} for _ in rows]
    for i, j, a, b, e, x in read(path):
        if a or b != 1:
            continue
        k, q = divmod(x * UNIT, SCALE * rows[i][3])
        check(q == 0, "inexact L")
        L[i][j] = k
    return L


def assemble(rows, L, path):
    # out stores only the upper triangle. A contribution X+X^t is
    # accumulated by folding each entry, doubling it only on the diagonal.
    out = [defaultdict(int) for _ in rows]

    def fold(i, j, t, x):
        if i > j:
            i, j = j, i
        out[i][STRIDE * j + t] += x if i != j else 2 * x

    def bilinear(i, j, t, x):
        # Directed B_{ij}, counting both orientations separately.
        for u, c in L[j].items():
            fold(i, u, t + 1, -x * c * UNIT)
            for v, d in L[i].items():
                if v <= u:
                    out[v][STRIDE * u + t + 2] += x * c * d

    for i, j, a, b, e, x in read(path):
        if not a:
            if b == 1 and i <= j:
                out[i][STRIDE * j] += x * UNIT**2
            continue
        if e <= 20:
            continue
        t = 3 * e
        check(t + 2 < STRIDE, "channel")
        if a == b == 1:
            out[i][STRIDE * j + t] += x * UNIT**2
            bilinear(i, j, t, x)
            if i != j:
                bilinear(j, i, t, x)
        elif a == 1 and b == 2:
            fold(i, j, t + 1, x * UNIT**2)
            for v, d in L[i].items():
                fold(v, j, t + 2, -x * d * UNIT)
        else:
            check(a == b == 2, "pair")
            out[i][STRIDE * j + t + 2] += x * UNIT**2
    return out


def compress(rows, out):
    codes = {}
    pairs = []
    stats = Counter()
    for i, d in enumerate(out):
        for j, items in groupby(sorted(d), key=lambda t: t // STRIDE):
            v = tuple((t % STRIDE, d[t]) for t in items if d[t])
            if not v:
                continue
            check(i <= j and rows[i][0] == rows[j][0], "block")
            pairs.append([i, j, codes.setdefault(v, len(codes))])
            stats[rows[i][0]] += 1
        d.clear()
    print("upper pairs", len(pairs), "distinct lists", len(codes), "denominator", FACTOR)
    print("by sector", sorted(stats.items()))
    return Catalog([(s, h, n) for s, h, m, n, t in rows], list(codes), pairs)


def make(path=SOURCE):
    _, rows = larger(20)
    L = low(rows, path)
    print("K nonzero", sum(map(len, L)), "largest row", max(map(len, L)))
    return compress(rows, assemble(rows, L, path))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    ap.add_argument("--input", type=Path, default=SOURCE)
    args = ap.parse_args()
    make(args.input).dump(args.output)
