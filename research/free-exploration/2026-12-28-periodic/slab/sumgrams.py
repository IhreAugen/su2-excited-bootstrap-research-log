"""Aggregate the connected log overlaps on the 2 x 3 x 3 torus."""

from collections import defaultdict
from fractions import Fraction as Q
import csv
import argparse
import gzip
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "overlap"))
from assemble import matrices, power, check_gram  # noqa: E402
from inputs import guard  # noqa: E402


def series(weights, raw, cut):
    p = [Q() for _ in range(cut + 1)]
    logn = defaultdict(Q)
    count = defaultdict(int)
    for idx, (row, line) in enumerate(zip(csv.DictReader(weights), raw, strict=True)):
        i, x, *a = line.split()
        n = int(row["n"])
        m = int(row["multiplicity"])
        guard(int(row["id"]) == idx == int(i) and 2 <= n <= cut and m > 0, ("input", i))
        guard(len(a) == n // 2 and Q(x) == 3 * Q(a[0]), ("first-order wave", i))
        p[n] += m * Q(x)
        count[n] += 1
        for j, c in enumerate(a, 1):
            logn[j, n - j] += m * Q(c)
            if 2 * j != n:
                logn[n - j, j] += m * Q(c)
    guard(count[cut] > 0, "order")
    N = power(logn, cut)
    h, w = matrices(p, N, cut // 2)
    check_gram(N, h, "2x3x3", cut // 2)
    return p, N, h, w


def small():
    with (BASE / "weights.csv").open() as f, gzip.open(BASE / "eleven.txt.gz", "rt") as g:
        return series(f, g, 11)


def cube():
    """L=3 at degree 13, with no input from the four-period lattice."""
    p = [None] * 14
    N = {}
    with (BASE.parent / "overlap" / "gram.csv").open() as f:
        for row in csv.DictReader(f):
            if int(row["L"]) != 3:
                continue
            i, j = int(row["left"]), int(row["right"])
            x = Q(row["total_pressure_at_sum"])
            guard(p[i + j] in (None, x), "cube pressure")
            p[i + j] = x
            N[i, j] = N[j, i] = Q(row["overlap"])
    guard(all(x is not None for x in p), "order 13")
    h, w = matrices(p, N, 6)
    return p, N, h, w


def display(values):
    p, N, h, w = values
    print("order,total_negative_energy")
    for j, c in enumerate(p):
        print(j, c, sep=",")
    print("i,j,overlap,electric,magnetic")
    for i, j in sorted(h):
        if i <= j:
            print(i, j, N[i, j], h[i, j], w.get((i, j), "-"), sep=",")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", type=Path)
    ap.add_argument("--cut", type=int, default=11)
    opt = ap.parse_args()
    if opt.work is None:
        display(small())
    else:
        with (opt.work / "weights.csv").open() as f, (opt.work / "resolvent.out").open() as g:
            display(series(f, g, opt.cut))
