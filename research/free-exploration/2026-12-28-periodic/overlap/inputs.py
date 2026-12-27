"""Use the archived bulk and winding geometries to weight any additive connected scalar."""

from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict, Counter
import csv
import gzip
import argparse

BASE = Path(__file__).resolve().parent
BULK = BASE.parents[1] / "2026-12-26-boundary" / "bulk"
PERIODS = BASE.parent / "periods"
LENGTHS = (3, 4)


def guard(ok, name):
    if not ok:
        raise ValueError(name)


def identity(row):
    return row["family"], int(row["n"]), int(row["group"])


def weights(cut):
    # No energy or overlap coefficient is used here.
    result = defaultdict(Counter)
    factors = Counter()
    with (BULK / "shapes.csv").open() as f:
        for r in csv.DictReader(f):
            factors[identity(r)] += Q(r["weight"])
    with (BULK / "words.csv").open() as f:
        for r in csv.DictReader(f):
            key = identity(r)
            if key[1] > cut:
                continue
            w = tuple(int(x) for word in r["signed_words"].split() for x in word.split("."))
            guard(factors[key] > 0, "shape")
            for lgt in LENGTHS:
                result[w][lgt] += factors[key]
    if cut >= 14:
        with (BULK / "fourteen" / "words.csv").open() as f:
            for r in csv.DictReader(f):
                w = tuple(int(x) for word in r["signed_words"].split() for x in word.split("."))
                for lgt in LENGTHS:
                    result[w][lgt] += Q(r["weight"])
    changes = defaultdict(Counter)
    with gzip.open(PERIODS / "weights.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            lgt = int(r["L"])
            if lgt in LENGTHS and int(r["n"]) <= cut:
                changes[int(r["id"])][lgt] += Q(r["weight"])
    with gzip.open(PERIODS / "pressure.in.gz", "rt") as f:
        for r in f:
            i, line, n, *w = map(int, r.split())
            guard(line == 0 and n * 4 == len(w), i)
            if i in changes:
                result[tuple(w)].update(changes.pop(i))
    guard(not changes, "unweighted input")
    return sorted(
        ((w, row) for w, row in result.items() if any(row.values())), key=lambda v: (len(v[0]), v[0])
    )


def generate(path, cut):
    path.mkdir(parents=True, exist_ok=True)
    rows = weights(cut)
    hist = Counter()
    with (path / "feed.in").open("x") as g, (path / "weights.csv").open("x") as out:
        print("id,n,L3,L4", file=out)
        for i, (w, c) in enumerate(rows):
            n = len(w) // 4
            guard(2 <= n <= cut and n * 4 == len(w), i)
            guard(all(m % 2 == 0 for m in Counter(map(abs, w)).values()), i)
            print(i, 0, n, *w, file=g)
            print(i, n, c[3], c[4], file=out, sep=",")
            hist[n] += 1
    print("orders", sorted(hist.items()), "words", sum(hist.values()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument("--cut", type=int, choices=(8, 10, 12, 13, 14), default=13)
    a = p.parse_args()
    generate(a.path, a.cut)
