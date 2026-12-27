"""Odd vacuum coefficients on the three-period cubic lattice through order 15."""

from collections import defaultdict, Counter
from pathlib import Path
import argparse
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "periods"))
from wind import Torus, guard, canonical  # noqa: E402


def generate(folder, high=15):
    g = Torus(3)
    pending = defaultdict(dict)
    count = Counter()
    for surface in g.cycles(high):
        n = len(surface)
        if not n % 2:
            continue
        rep, s = g.code(surface)
        count[n] += 1
        pending[n][rep] = s
    for n, c in sorted(count.items()):
        guard(sum(1296 // k for k in pending[n].values()) == c, "odd orbit")
        print("odd", n, c, "orbits", len(pending[n]), flush=True)
    with (
        (folder / "reps").open("x") as repfile,
        (folder / "feed.in").open("x") as feed,
        (folder / "weights.csv").open("x") as weights,
    ):
        print("id,n,multiplicity", file=weights)
        num = 0
        for n in range(1, high + 1, 2):
            grouped = Counter()
            reps = 0
            for shape, s in sorted(pending[n].items()):
                components, wrap = g.winding_components(shape)
                guard(wrap and 1296 % s == 0, "winding")
                if components == 1:
                    print(n, s, *shape, file=repfile)
                    w = g.word(shape)
                    guard(
                        all(not v % 2 for v in Counter(abs(x) for f in w for x in f).values()),
                        "boundary",
                    )
                    grouped[canonical(w)] += 1296 // s
                    reps += 1
                if n + 2 <= high:
                    for p in set().union(*(g.touch[q] for q in shape)):
                        y, d = g.code(shape + (p, p))
                        pending[n + 2][y] = d
            if not grouped:
                continue
            for w, total in sorted(grouped.items()):
                print(num, 0, n, *(e for f in w for e in f), file=feed)
                print(num, n, total, sep=",", file=weights)
                num += 1
            print(
                "connected", n, reps, "words", len(grouped), "total", sum(grouped.values()), flush=True
            )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    args = ap.parse_args()
    args.folder.mkdir(exist_ok=True, parents=True)
    generate(args.folder)
