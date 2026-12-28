"""Group the cubic (2x2x2) face multisets into signed trace words with integer multiplicities."""

from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import sys

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parents[1] / "2026-12-26-boundary" / "bulk"))
from orbits import canonical  # noqa: E402


def require(test, detail):
    if not test:
        raise ValueError(detail)


def squares():
    periods = (2, 2, 2)
    sites = list(product(*(range(s) for s in periods)))
    num = {(x, i): 3 * j + i + 1 for j, x in enumerate(sites) for i in range(3)}

    def step(x, i):
        return tuple((t + (d == i)) % length for d, (t, length) in enumerate(zip(x, periods)))

    words = []
    for x in sites:
        for normal in range(3):
            a, b = [i for i in range(3) if i != normal]
            words.append((num[x, a], num[step(x, a), b], -num[step(x, b), a], -num[x, b]))
    require(len(words) == len(set(words)) == 24, "faces")
    require(all(len(set(map(abs, w))) == 4 for w in words), "square edges")
    return words


def reduce(folder, maximum=14):
    words = squares()
    counts = Counter()
    rows = 0
    top = 0
    nwords = 0
    # The raw words have no reference to the computed pressures.
    with (folder / "feed.in").open("x") as out, (folder / "weights.csv").open("x") as table:
        print("id,n,multiplicity", file=table)

        def output(n):
            nonlocal nwords
            if not counts:
                return
            for w, total in sorted(counts.items()):
                print(nwords, 0, n, *(z for p in w for z in p), file=out)
                print(nwords, n, total, sep=",", file=table)
                nwords += 1
            out.flush()
            table.flush()
            print(
                "degree",
                n,
                "signed groups",
                len(counts),
                "embeddings",
                sum(counts.values()),
                flush=True,
            )
            counts.clear()

        with (folder / "reps").open() as src:
            for line in src:
                n, s, *indices = map(int, line.split())
                if n > maximum:
                    break
                require(n >= top and len(indices) == n and 384 % s == 0, (n, s))
                if n != top:
                    output(top)
                    top = n
                w = tuple(words[f] for f in indices)
                require(
                    all(k % 2 == 0 for k in Counter(abs(v) for p in w for v in p).values()), "parity"
                )
                counts[canonical(w)] += 384 // s
                rows += 1
            output(top)
    print("connected orbits", rows, "signed groups", nwords)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("work", type=Path)
    ap.add_argument("--cut", type=int, default=14)
    arg = ap.parse_args()
    reduce(arg.work, arg.cut)
