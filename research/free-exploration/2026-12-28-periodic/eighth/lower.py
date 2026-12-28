"""Generate cubic degrees through 15, including a map to identical A words."""

import argparse
from collections import defaultdict
from pathlib import Path
from cubic import audit, encode, require


def index(path):
    table = {}
    with path.open("rb") as f:
        for i, row in enumerate(f):
            lab, k, n, word = row.split(b" ", 3)
            require(int(lab) == i and k == b"0" and len(word.split()) == 4 * int(n), "word")
            require(word not in table, "duplicate")
            table[word] = i
    return table


def generate(cube, a14, a15, out):
    out.mkdir()
    a = [index(a14), index(a15)]
    low = defaultdict(list)
    with (cube / "all").open("rb") as source:
        for line in source:
            n = int(line.split(None, 1)[0])
            if n <= 13:
                low[n].append(line)
    require(low and min(low) == 2 and max(low) == 13, "missing degrees")
    extra = seen = 0
    with (
        (out / "match.csv").open("x") as match,
        (out / "extra.in").open("xb") as tail,
        (out / "feed.in").open("xb") as feed,
        (out / "weights.csv").open("x") as weights,
    ):
        print("id,n,multiplicity", file=weights)
        for n in sorted(low) + [14, 15]:
            if n <= 13:
                d = out / str(n)
                d.mkdir()
                (d / "reps").write_bytes(b"".join(low[n]))
                encode(cube / "encode", d, n, 3)
                audit(cube / "witness", d)
            else:
                d = cube / str(n)
            b = index(d / "feed.in")
            short = a[int(n == 15)]
            shared = 0
            with (d / "weights.csv").open() as f:
                require(f.readline().strip() == "id,n,multiplicity", "labels")
                for (word, i), row in zip(b.items(), f, strict=True):
                    j, k, m = map(int, row.split(","))
                    require(i == j and k == n and m > 0, "index")
                    print(seen, n, m, sep=",", file=weights)
                    key = f" 0 {n} ".encode() + word
                    feed.write(str(seen).encode() + key)
                    seen += 1
                    if word in short:
                        print("A15" if n == 15 else "A", short[word], file=match)
                        shared += 1
                    else:
                        print("B", extra, file=match)
                        tail.write(str(extra).encode() + key)
                        extra += 1
            print(n, len(b), shared, len(b) - shared)
    print("total", seen, seen - extra, extra)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("cube", "a14", "a15", "out"):
        p.add_argument(name, type=Path)
    generate(**vars(p.parse_args()))
