"""Eliminate the high labels by energy, before choosing any gap or slope."""

from collections import Counter, defaultdict
from pathlib import Path
from hashlib import sha256
import gzip
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "recouple"
CUT = 36


def need(ok, *args):
    if not ok:
        raise ArithmeticError(args)


def graph(file):
    with Path(file).open() as f:
        n, N, size, scale = map(int, next(f).split())
        need(n > 0 and N > n and size > 0 and scale > 0, "header")
        mult = []
        charge = bytearray()
        level = bytearray()
        for j in range(N):
            i, m, s, q, *_ = map(int, next(f).split(maxsplit=4)[:4])
            need(i == j and (0 < q <= CUT) == (i < n) and m > 0 and q > 0, "vertex", j)
            mult.append(m)
            charge.append(s)
            level.append(q)
        # Zero in the third index means the direct low-low block.
        rows = [defaultdict(int) for _ in range(n)]
        high = [[] for _ in range(N - n)]
        prev = (-1, -1)
        for _ in range(size):
            i, j, w = map(int, next(f).split())
            need(
                prev < (i, j) and 0 <= i < n and 0 <= j < N and w > 0 and charge[i] == charge[j],
                "edge",
                i,
                j,
            )
            prev = i, j
            if j < n:
                rows[i][j, 0] = w
            else:
                high[j - n].append((i, w))
        need(not f.read(), "trailing")
    print("raw", n, N, size, scale, flush=True)
    print("high valences", sorted(Counter(map(len, high)).items()), flush=True)
    for a, links in enumerate(high, n):
        need(links, "unattached", a)
        for j, y in links:
            z, rem = divmod(y * mult[j], mult[a])
            need(not rem, "balance", a, j)
            for i, x in links:
                rows[i][j, level[a]] += x * z
    for i, line in enumerate(rows):
        for (j, q), w in line.items():
            need(w > 0 and w * mult[i] == rows[j].get((i, q), 0) * mult[j], "reverse", i, j, q)
    print(
        "nonzeros",
        sum(map(len, rows)),
        "by level",
        sorted(Counter(q for line in rows for _, q in line).items()),
        flush=True,
    )
    return scale, list(zip(mult[:n], charge[:n], level[:n], strict=True)), rows


def dump(data, file):
    scale, labels, rows = data
    # The lower half follows by detailed balance including the orbit multiplicities.
    h = sha256()
    with (
        Path(file).open("xb") as raw,
        gzip.GzipFile(filename="", mode="wb", compresslevel=6, fileobj=raw, mtime=0) as out,
    ):

        def put(s):
            row = (s + "\n").encode("ascii")
            out.write(row)
            h.update(row)

        put(f"{len(labels)} {scale}")
        for i, ((m, s, e), line) in enumerate(zip(labels, rows, strict=True)):
            put(
                f"{i} {m} {s} {e} "
                + " ".join(f"{j}:{q}:{w}" for (j, q), w in sorted(line.items()) if j >= i)
            )
    print("uncompressed sha256", h.hexdigest())


if __name__ == "__main__":
    dump(graph(sys.argv[1]), sys.argv[2])
