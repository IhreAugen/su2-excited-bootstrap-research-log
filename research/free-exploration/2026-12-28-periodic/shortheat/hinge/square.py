"""The 24 single-plaquette inputs of C and all their two-plaquette targets."""

from collections import Counter, defaultdict
from itertools import permutations, combinations, product, islice
from math import isqrt
from functools import cache
from pathlib import Path
import sys

Z = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(Z / "smallbox"), str(Z / "vertex")]
from flux_buckets import require

S = 10**9


def axis(k):
    return 4 >> k


faces = [
    frozenset([3 * x + i, 3 * x + j, 3 * (x ^ axis(i)) + j, 3 * (x ^ axis(j)) + i])
    for x in range(8)
    for i, j in combinations(range(3), 2)
]


def edge(x, p, t, w):
    v, a = divmod(x, 3)
    z = sum(axis(p[i]) for i in range(3) if axis(i) & v)
    return 3 * (z ^ t ^ (axis(p[a]) & w)) + p[a]


actions = [
    tuple(edge(x, p, t, w) for x in range(24))
    for p in permutations(range(3))
    for t, w in product(range(8), repeat=2)
]
require(len(set(actions)) == 384 and len(set(faces)) == 24)


@cache
def canon(key):
    return min(tuple(sorted(a[x] for x in key)) for a in actions)


def weight(d, j):
    # Squared magnitude is 3^j/(4*4^d).
    a = S * S * 3**j
    b = 4 ** (1 + d)
    k = isqrt(a // b)
    return k + (k * k * b < a)


def wave(raw):
    ids = {}
    sizes = {}
    with (raw / "graph.txt").open("rb") as f:
        n, N, E, unit = map(int, next(f).split())
        require(unit == S and n < N)
        for line in islice(f, n):
            r, d, s, q, v = line.split(maxsplit=4)
            if s != b"0" or int(q) > 32:
                continue
            _, *word = map(int, v.split())
            ids[tuple(word)] = int(r)
            sizes[int(r)] = int(d)
    source = ids[canon(tuple(faces[0]))]
    require(sizes[source] == 24 and all(ids[canon(tuple(f))] == source for f in faces))
    output = defaultdict(list)
    mult = Counter()
    for i, j in combinations(range(24), 2):
        a, b = faces[i], faces[j]
        d = len(a & b)
        require(d <= 2)
        for t in range(d + 1):
            for shared in combinations(a & b, t):
                word = tuple(sorted(tuple(a ^ b) + 2 * shared))
                y = ids[canon(word)]
                require(y != source)
                w = weight(d, t)
                output[i, j].append((y, w))
                mult[y] += 2 * w
    incoming = {i: z // 24 for i, z in mult.items()}
    reverse = {i: z // sizes[i] for i, z in mult.items()}
    require(
        all(24 * incoming[i] == sizes[i] * reverse[i] == z for i, z in mult.items())
    )
    return source, output, incoming, reverse


def adjacency(source, edges, x, y):
    W = [[0] * 24 for _ in range(24)]
    for (i, j), items in edges.items():
        w = sum(t * (x[k] * x[source] - y[k] * y[source]) for k, t in items)
        require(w >= 0)
        W[i][j] = W[j][i] = w
    require(len(set(map(sum, W))) == 1)
    return W


def prepare(raw, base, work, permille=724):
    from shutil import copyfile

    p, edges, inc, rev = wave(raw)
    work.mkdir()
    for name in ("meta.bin", "size"):
        copyfile(base / name, work / name)
    remaining = {(p, y): v for y, v in inc.items()} | {
        (y, p): v for y, v in rev.items()
    }
    with (base / "b0").open("rb") as f, (work / "b0").open("xb") as g:
        for row in f:
            i, j, w = map(int, row.split())
            if (i, j) in remaining:
                require(remaining.pop((i, j)) == w)
                v = (w * permille + 999) // 1000
                row = f"{i} {j} {v}\n".encode()
            g.write(row)
    require(not remaining)
    skipped = 0
    with (base / "p0").open("rb") as f, (work / "p0").open("xb") as g:
        for row in f:
            a, b, c, t = row.split(maxsplit=3)
            i, j, w = int(a), int(b), int(c)
            if j == p or i == p:
                require(j == p and i in rev)
                skipped += 1
                row = (
                    a + b" " + b + b" " + str(w * permille // 1000).encode() + b" " + t
                )
            g.write(row)
    print(
        "faces, geometric pairs, grouped targets, rescaled polar rows",
        24,
        len(edges),
        len(rev),
        skipped,
        flush=True,
    )


def search(raw, base, work, permille):
    from seek import run
    import numpy as np
    from weights import selected

    prepare(raw, base, work, permille)
    run(work, 0, [0], 208)
    p, edges, inc, rev = wave(raw)
    ids = selected(work, 0, 0)[-1]
    with np.load(work / "s0q0.npz") as d:
        x = {i: round(float(z) * 10**21) for i, z in zip(ids, d["x"], strict=True)}
        y = {i: round(float(z) * 10**21) for i, z in zip(ids, d["y"], strict=True)}
    w = np.array(adjacency(p, edges, x, y), float)
    r = np.linalg.eigvalsh(w)[-2] / w[0].sum()
    print("diagnostic threshold, proposed permille", ((1 + r) * 0.5) ** 0.5, permille)


if __name__ == "__main__":
    search(*(Path(x) for x in sys.argv[1:4]), int(sys.argv[4]))
