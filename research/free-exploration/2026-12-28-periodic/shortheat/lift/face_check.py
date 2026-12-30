"""Reconstruct the cycle representatives of the cubical torus and read
the forest witnesses. No calls to the optimiser or to its face generator.
"""

from itertools import product, combinations
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(b, *a):
    if not b:
        raise ArithmeticError(a)


def decode(k):
    return tuple((k >> b) & 1 for b in range(3))


def index(v):
    return sum(t << a for a, t in enumerate(v))


def shift(v, i):
    return tuple(a ^ (k == i) for k, a in enumerate(v))


def trees():
    edges = [p for p in combinations(range(6), 2) if p[0] // 2 != p[1] // 2]
    words = []
    for line in (HERE / "trees.txt").read_text().splitlines():
        w, *trees = line.split()
        labels = list(map(int, w))
        check(len(trees) == 8 and len(labels) == 12)
        counts = [0] * 12
        for f in trees:
            t = int(f, 16)
            check(0 <= t < 1 << 12)
            use = [i for i in range(12) if t >> i & 1]
            for i in use:
                counts[i] += 1
            for subset in range(1, 64):
                n = sum(all((subset >> j) & 1 for j in edges[i]) for i in use)
                check(n < subset.bit_count(), "cycle")
        check(counts == labels and all(2 <= a <= 8 for a in labels))
        words.append(labels)
    check([2] * 12 in words)
    return edges, words


def patterns():
    signs = list(combinations(range(3), 2))
    polygons = []
    cubes = Counter()
    planes = Counter()
    for pos in range(8):
        v = decode(pos)
        for i, j in signs:
            h = 3 - i - j
            z = shift(v, h)
            k = len(polygons)
            edge = [(v, i), (v, j), (shift(v, i), j), (shift(v, j), i)]
            corners = {
                v: (2 * i, 2 * j),
                shift(v, i): (2 * i + 1, 2 * j),
                shift(v, j): (2 * i, 2 * j + 1),
                shift(shift(v, i), j): (2 * i + 1, 2 * j + 1),
            }
            polygons.append((edge, corners))
            cubes[v] |= 1 << k
            cubes[z] |= 1 << k
            if not v[h]:
                planes[h] |= 1 << k
    cycles = {0}
    for v in list(cubes.values())[1:] + list(planes.values()):
        cycles |= {w ^ v for w in cycles}
    check(len(cycles) == 1024)
    columns = []
    for e in product(product((0, 1), repeat=3), range(3)):
        col = sum(1 << k for k, (edges, corners) in enumerate(polygons) if e in edges)
        for b in columns:
            col = min(col, col ^ b)
        if col:
            columns.append(col)
    check(len(columns) == 14)
    for w in cycles:
        check(all((w & col).bit_count() % 2 == 0 for col in columns))
    return cycles, polygons


def check_profiles():
    cycles, polygons = patterns()
    edges, book = trees()
    hist = Counter()
    for line in (HERE / "allocation.txt").read_text().splitlines():
        mask, v, *idx = map(int, line.split())
        check(
            mask in cycles
            and len(idx) == 4
            and 0 <= v < 8
            and all(0 <= i < len(book) for i in idx)
        )
        cycles.remove(mask)
        a = decode(v)
        seen = set()
        c = [0] * 7
        p = 0
        for u, t in zip([a] + [shift(a, i) for i in range(3)], idx, strict=True):
            values = book[t]
            sites = []
            for k, (_, faces) in enumerate(polygons):
                if u not in faces:
                    continue
                j = edges.index(faces[u])
                sites.append(j)
                if k in seen:
                    check(values[j] == 2)
                else:
                    seen.add(k)
                    if mask >> k & 1:
                        p += (0, 2, 4, 5, 6, 7, 8)[values[j] - 2]
                    else:
                        c[values[j] - 2] += 1
            check(sorted(sites) == list(range(12)))
        check(len(seen) == 24)
        hist[tuple(c) + (p,)] += 1
    check(not cycles)
    data = []
    for line in (HERE / "profiles.txt").read_text().splitlines():
        *k, n = map(int, line.split())
        data.append((tuple(k), n))
    check(data == sorted(hist.items()))
    print(
        "rank 14, cycles",
        sum(hist.values()),
        "forests",
        8 * len(book),
        "profiles",
        len(hist),
    )
    return hist


if __name__ == "__main__":
    check_profiles()
