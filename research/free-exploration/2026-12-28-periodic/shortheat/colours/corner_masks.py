"""Read the certificates without running the DP. Check all 2^20 closed sets."""

from collections import Counter
import gzip
from itertools import product
from pathlib import Path
import sys

C = Path(__file__).resolve().parent
Z = C.parent
sys.path.insert(0, str(Z))
from forests import CORNER, V, DIMS, forest, face, vertices, step, need
from ring_exact import dual
from axial import main as axial

# k is the multiplicity out of 8. Units for beta and alpha are 1/36 and 1/4.
EV = (0, 8, 12, 14, 16, 17, 18)
OD = (0, 2, 4, 5, 6, 7, 8)


def identifier(v, i, j):
    return 3 * v + 3 - i - j


def material():
    # Reconstruct all 54 boundary words with independently labelled parallel edges.
    edges = []
    nodes = []
    for v, d in product(range(18), range(3)):
        i, j = sorted({0, 1, 2} - {d})
        f = (v, i, j)
        need(identifier(*f) == len(nodes), "face numbering")
        sides = [(v, i), (v, j), (step(v, 2 * i), j), (step(v, 2 * j), i)]
        need(len(set(sides)) == 4, "four different links")
        edges.append(frozenset(3 * w + a for w, a in sides))
        nodes.append(set(vertices(f)))
    need(len(set(edges)) == 54 and all(len(n) == 4 for n in nodes), "box")
    pivots = {}
    for row in edges:
        val = sum(1 << p for p in row)
        while val.bit_length() in pivots:
            val ^= pivots[val.bit_length()]
        if val:
            pivots[val.bit_length()] = val
    need(len(pivots) == 34, "rank")

    def images():
        for r, b, flip in product(
            ((0, 1, 2), (0, 2, 1)), V, product((-1, 1), repeat=3)
        ):
            links = []
            for v, a in product(V, range(3)):
                x = [(b[h] + flip[h] * v[r[h]]) % DIMS[h] for h in range(3)]
                h = r.index(a)
                if flip[h] < 0:
                    x[h] = (x[h] - 1) % DIMS[h]
                links.append(3 * V.index(tuple(x)) + h)
            need(len(set(links)) == 54, "permutation")
            yield [
                1 << edges.index(frozenset(links[a] for a in face)) for face in edges
            ]

    maps = list(images())
    need(len(maps) == 288, "affine maps")
    return nodes, [sum(1 << p for p in e) for e in edges], maps


def treebook():
    d = {}
    for line in (C / "trees.txt").read_text().splitlines():
        code, *bits = line.split()
        masks = [int(y, 16) for y in bits]
        need(
            len(masks) == 8 and all(0 <= h < 4096 and forest(h) for h in masks), "cycle"
        )
        x = tuple(sum(h >> i & 1 for h in masks) for i in range(12))
        need(
            len(x) == len(code)
            and all(2 <= v <= 8 for v in x)
            and "".join(map(str, x)) == code
            and code not in d,
            "coverage",
        )
        d[code] = x
    return d


def histogram():
    trees = treebook()
    nodes, edge, maps = material()
    corner = [[identifier(*face(v, *ij)) for ij in CORNER] for v in range(18)]
    for v in range(18):
        need(
            sorted(corner[v]) == [i for i, z in enumerate(nodes) if v in z],
            "local graph",
        )
    used = set()
    table = Counter()
    sizes = Counter()
    count = 0
    with gzip.open(C / "masks.gz", "rt") as inp:
        for line in inp:
            s, k, *words = line.split()
            s, k = int(s), int(k)
            need(0 <= s < 1 << 54 and len(words) == 36, "record")
            bits = [i for i in range(54) if s >> i & 1]
            b = 0
            for j in bits:
                b ^= edge[j]
            need(b == 0, "boundary")
            same = {sum(m[i] for i in bits) for m in maps}
            need(len(same) == k and used.isdisjoint(same), "coverage")
            used.update(same)
            sizes[len(bits)] += k
            order = list(map(int, words[::2]))
            need(sorted(order) == list(range(18)), "order")
            done = set()
            even = [0] * 7
            odd = 0
            planes = [0, 0]
            for v, w in zip(order, words[1::2], strict=True):
                for f, x in zip(corner[v], trees[w], strict=True):
                    if f in done:
                        need(x == 2, "outer power")
                    elif s >> f & 1:
                        odd += OD[x - 2]
                    else:
                        even[x - 2] += 1
                        planes[int(f % 3 == 0)] += EV[x - 2]
                    done.add(f)
            need(len(done) == 54 and sum(even) + len(bits) == 54, "active corners")
            if not s:
                need(planes == [480, 246], "empty orientation sums")
            table[tuple(even), odd] += k
            count += 1
    need(len(used) == 2**20 and sizes == dual(), "all surfaces")
    print(
        "forests",
        len(trees),
        "profiles",
        len(table),
        "orbits",
        count,
        "closed",
        len(used),
    )
    return table


def dump(t):
    return "".join(
        " ".join(map(str, (*row, a, n))) + "\n" for (row, a), n in sorted(t.items())
    )


if __name__ == "__main__":
    axial()
    h = histogram()
    if sys.argv[1:] == ["--emit"]:
        with (C / "profile.txt").open("x") as file:
            file.write(dump(h))
    else:
        need(dump(h) == (C / "profile.txt").read_text(), "profiles")
    print("PASS incidence and first corners")
