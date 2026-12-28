"""Rebuild every neutral transition using the highest-weight routine of ../recouple/channels.py."""

import gzip
import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "recouple"))
from channels import local, weights, singlets, verify  # noqa: E402

ENDS = {3 * x + i: (x, x ^ (4 >> i)) for x in range(8) for i in range(3)}
LEGS = [[e for e, pair in ENDS.items() if x in pair] for x in range(8)]
FACES = []
for x in range(8):
    for d, k in [(0, 1), (0, 2), (1, 2)]:
        u = 3 * x + d
        v = 3 * x + k
        y, z = ENDS[u][1], ENDS[v][1]
        w, t = 3 * y + k, 3 * z + d
        verify(ENDS[w][1] == ENDS[t][1], "square")
        FACES.append(((u, w, t, v), (x, y, ENDS[w][1], z)))


def isometries():
    lengths = [2, 2, 2]
    reps = [[] for _ in range(8)]

    def decode(x):
        return (x // 4, x // 2 % 2, x % 2)

    def label(p):
        return sum(i * (x % n) for i, n, x in zip((4, 2, 1), lengths, p, strict=True))

    for x in range(8):
        r = decode(x)
        for order in permutations(range(3)):
            for sign in product((1, -1), repeat=3):
                # Translate the chosen vertex to 0 before permuting axes.
                image = []
                for e, (u, v) in ENDS.items():
                    d = e % 3
                    p = decode(u if sign[d] > 0 else v)
                    y = label([sign[i] * (p[i] - r[i]) for i in order])
                    image.append((e, 3 * y + order.index(d)))
                adapted = bytes(q for _, q in sorted(image))
                verify(sorted(adapted) == list(range(24)), "symmetry")
                reps[x].append(bytes.maketrans(bytes(range(24)), adapted))
    verify(len(set(sum(reps, []))) == 384, "group")
    return reps


MAPS = isometries()


def orbit(w):
    if not w:
        return w, 1
    degrees = [0] * 8
    for e in w:
        x, y = ENDS[e]
        degrees[x] += 1
        degrees[y] += 1
    top = max(degrees)
    images = [bytes(sorted(w.translate(t))) for x, k in enumerate(degrees) if k == top for t in MAPS[x]]
    best = min(images)
    count, r = divmod(384, images.count(best))
    verify(not r, "stabilizer")
    return best, count


def quantum(w):
    n = Counter(w)
    h = sum(a * (a + 2) for a in n.values())
    s = 0
    for e in w:
        if ENDS[e][1] < ENDS[e][0]:
            s ^= 1 << (e % 3)
    verify(s == 0, "neutrality")
    dim = prod(singlets(tuple(sorted(n[e] for e in row))) for row in LEGS)
    return s, h, dim


def blocks(w, ids, scale, selected):
    n = [w.count(e) for e in range(24)]
    links = Counter()
    for edges, corners in FACES:
        choices = [[1, -1] if n[e] else [1] for e in edges]
        for sig in product(*choices):
            m = n.copy()
            r = Q(1, 4)
            choices_here = []
            for k, (u, x) in enumerate(zip(edges, corners, strict=True)):
                v = edges[k - 1]
                other = tuple(sorted(n[e] for e in LEGS[x] if e != u and e != v))
                m[u] += sig[k]
                legs = sorted(e for e in LEGS[x] if n[e])
                if n[v] and n[u] and [n[e] for e in legs] == [1] * 4:
                    pair = {u, v}
                    other_legs = sorted(set(legs) - pair if legs[0] in pair else pair)
                    partner = (set(legs) - set(other_legs) - {legs[0]}).pop()
                    p = legs.index(partner) - 1
                    sign = sig[k] + sig[k - 1]
                    values = [weights(1, 1, sig[k], sig[k - 1], c) for c in (0, 2)]
                    verify(
                        values == {-2: [Q(1, 2), 0], 0: [0, Q(1, 2)], 2: [Q(3, 2), 1]}[sign],
                        "singular values",
                    )
                    choices_here.extend((x, p, sign))
                r *= local(n[u], n[v], sig[k], sig[k - 1], other) * Q(n[u] + 1, m[u] + 1)
                if not r:
                    break
            if not r:
                continue
            target = b"".join(bytes([e]) * q for e, q in enumerate(m) if q)
            a, b = r.numerator * scale**2, r.denominator
            out = 1 + isqrt((a - 1) // b)
            verify((out - 1) ** 2 * b < a <= out**2 * b, "rounding")
            j = ids[orbit(target)[0]]
            links[j] += out
            if choices_here:
                selected.append((j, out, len(choices_here) // 3, *choices_here))
    return links


def compare(path, limit=44, corners=None):
    counts = Counter()
    dims = Counter()
    low = []
    ids = {}
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as stream:
        nlow, n, b, scale = map(int, next(stream).split())
        for j in range(n):
            i, m, s, h, k, *w = map(int, next(stream).split())
            verify(
                i == j
                and (i < nlow) == (0 <= h <= limit)
                and len(w) == k
                and sorted(w) == w
                and (k > 0 or i == 0),
                "label",
            )
            w = bytes(w)
            key, size = orbit(w)
            verify(key not in ids and m == size, "orbits")
            ids[key] = i
            charge, energy, mul = quantum(w)
            verify((s, h) == (charge, energy) and mul > 0, "sector and multiplicity")
            if i < nlow:
                low.append(w)
                counts[s, h, k] += size
                dims[s, h, k] += mul * size
        rows = [{} for _ in low]
        for _ in range(b):
            i, j, v = map(int, next(stream).split())
            verify(0 <= i < nlow and 0 <= j < n and v > 0 and j not in rows[i], "bond")
            rows[i][j] = v
        verify(not stream.read(), "extra data")
    if limit == 44:
        with (HERE / "census.txt").open() as f:
            given = {tuple(key): (m, d) for *key, m, d in (map(int, line.split()) for line in f)}
        verify(given == {k: (v, dims[k]) for k, v in counts.items()}, "independent binary census")
    print(
        "orbits",
        nlow,
        n,
        "physical labels",
        sum(counts.values()),
        "dimension",
        sum(dims.values()),
        flush=True,
    )
    touched = set()
    expected = [[] for _ in low]
    if corners is None:
        corners = gzip.decompress((HERE / "corners.gz").read_bytes())
    for line in corners.splitlines():
        idx, *record = map(int, line.split())
        verify(0 <= idx < nlow, "origin")
        expected[idx].append(tuple(record))
    for i, w in enumerate(low):
        splits = []
        lifted = blocks(w, ids, scale, splits)
        verify(sorted(splits) == sorted(expected[i]), ("polar", i))
        verify(lifted == rows[i], ("row", i))
        touched.update(lifted)
    print(
        "polar transitions",
        sum(map(len, expected)),
        "corners",
        sum(t[2] for lst in expected for t in lst),
    )
    verify(touched.issuperset(range(nlow, n)), "extraneous high labels")
    print(
        "bonds",
        b,
        "local cases",
        local.cache_info().currsize,
        "highest weights",
        weights.cache_info().currsize,
        "charge-free census",
        sum(v for (s, h, k), v in dims.items() if s == 0),
    )


if __name__ == "__main__":
    compare(
        sys.argv[1] if len(sys.argv) > 1 else HERE / "graph.txt.gz",
        int(sys.argv[2]) if len(sys.argv) > 2 else 44,
    )
