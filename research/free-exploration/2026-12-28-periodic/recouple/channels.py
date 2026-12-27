"""A separate reconstruction of every bond in the compressed graph.

Use highest-weight polynomials with rational coefficients for CG contraction.
The orbit identifier uses a vertex of largest incidence, independent of the
edge anchor of edges.cpp.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, isqrt, prod
from pathlib import Path
import gzip
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "projections"))
from free import graph, singlets, verify  # noqa: E402

ADJ = graph()
ENDS = {e - 1: (x, y) for x, row in ADJ.items() for y, e in row if e > 0}
LEGS = [tuple(abs(e) - 1 for _, e in ADJ[x]) for x in range(18)]
FACES = []
for x in range(18):
    for d, k in [(0, 1), (0, 2), (1, 2)]:
        u = 3 * x + d
        v = 3 * x + k
        y, z = ENDS[u][1], ENDS[v][1]
        w, t = 3 * y + k, 3 * z + d
        verify(ENDS[w][1] == ENDS[t][1], "square")
        FACES.append(((u, w, t, v), (x, y, ENDS[w][1], z)))


@cache
def weights(a, b, s, t, c):
    """Squared norm ratio on total spin c/2, plus a direct Pauli check."""
    k = (a + b - c) // 2
    H = {(i, k - i): (-1) ** i * comb(k, i) for i in range(k + 1)}

    def move(d, i, h, v):
        # v=0,1 inserts x or y. The common denominator for h=-1
        # is put back after taking the squared norm.
        if h == 1:
            return i + v, 1
        if v == 0:
            return i - 1, -i
        return i, d - i

    def norm(P, m, n):
        return sum(Q(x * x, comb(m, i) * comb(n, j)) for (i, j), x in P.items() if x)

    J = Counter()
    for (i, j), w in H.items():
        for v in [0, 1]:
            x, p = move(a, i, s, v)
            y, q = move(b, j, t, 1 - v)
            J[x, y] += (-1) ** v * w * p * q
    ratio = norm(J, a + s, b + t) / norm(H, a, b)
    if s < 0:
        ratio /= a * (a + 1)
    if t < 0:
        ratio /= b * (b + 1)

    def cas(n):
        return n * (n + 2)

    pauli = Q(2 * (a + 1 + s) * (b + 1 + t) - s * t * (cas(c) - cas(a) - cas(b)), 4 * (a + 1) * (b + 1))
    verify(ratio == pauli, (a, b, s, t, c, ratio, pauli))
    return ratio


@cache
def combine(m, n):
    return frozenset(range(abs(m - n), m + n + 1, 2))


@cache
def local(a, b, s, t, rest):
    other = {0}
    for r in rest:
        other = {v for u in other for v in combine(u, r)}
    choices = combine(a, b) & combine(a + s, b + t) & other
    return max((weights(a, b, s, t, c) for c in choices), default=Q())


def isometries():
    lengths = [2, 3, 3]
    reps = [[] for _ in range(18)]

    def decode(x):
        return (x // 9, x // 3 % 3, x % 3)

    def label(p):
        return sum(i * (x % n) for i, n, x in zip((9, 3, 1), lengths, p, strict=True))

    for x in range(18):
        r = decode(x)
        for order in [(0, 1, 2), (0, 2, 1)]:
            for sign in product((1, -1), repeat=3):
                # Translate the chosen vertex to 0 before permuting axes.
                image = []
                for e, (u, v) in ENDS.items():
                    d = e % 3
                    p = decode(u if sign[d] > 0 else v)
                    y = label([sign[i] * (p[i] - r[i]) for i in order])
                    image.append((e, 3 * y + order.index(d)))
                adapted = bytes(q for _, q in sorted(image))
                verify(sorted(adapted) == list(range(54)), "symmetry")
                reps[x].append(bytes.maketrans(bytes(range(54)), adapted))
    verify(len(set(sum(reps, []))) == 288, "group")
    return reps


MAPS = isometries()


def orbit(w):
    degrees = [0] * 18
    for e in w:
        x, y = ENDS[e]
        degrees[x] += 1
        degrees[y] += 1
    top = max(degrees)
    images = [bytes(sorted(w.translate(t))) for x, k in enumerate(degrees) if k == top for t in MAPS[x]]
    best = min(images)
    count, r = divmod(288, images.count(best))
    verify(not r, "stabilizer")
    return best, count


def quantum(w):
    n = Counter(w)
    h = sum(a * (a + 2) for a in n.values())
    s = 0
    for e in w:
        if ENDS[e][1] < ENDS[e][0]:
            s ^= 1 << (e % 3)
    if s in [4, 5]:
        s -= 2
    dim = prod(singlets(tuple(sorted(n[e] for e in row))) for row in LEGS)
    return s, h, dim


def blocks(w, ids, scale):
    n = [w.count(e) for e in range(54)]
    links = Counter()
    for edges, corners in FACES:
        choices = [[1, -1] if n[e] else [1] for e in edges]
        for sig in product(*choices):
            m = n.copy()
            r = Q(1, 4)
            for k, (u, x) in enumerate(zip(edges, corners, strict=True)):
                v = edges[k - 1]
                other = tuple(sorted(n[e] for e in LEGS[x] if e != u and e != v))
                m[u] += sig[k]
                r *= local(n[u], n[v], sig[k], sig[k - 1], other) * Q(n[u] + 1, m[u] + 1)
                if not r:
                    break
            if not r or not any(m):
                continue
            target = b"".join(bytes([e]) * q for e, q in enumerate(m) if q)
            a, b = r.numerator * scale**2, r.denominator
            out = 1 + isqrt((a - 1) // b)
            verify((out - 1) ** 2 * b < a <= out**2 * b, "rounding")
            links[ids[orbit(target)[0]]] += out
    return links


def compare(path, limit=32):
    counts = Counter()
    dims = Counter()
    low = []
    ids = {}
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as stream:
        nlow, n, b, scale = map(int, next(stream).split())
        for j in range(n):
            i, m, s, h, k, *w = map(int, next(stream).split())
            verify(
                i == j and (i < nlow) == (0 < h <= limit) and len(w) == k and sorted(w) == w and k > 0,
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
    if limit == 32:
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
    for i, w in enumerate(low):
        lifted = blocks(w, ids, scale)
        verify(lifted == rows[i], ("row", i))
        touched.update(lifted)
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
        int(sys.argv[2]) if len(sys.argv) > 2 else 32,
    )
