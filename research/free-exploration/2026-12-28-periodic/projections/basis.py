"""Complete free physical space through h=4 on the short rectangular torus.
Numbers on links are signed, one-based. Represent a vector by a sum
of integral multiples of products of unnormalised fundamental traces.
"""

from collections import Counter, defaultdict
from itertools import product, combinations
from pathlib import Path
import argparse

DIMS = (2, 3, 3)


def check(ok, what):
    if not ok:
        raise ArithmeticError(what)


def links():
    sites = list(product(*(range(d) for d in DIMS)))
    edge = {(x, j): 3 * i + j + 1 for i, x in enumerate(sites) for j in range(3)}
    adj = defaultdict(list)
    cut = defaultdict(int)
    faces = []

    def advance(x, j):
        return tuple((t + (d == j)) % DIMS[d] for d, t in enumerate(x))

    for x in sites:
        for j in range(3):
            a = edge[x, j]
            y = advance(x, j)
            adj[x].append((y, a))
            adj[y].append((x, -a))
            if not y[j]:
                cut[a] = 1 << j
        for j, k in combinations(range(3), 2):
            faces.append((edge[x, j], edge[advance(x, j), k], -edge[advance(x, k), j], -edge[x, k]))
    return adj, cut, faces


def label(cycle):
    v = 0
    for e in cycle:
        v ^= 1 << (abs(e) - 1)
    return v


def simple_cycles(adj):
    """Simple cycles, including each pair of parallel links, in either orientation."""
    count = Counter()
    rings = {}

    def visit(start, x, seen, word, mask):
        for y, j in adj[x]:
            b = 1 << (abs(j) - 1)
            if mask & b:
                continue
            if y == start:
                count[mask | b] += 1
                rings.setdefault(mask | b, (word + (j,), tuple(seen)))
            elif y not in seen and len(word) < 4:
                visit(start, y, seen + (y,), word + (j,), mask | b)

    for x in adj:
        visit(x, x, (x,), (), 0)
    check(all(count[m] == 2 * m.bit_count() for m in rings), "simple cycle")
    return [rings[m] for m in sorted(rings)]


def basis():
    adj, cut, faces = links()
    rings = simple_cycles(adj)
    check(len({label(p) for p in faces}) == 54 and len(adj) == 18, "box")
    rows = []

    def add(support, h, terms, norm=1):
        sector = 0
        for j in range(1, 55):
            if (support >> (j - 1)) & 1:
                sector ^= cut[j]
        for _, factors in terms:
            m = 0
            for path in factors:
                m ^= label(path)
            check(m == support, "parity")
        rows.append((sector, h, support, norm, terms))

    for a, _ in rings:
        add(label(a), 3 * len(a), [(1, [a])])
        if len(a) == 2:
            # chi_2 = chi_1^2 - 1.
            add(0, 16, [(1, [a, a]), (-1, [])])
    for (a, v), (b, w) in combinations(rings, 2):
        n = len(a) + len(b)
        if n > 5:
            continue
        check(not label(a) & label(b), "shared link")
        mask = label(a) | label(b)
        add(mask, 3 * n, [(1, [a, b])])
        match = set(v) & set(w)
        if match:
            check(n == 5 and len(match) == 1, "contact")
            x = next(iter(match))
            i = v.index(x)
            j = w.index(x)
            joined = a[i:] + a[:i] + b[j:] + b[:j]
            add(mask, 3 * n, [(2, [joined]), (-1, [a, b])], 3)
    rows.sort()
    check(all(a != b for a, b in zip(rows, rows[1:])), "duplicate")
    return faces, rows


def write(path):
    faces, rows = basis()
    print("squares", len(faces), "nonconstant columns", len(rows))
    for e, n in sorted(Counter(h for sector, h, m, z, T in rows).items()):
        print(
            "4h",
            e,
            "dimension",
            n,
            "sectors",
            sorted(Counter(s for s, h, *_ in rows if h == e).items()),
        )
    with path.open("x") as f:
        print(len(faces), len(rows), file=f)
        for p in faces:
            print(*p, file=f)
        for s, h, mask, norm, terms in rows:
            print(s, h, mask, norm, len(terms), file=f)
            for a, words in terms:
                print(a, len(words), *(v for w in words for v in (len(w), *w)), file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest", type=Path)
    write(p.parse_args().dest)
