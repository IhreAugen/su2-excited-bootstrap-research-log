"""A second free-spectrum census by cyclic walks and local Clebsch-Gordan multiplicities."""

from functools import cache
from collections import Counter, defaultdict
from pathlib import Path
import argparse


def verify(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def graph():
    adj = defaultdict(list)
    hops = (9, 3, 1)
    L = (2, 3, 3)
    for x in range(18):
        for i in range(3):
            e = 3 * x + i + 1
            y = x + hops[i]
            if (x // hops[i]) % L[i] == L[i] - 1:
                y -= L[i] * hops[i]
            adj[x].append((y, e))
            adj[y].append((x, -e))
    return adj


@cache
def singlets(labels):
    multiplicity = Counter({0: 1})
    for p in labels:
        out = Counter()
        for h, m in multiplicity.items():
            for y in range(abs(h - p), h + p + 1, 2):
                out[y] += m
        multiplicity = out
    return multiplicity[0]


def channel(edges, adj):
    n = Counter(edges)
    deg = sum(j * (j + 2) for j in n.values())
    count = 1
    for links in adj.values():
        spins = tuple(sorted(n[abs(e)] for _, e in links if abs(e) in n))
        count *= singlets(spins)
        if not count:
            break
    return deg, count


def enumerate_labels(maximum=6, quiet=False):
    adj = graph()
    circuits = defaultdict(set)
    rooted = Counter()

    def extend(origin, x, word):
        if len(word) == maximum:
            return
        for y, e in adj[x]:
            if word and word[-1] == -e:
                continue
            w = word + (e,)
            if y == origin and w[0] != -e:
                circuits[len(w)].add(tuple(sorted(map(abs, w))))
                rooted[len(w)] += 1
            extend(origin, y, w)

    for root in adj:
        extend(root, root, ())
    all_labels = [set() for _ in range(maximum + 1)]
    all_labels[0].add(())
    for k in range(2, maximum + 1):
        for m in range(2, k + 1):
            for w in circuits[m]:
                for y in all_labels[k - m]:
                    all_labels[k].add(tuple(sorted(w + y)))
    states = {}
    if not quiet:
        print("rooted closed nonbacktracking walks", sorted(rooted.items()))
    for k, items in enumerate(all_labels):
        count = Counter()
        for w in sorted(items):
            e, m = channel(w, adj)
            if m:
                states[w] = (e, m)
                count[e] += m
        if not quiet:
            print(
                "occupation",
                k,
                "candidate labels",
                len(items),
                "4h and multiplicity",
                sorted(count.items()),
            )
    return states


def check_basis(source, states, cut=20):
    adj = graph()
    ends = {e: (v, u) for v, links in adj.items() for u, e in links}

    def check_path(word):
        for x, y in zip(word, word[1:] + word[:1]):
            verify(ends[x][1] == ends[y][0], "broken walk")

    def charge(word):
        m = s = 0
        for e in word:
            m ^= 1 << (abs(e) - 1)
            u, v = ends[abs(e)]
            if v < u:
                s ^= 1 << ((abs(e) - 1) % 3)
        return m, s

    links = Counter()
    with source.open() as stream:
        n, dimension = map(int, stream.readline().split())
        squares = set()
        for _ in range(n):
            p = list(map(int, next(stream).split()))
            check_path(p)
            verify(len(p) == 4 and p[0] > 0 and p[1] > 0 and p[2] < 0 and p[3] < 0, "plaquette")
            a, b, c, d = ((abs(e) - 1) % 3 for e in p)
            verify(a == c and b == d and a < b, "plaquette axes")
            squares.add((ends[p[0]][0], a, b))
        verify(len(squares) == n == 54, "faces")
        for _ in range(dimension):
            sector, h, mask, norm, pieces = map(int, next(stream).split())
            encoding = None
            for _ in range(pieces):
                w = iter(map(int, next(stream).split()))
                coefficient = next(w)
                terms = [tuple(next(w) for _ in range(next(w))) for _ in range(next(w))]
                for term in terms:
                    verify(len(term) >= 2, "empty trace")
                    check_path(term)
                slot = tuple(sorted(abs(x) for word in terms for x in word))
                verify(coefficient and not list(w) and charge(slot) == (mask, sector), "term")
                if encoding is None:
                    encoding = slot
                verify(Counter(slot) <= Counter(encoding), "added slots")
                if encoding != slot:
                    verify(h in (16, 20) and len(slot) == (0 if h == 16 else 4), "subtraction")
            verify(states[encoding][0] == h and norm in (1, 3), "wrong electric shell")
            links[encoding] += 1
        verify(not stream.read().strip(), "trailing state")
    expect = {w: m for w, (e, m) in states.items() if 0 < e <= cut}
    verify(links == expect, "missing or redundant")
    print("matched through 4h=" + str(cut), len(links), "labels", sum(links.values()), "vectors")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("basis", type=Path)
    p.add_argument("--cut", type=int, choices=(16, 18, 20), default=20)
    arg = p.parse_args()
    check_basis(arg.basis, enumerate_labels(), arg.cut)
