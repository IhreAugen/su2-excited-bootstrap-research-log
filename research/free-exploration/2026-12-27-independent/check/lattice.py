"""Enumeration on doubled face centres. No input tables or project imports."""

import itertools as it
from collections import Counter, defaultdict
from functools import lru_cache
from math import prod


def guard(test, reason):
    if not test:
        raise ArithmeticError(reason)


def shift(c, a, s):
    v = list(c)
    v[a] += s
    return tuple(v)


@lru_cache(maxsize=None)
def neighbors(c):
    adjacent = set()
    for ax in range(3):
        if c[ax] % 2:
            for sign in (-1, 1):
                edge = shift(c, ax, sign)
                for normal in range(3):
                    if edge[normal] % 2 == 0:
                        adjacent.update(shift(edge, normal, s) for s in (-1, 1))
    adjacent.discard(c)
    guard(len(adjacent) == 12, c)
    return adjacent


def translates(centres):
    """All 48 signed-axis transforms, each reduced by an EVEN translation."""
    xyz = tuple(zip(*centres))
    variations = []
    for x in xyz:
        plus = min(x) // 2 * 2
        minus = -max(x) // 2 * 2
        variations.append((tuple(i - plus for i in x), tuple(-i - minus for i in x)))
    for cols in it.product(*variations):
        for a, b, c in it.permutations(cols):
            yield tuple(zip(a, b, c))


def canonical(centres):
    return min(tuple(sorted(t)) for t in translates(centres))


def weighted(centres, counts):
    return min(tuple(sorted(zip(t, counts))) for t in translates(centres))


def orbits(maxsize):
    """Grow connected animals by each neighboring square; every connected set has a spanning tree."""
    current = {((0, 1, 1),)}
    for k in range(1, maxsize + 1):
        following = set()
        for shape in sorted(current):
            stabilizer = sum(tuple(sorted(t)) == shape for t in translates(shape))
            roots, rem = divmod(16 * k, stabilizer)
            guard(not rem and roots > 0, (shape, stabilizer))
            yield shape, roots
            if k < maxsize:
                choices = set().union(*(neighbors(p) for p in shape)) - set(shape)
                for p in choices:
                    following.add(canonical(shape + (p,)))
        current = following


def indices(k, total):
    for cuts in it.combinations(range(1, total), k - 1):
        yield tuple(stop - start for start, stop in zip((0,) + cuts, cuts + (total,)))


def edge_cycles(centres, period=0):
    """One directed cycle per face. Edges are indexed by their two endpoints."""
    polygons = []
    for c in centres:
        i, j = [d for d in range(3) if c[d] % 2]
        vertices = [shift(shift(c, i, s), j, t) for s, t in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
        if period:
            vertices = [tuple(x % (2 * period) for x in v) for v in vertices]
        polygons.append(tuple(zip(vertices, vertices[1:] + vertices[:1])))
    return polygons


def unoriented(uv):
    return tuple(sorted(uv))


def compress(cycles):
    """A private run is used in just one face, only as one ordered product.

    By bi-invariance each constituent Casimir acts as the product Casimir.
    Endpoints of ALL original edges are retained for vertex multiplicities.
    """
    degrees = Counter(unoriented(edge) for row in cycles for edge in row)
    groups, ids, terms = {}, {}, []
    for row in cycles:
        order = list(row)
        for i, pair in enumerate(row):
            if degrees[unoriented(pair)] > 1:
                order = list(row[i:] + row[:i])
                break
        word = []
        for common, run in it.groupby(order, key=lambda p: degrees[unoriented(p)] > 1):
            if common:
                for p in run:
                    edge = unoriented(p)
                    if edge not in ids:
                        ids[edge] = len(groups) + 1
                        groups[ids[edge]] = (edge,)
                    word.append(ids[edge] if p == edge else -ids[edge])
            else:
                key = len(groups) + 1
                groups[key] = tuple(unoriented(p) for p in run)
                word.append(key)
        terms.append(tuple(word))
    guard(
        Counter(p for run in groups.values() for p in run) == Counter(degrees.keys()), "edge partition"
    )
    return terms, groups


def orientations(word):
    for v in (word, tuple(-x for x in reversed(word))):
        for j in range(len(v)):
            yield v[j:] + v[:j]


def template(shape, counts, belt=False):
    """Reuse only problems with identical signed loops, couplings and edge lengths."""
    words, groups = compress(edge_cycles(shape, 6 if belt else 0))
    freq = Counter(abs(v) for w in words for v in w)
    remaining = list(range(len(words)))
    assigned, order, loops, weights = {}, [], [], []
    while remaining:
        candidates = []
        for i in remaining:
            for word in orientations(words[i]):
                tag = []
                for x in word:
                    y = assigned.get(abs(x), 0)
                    tag.append(
                        (0, abs(y), int(y * x < 0)) if y else (1, -freq[abs(x)], len(groups[abs(x)]))
                    )
                candidates.append((tag, -counts[i], i, word))
        _, _, i, w = min(candidates)
        new = []
        for x in w:
            if abs(x) not in assigned:
                order.append(abs(x))
                assigned[abs(x)] = len(order) if x > 0 else -len(order)
            new.append(assigned[abs(x)] if x > 0 else -assigned[abs(x)])
        remaining.remove(i)
        loops.append(tuple(new))
        weights.append(counts[i])
    edge_groups = tuple(groups[e] for e in order)
    key = (tuple(loops), tuple(weights), tuple(map(len, edge_groups)))
    return key, edge_groups


@lru_cache(maxsize=256)
def invariant_rank(legs):
    """SU(2) singlets = weight-zero multiplicity minus weight-two multiplicity (doubled labels)."""
    hist = {0: 1}
    for j in legs:
        nxt = Counter()
        for a, m in hist.items():
            for b in range(-j, j + 1, 2):
                nxt[a + b] += m
        hist = nxt
    return hist.get(0, 0) - hist.get(2, 0)


def dimension_factor(edge_groups, sigma):
    legs = defaultdict(list)
    dim = 1
    for segment, ell in zip(edge_groups, sigma, strict=True):
        if not ell:
            continue
        for u, v in segment:
            dim *= ell + 1
            legs[u].append(ell)
            legs[v].append(ell)
    ranks = [invariant_rank(tuple(sorted(v))) for v in legs.values()]
    guard(ranks and min(ranks) > 0, (edge_groups, sigma))
    return dim * prod(ranks) // max(ranks)


def enumerate_jobs(limit):
    for shape, roots in orbits(limit):
        for n in range(len(shape), limit + 1):
            for index in indices(len(shape), n):
                yield shape, index, roots, False
    if limit == 6:
        # Only the six-square strip can close. Its two orientations meet a fixed root.
        yield tuple((2 * i + 1, 1, 0) for i in range(6)), (1,) * 6, 2, True
