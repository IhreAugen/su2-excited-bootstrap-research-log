"""Recover vertex stars from the unordered face-intersection graph."""
import itertools as it
from collections import defaultdict, Counter


def check(cond, tag):
    if not cond:
        raise ArithmeticError(tag)


def step(v, axis, L, amount=1):
    return tuple((x+amount*(i == axis)) % L for i, x in enumerate(v))


def color(p, L):
    v, i, j = p
    if L % 2:
        kind = i+j-1
        d = (sum(v)-2*kind) % L
        return 6 if d == 0 else 2*kind + d % 2
    d = [1, 2, 3]
    offset = {(0, 1): 0, (0, 2): d[1], (1, 2): d[2]}
    return offset[i, j] ^ ((v[i] % 2)*d[j]) ^ ((v[j] % 2)*d[i])


def generate(L):
    pencils, stars, end = defaultdict(set), defaultdict(set), {}
    by_color = Counter()
    for v in it.product(range(L), repeat=3):
        for i in range(3):
            e = (v, i)
            end[e] = (v, step(v, i, L))
            for u in end[e]:
                stars[u].add(e)
        for i, j in it.combinations(range(3), 2):
            p = (v, i, j)
            by_color[color(p, L)] += 1
            for e in [(v, i), (step(v, i, L), j), (step(v, j, L), i), (v, j)]:
                pencils[e].add(p)
    ref_stars = {frozenset(frozenset(pencils[e]) for e in s) for s in stars.values()}
    graph = defaultdict(set)
    for e, s in pencils.items():
        check(len(s) == len({color(p, L) for p in s}) == 4, 'disjoint colors')
        for p in s:
            graph[p].update(s-{p})
    check(len(graph) == len(pencils) == 3*L**3, 'original measures')
    return graph, {frozenset(s) for s in pencils.values()}, ref_stars, by_color


def recover(graph):
    # No use of a lattice embedding, colors or the original axial labels.
    edges = set()
    for p in graph:
        for q in graph[p]:
            common = graph[p] & graph[q]
            for r in common:
                for s in common & graph[r]:
                    edges.add(frozenset([p, q, r, s]))
    through = defaultdict(set)
    for e in edges:
        for p in e:
            through[p].add(e)
    linked = {e:set().union(*(through[p] for p in e))-{e} for e in edges}
    adjacent = defaultdict(set)
    counts = Counter()
    for e in edges:
        for f in linked[e]:
            n = len(linked[e] & linked[f])
            counts[n] += 1
            if n == 4:
                adjacent[e].add(f)
    triples = {frozenset([e, f, g]) for e in edges for f in adjacent[e]
               for g in adjacent[e] & adjacent[f]}
    pairs = defaultdict(list)
    for tr in triples:
        for z in tr:
            pairs[tr-{z}].append(tr)
    stars = set()
    while triples:
        queue = [triples.pop()]
        patch = set()
        while queue:
            tr = queue.pop()
            patch.update(tr)
            for z in tr:
                for y in pairs[tr-{z}]:
                    if y in triples:
                        queue.append(y)
                        triples.remove(y)
        stars.add(frozenset(patch))
    return edges, stars, counts


def main():
    for L in [6, 7, 8, 9, 10, 11, 13]:
        graph, old, ref, cols = generate(L)
        edges, stars, counts = recover(graph)
        check(edges == old and stars == ref, 'reconstruction')
        check(counts == {2:12*L**3, 4:24*L**3}, 'intersection counts')
        print('L', L, 'faces/edges', len(edges), 'stars', len(stars),
              'colors', *(cols[i] for i in sorted(cols)))


if __name__ == '__main__':
    main()
