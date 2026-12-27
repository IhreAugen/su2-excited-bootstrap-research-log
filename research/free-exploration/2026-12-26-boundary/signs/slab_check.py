"""Explicit paths and vertex cuts, independent of the asymptotic estimates."""
from itertools import combinations, product

GRID = list(product(range(3), repeat=2))
EDGES = [(i, j) for i, j in combinations(range(9), 2)
         if sum(abs(a-b) for a, b in zip(GRID[i], GRID[j])) == 1]


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def paths(axis):
    """Enumerate simple paths trimmed to last exit and first arrival."""
    def walk(v, sites, bonds):
        if GRID[v][axis] == 2:
            yield sites, bonds
            return
        for j, e in enumerate(EDGES):
            if v not in e:
                continue
            w = e[1-e.index(v)]
            if GRID[w][axis] and w not in sites:
                yield from walk(w, sites | {w}, bonds | (1 << j))
    return [p for i in range(9) if GRID[i][axis] == 0 for p in walk(i, {i}, 0)]


def boundary(colours):
    return sum(1 << k for k, (i, j) in enumerate(EDGES)
               if ((colours >> i) ^ (colours >> j)) & 1)


def packings(crossings, size):
    for selected in combinations(crossings, size):
        union, support = 0, set()
        for sites, bonds in selected:
            if union & bonds:
                break
            union |= bonds
            support.update(sites)
        else:
            yield union, support


def duality():
    p, q = paths(0), paths(1)
    check(all(x & y for x, _ in p for y, _ in q), 'disjoint crossings')
    cuts = [boundary(7 | (s << 3)) for s in range(8)]
    families = [[v for v, _ in packings(p, k)] for k in range(4)]
    histogram = [0]*4
    for graph in range(1 << len(EDGES)):
        cost = min((c & graph).bit_count() for c in cuts)
        flow = max(k for k in range(4) if any(
            (m & graph) == m for m in families[k]))
        check(cost == flow, (graph, cost, flow))
        histogram[flow] += 1
    print('3 x 3 crossings', len(p), len(q), 'intersection pairs', len(p)*len(q),
          'masks by packing size', *histogram)


def prefixes():
    # Each union also tests all supergraphs retaining the same witnesses.
    cuts = [boundary(s) for s in range(512)]
    total, worst = 0, len(EDGES)
    for (x, vx), (y, vy) in product(packings(paths(0), 2), packings(paths(1), 2)):
        roots = sum(1 << i for i in vx if GRID[i][0] == 0)
        check(roots.bit_count() == 2, 'marked roots')
        check(len(vx | vy)*2 >= (x | y).bit_count(), 'area')
        for s, cut in enumerate(cuts):
            if (s & roots).bit_count() == 1:
                worst = min(worst, ((x | y) & cut).bit_count())
                total += 1
    check(total and worst >= 1, 'mixed edges')
    print('paired crossing prefixes', total, 'least mixed edges', worst)


def factor_charge():
    # One column, four neighbours. Vary colours of the five roots,
    # five later values and four auxiliary signs independently.
    cases, tight = 0, 0
    for s in range(1 << 14):
        base, top, aux = s & 31, (s >> 5) & 31, s >> 10
        mixed = sum(((base >> j) ^ base) & 1 for j in range(1, 5))
        time = (base ^ top).bit_count()
        centre = int(aux != (15 if top & 1 else 0))
        outer = (aux ^ (top >> 1)).bit_count()
        paid = time + centre + outer
        check(4*paid >= mixed, s)
        tight += int(4*paid == mixed and mixed > 0)
        cases += 1
    check(tight > 0, 'multiplicity not attained')
    print('five columns', cases, 'colourings, positive equality at multiplicity four', tight)


if __name__ == '__main__':
    duality()
    prefixes()
    factor_charge()
