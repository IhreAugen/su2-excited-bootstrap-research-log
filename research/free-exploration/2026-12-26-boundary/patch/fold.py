"""Exact masks on two parallel cycles with reflected rungs."""
from itertools import product


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def graph_test(L, rungs):
    # Two longitudinal rows of the torus and one or two reflected pairs of rungs.
    # Each orbit of the geometric reflection consists of one or two edges.
    n, odd = divmod(L, 2)
    reflect = lambda x: (odd-1-x) % L
    edge = lambda i,j: tuple(sorted((i, j)))
    horizontal = lambda i,j: edge((i%L,j), ((i+1)%L,j))
    bar = lambda i: edge((i, 0), (i, 1))
    edges = [horizontal(i,j) for i in range(L) for j in range(2)]
    for level in range(1, 1+rungs):
        edges += [bar(level), bar(reflect(level))]
    mirror = [edges.index(edge(*[(reflect(i), j) for i, j in t])) for t in edges]
    check(all(mirror[m] == i for i,m in enumerate(mirror)), "involution")
    seam = sum(1<<edges.index(horizontal(n-1+odd,j)) for j in range(2))

    # (a) Every winding cut is a translate in F_2 of the fixed seam by vertex coboundaries.
    # Build the entire upward-closed family by bitwise subset recursion.
    limit = 1 << len(edges)
    contains = bytearray(limit)
    stars = [sum(1<<i for i,e in enumerate(edges) if v in e)
             for v in product(range(L), range(2))]
    masks = [seam]
    for row in stars[1:]:
        masks.extend([m^row for m in masks])
    for m in masks:
        contains[m] = 1
    for i in range(len(edges)):
        step = 1<<i
        for k in range(0, limit, 2*step):
            for m in range(k, k+step):
                contains[m+step] |= contains[m]

    # (b) Enumerate simple left-to-right paths going through either or both rows.
    # Odd lengths start on the common plane, even lengths include the first cut link.
    paths = []
    def walk(v, visited, support):
        if v[0] == n-1+odd:
            last = edges.index(horizontal(n-1+odd, v[1]))
            paths.append(support | (1<<last))
        for k, pair in enumerate(edges):
            if v not in pair:
                continue
            w = pair[1] if pair[0]==v else pair[0]
            if w in visited or w[0]>n-1+odd:
                continue
            mask = (1<<k) | (1<<mirror[k])
            walk(w, visited | {w}, support | mask)
    for j in range(2):
        v = (0,j)
        walk(v, {v}, 0 if odd else 1<<edges.index(horizontal(-1,j)))
    paths = sorted(set(paths))
    check(len(paths)==2**(1+rungs), "straight or switches")
    for m in paths:
        check((m & seam).bit_count()==1, "odd winding")
        check(all((m & s).bit_count()%2==0 for s in stars), "closed")

    blocked = missed = 0
    reflection = [0]*limit
    for m in range(limit):
        if m:
            bit = m & -m
            reflection[m] = reflection[m-bit] | (1<<mirror[bit.bit_length()-1])
        hit = all(m & p for p in paths)
        doubled = m | reflection[m]
        check(hit == bool(contains[doubled]), "reflected cut equivalence")
        if hit:
            blocked += 1
            missed += int(not contains[m])
            check(m.bit_count()>=2, "row bound")
    print(L, len(edges), len(paths), limit, sum(contains), blocked, missed)


if __name__ == "__main__":
    print("L edges paths masks cut_inside_mask blocked reflected_only")
    for count in (1, 2):
        for L in (6, 7, 8):
            graph_test(L, count)
