"""A fixed number of local incidence refinements, for the covering grid and tori."""
from itertools import combinations
from collections import defaultdict

S = (((0,0,-1),0,2), ((0,-1,-1),0,2), ((-1,-1,0),0,1))


def check(ok, tag):
    if not ok:
        raise ArithmeticError(tag)


def translate(p, a=None, offset=0, L=None):
    v, i, j = p
    z = tuple(x+offset*(k == a) for k,x in enumerate(v))
    if L:
        z = tuple(x%L for x in z)
    return z, i, j


def edges(p, L):
    v, i, j = p
    return {(v,i),(v,j),(translate(p,i,1,L)[0],j),(translate(p,j,1,L)[0],i)}


def neighbors(p, L):
    out = set()
    for v, i in edges(p,L):
        for j in range(3):
            if j != i:
                q = v, min(i,j), max(i,j)
                out.update((q,translate(q,j,-1,L)))
    out.remove(p)
    check(len(out) == 12, 'degree')
    return out


def four_steps(L):
    seeds = {translate(p,L=L) for p in S}
    known = set(seeds)
    check(all(not edges(p,L)&edges(q,L) for p,q in combinations(known,2)),
          'disjoint marked edges')
    counts = []
    minpos = [0]*3
    maxpos = [0]*3
    for j in range(4):
        signature = defaultdict(set)
        for p in known:
            for q in neighbors(p,L)-known:
                signature[q].add(p)
        groups = defaultdict(set)
        for q, tests in signature.items():
            groups[frozenset(tests)].add(q)
            for ax,x in enumerate(q[0]):
                minpos[ax] = min(minpos[ax], x)
                maxpos[ax] = max(maxpos[ax], x)
        for qs in groups.values():
            if len(qs) == 1:
                known.update(qs)
        counts.append(len(known))
    check(all(translate(p,i,1,L) in known for i in range(3) for p in seeds),
          'shifted seeds')
    check(all(((0,0,0),i,j) in known for i,j in combinations(range(3),2)), 'base faces')
    print('L', L, 'known', *counts, 'min', minpos, 'max', maxpos,
          'shifted marks and all origin faces verified')
    return 1 + max(y-x for x,y in zip(minpos,maxpos))


def direct(L):
    from geometry import generate
    g = generate(L)[0]
    known = {translate(p,L=L) for p in S}
    passes = 0
    while len(known) < len(g):
        counts = defaultdict(list)
        for p,v in g.items():
            if p not in known:
                counts[frozenset(v&known)].append(p)
        add = {lst[0] for t,lst in counts.items() if t and len(lst)==1}
        check(bool(add), 'refinement stopped')
        known.update(add)
        passes += 1
    print('independent full grid', L, 'rounds', passes, 'faces', len(known))


if __name__ == '__main__':
    sufficient = four_steps(None)
    print('injective for L >=', sufficient)
    for L in range(6,max(8,sufficient)):
        four_steps(L)
    for L in (6,7,8,9,12,17):
        direct(L)
