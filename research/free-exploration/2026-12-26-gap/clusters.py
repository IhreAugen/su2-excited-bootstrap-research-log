"""Exact multivariate log-vacuum coefficients at orders 1-6. Python 3.10+."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, prod
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'2026-12-25-local-gap'))
from geometry import classes, signed_loops, move
from trace_algebra import (require, add, key, gamma, energy, spins, lift,
                           contractions, check_transform)


@lru_cache(30000)
def haar(m):
    """Integrate an ordinary monomial by a single link Casimir at a time."""
    if not m:
        return Q(1)
    if any(n % 2 for e, n in spins(m)):
        return Q()
    e, n = min(spins(m), key=lambda item: item[1])
    return -Q(4, n*(n+2))*sum(x*haar(k) for k, x in contractions(m, e).items())


def squared_norm(col):
    # Against a fixed top-spin block we can leave the second factor unprojected.
    return sum(x*y*c*haar(tuple(sorted(m+b)))
               for a, x in col.items() for b, y in col.items()
               for m, c in lift(a).items())


def inv_dim(legs):
    mult = {0: 1}
    for j in legs:
        new = Counter()
        for k, count in mult.items():
            for l in range(abs(j-k), j+k+1, 2):
                new[l] += count
        mult = new
    return mult.get(0, 0)


def norm_factor(edges, s, L=None):
    legs = defaultdict(list)
    for e, n in s:
        x, i = edges[e-1]
        legs[x].append(n)
        y = move(x, i)
        legs[y if L is None else tuple(t % L for t in y)].append(n)
    dims = [inv_dim(v) for v in legs.values()]
    require(min(dims) > 0, 'non-admissible spin')
    return prod(n+1 for e, n in s)*prod(dims)//max(dims)


def root_up(x):
    require(x >= 0, 'negative Haar square')
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    if Q(a*a, b*b) == x:
        return Q(a, b)
    d = 10**14
    value = Q(1+isqrt((x.numerator*d*d)//x.denominator), d)
    require((value-Q(1, d))**2 < x <= value**2, "sqrt")
    return value


def block_budget(edges, f, L=None):
    blocks = defaultdict(dict)
    for m, x in f.items():
        blocks[spins(m)][m] = x
    cost = Q()
    for s, col in blocks.items():
        d = norm_factor(edges, s, L)
        tilde = sum(Q(3, 4) if n == 1 else Q(n*(n+2), 6) for _, n in s)
        cost += Q(2, 3)*tilde*root_up(d*squared_norm(col))
    return cost, len(blocks)


def solve(loops, cap):
    """coefficient of prod_p r_p**multi[p]; includes all ordered splits"""
    @lru_cache(None)
    def coefficient(multi):
        if sum(multi) == 1:
            return {key(loops[multi.index(1)]): Q(1, 3)}
        rhs = {}
        for a in product(*(range(x+1) for x in multi)):
            b = tuple(i-j for i, j in zip(multi, a))
            if not sum(a) or a > b:
                continue
            add(rhs, gamma(coefficient(a), coefficient(b)), 1 if a == b else 2)
        return {m: x/energy(m) for m, x in rhs.items() if m}
    return coefficient(cap)


def calculate(N=6):
    require(1 <= N <= 6, "geometry only checked through degree six")
    bounds = [Q()]*(N+1)
    details = []
    for k in range(1, N+1):
        for faces, orbit in classes(k):
            edges, loops = signed_loops(faces)
            weight = Q(len(orbit), k)
            for counts in product(range(1, N+2-k), repeat=k):
                n = sum(counts)
                if n > N:
                    continue
                col = solve(loops, counts)
                for m in col:
                    check_transform(m)
                cost, blocks = block_budget(edges, col)
                bounds[n] += weight*cost
                details.append(dict(faces=faces, counts=counts, rooted=len(orbit),
                                    blocks=blocks, cost=str(cost)))
    return bounds, details


def belt():
    """Straight six-face cylinder on the size-six torus."""
    faces = [((i, 0, 0), 0, 1) for i in range(6)]
    original, words = signed_loops(faces)
    periodic = [(tuple(t % 6 for t in x), i) for x, i in original]
    edges = sorted(set(periodic))
    loops = [tuple((1 if j > 0 else -1)*(1+edges.index(periodic[abs(j)-1]))
                   for j in w) for w in words]
    col = solve(loops, (1,)*6)
    for m in col:
        check_transform(m)
    return block_budget(edges, col, 6)


def ledger(N=6):
    """One line per representative and multiplicity vector, sorted by generation."""
    bounds, rows = calculate(N)
    lines = ['# k | rooted | face origins and axes | counts | spin blocks | upper before embedding']
    for row in rows:
        label = ' '.join(','.join(map(str, (*x, i, j))) for x, i, j in row['faces'])
        counts = ''.join(map(str, row['counts']))
        lines.append(f"{len(counts)}|{row['rooted']}|{label}|{counts}|{row['blocks']}|{row['cost']}")
    if N == 6:
        cost, blocks = belt()
        lines.append(f'6|2|periodic-belt|111111|{blocks}|{cost}')
        bounds[6] += cost/3
    return bounds, '\n'.join(lines)+'\n'


if __name__ == '__main__':
    values, evidence = ledger()
    sys.stdout.write(evidence)
    for n, a in enumerate(values):
        print(n, a, float(a), file=sys.stderr)
