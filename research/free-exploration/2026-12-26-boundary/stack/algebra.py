"""Exact tests for states, logarithms and sources with two overlapping four-cycles."""
from collections import defaultdict
from itertools import product
from random import Random

# One excited even mode E and one odd mode O per wire, with separate vacuum.
N = 7
EMPTY = (0,)*N
A = (0, 1, 2, 3)
B = (3, 4, 5, 6)
LEGAL = [frozenset(x) for x in ((), A, B, set(A)^set(B))]


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def modes():
    for occ in product(range(3), repeat=N):
        if frozenset(j for j,r in enumerate(occ) if r==2) in LEGAL:
            yield occ


LABELS = sorted(modes(), key=lambda s:sum(bool(i) for i in s))


def subsets(occ):
    """Rooted split of a support for moment-to-cumulant inversion."""
    root = next(j for j,r in enumerate(occ) if r)
    for selector in product(*[(0,1) if j>root and r else (1,) for j,r in enumerate(occ)]):
        left = tuple(x*w for x,w in zip(occ,selector))
        right = tuple(x-y for x,y in zip(occ,left))
        yield left,right


SPLITS = {s: list(subsets(s)) for s in LABELS[1:]}


def state(a):
    psi = {EMPTY: 1}
    for s in LABELS[1:]:
        psi[s] = sum(a.get(l,0)*psi.get(r,0) for l,r in SPLITS[s])
    return psi


def invert(a, psi, delta):
    # Differentiate the recurrence for normalized moments, without e^(-a).
    g = {EMPTY: delta.get(EMPTY,0)}
    dy = {s:delta.get(s,0)-psi[s]*g[EMPTY] for s in LABELS}
    for s in LABELS[1:]:
        g[s] = dy[s] - sum(a.get(l,0)*dy.get(r,0)+g.get(l,0)*psi.get(r,0)
                            for l,r in SPLITS[s] if r!=EMPTY)
    return g


def star(x,y):
    ret = defaultdict(int)
    for s,v in x.items():
        for t,w in y.items():
            if v and w and not any(i and j for i,j in zip(s,t)):
                ret[tuple(i+j for i,j in zip(s,t))] += v*w
    return ret


def tensor(vector, ops):
    # Direct action on the entire ordinary state, one site at a time.
    for j,mat in ops.items():
        out = defaultdict(int)
        for s,v in vector.items():
            for i in range(3):
                coeff = mat[i][s[j]]
                if coeff:
                    out[s[:j]+(i,)+s[j+1:]] += v*coeff
        vector = out
    return vector


def components(a, psi, ops):
    result = tensor(psi,ops)
    require(set(result)<=set(LABELS), 'parity leakage')
    full = invert(a,psi,result)
    # A different computation, deleting commuting terms on both sides.
    local = {s:v for s,v in a.items() if any(s[i] for i in ops)}
    shortcut = star(state({s:-v for s,v in local.items()}),tensor(state(local),ops))
    require(all(shortcut[s]==v for s,v in full.items()),'local conjugation')
    return full


def one(j):
    return tuple(int(x==j) for x in range(N))


def test(seed):
    rng = Random(seed)
    def number():
        return rng.choice([-3,-2,-1,1,2,3])
    a = {s:number() for s in LABELS[1:]}
    psi = state(a)
    require(star(psi,state({s:-v for s,v in a.items()}))[EMPTY]==1, 'scalar')
    checks = 0
    for p in (A,A,B):
        # Each block switches parity, with unrelated coefficients per leg.
        ops = {j: ((0,0,number()),(0,0,number()),(number(),number(),0)) for j in p}
        f = components(a,psi,ops)
        odd = tuple(2*int(j in p) for j in range(N))
        scale = tensor({odd:1},ops)
        require(f[EMPTY]==scale[EMPTY]*a[odd], 'linear scalar')
        for j in range(N):
            lab = one(j)
            if j in p:
                pred = scale[lab]*a[odd] - a[lab]*f[EMPTY]
            else:
                pred = scale[EMPTY]*a[tuple(x+y for x,y in zip(odd,lab))]
            require(f[lab]==pred,'singleton')
        checks += len(f)
    for j in range(N):
        k = ((number(),number(),0),(number(),number(),0),(0,0,number()))
        f = components(a,psi,{j:k})
        active = {s:v for s,v in a.items() if s[j]}
        lower = tensor(active,{j:((0,k[0][1],0),(0,0,0),(0,0,0))})
        pred = defaultdict(int, {EMPTY:k[0][0],one(j):k[1][0]})
        for s,v in active.items():
            pred[s] += v*(k[s[j]][s[j]]-k[0][0])
        for s,v in lower.items():
            pred[s] += v
        for s,v in star(active,lower).items():
            pred[s] -= v
        require(all(pred[s]==v for s,v in f.items()), 'rotation formula')
        checks += len(f)
    return checks


if __name__ == '__main__':
    results = [test(s) for s in range(5)]
    print('basis labels after four-cycle selection',len(LABELS))
    print('field/angle insertions',len(results)*10, 'component comparisons',sum(results))
    print('independent recurrence, commuting cancellation, scalar, singleton, angle OK')
