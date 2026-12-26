"""SU(2) half-trace polynomials on signed links. Exact top-spin expansion.

A key is a sorted product of cyclically reduced signed words. In a spectral
column it denotes the projection of this product to j_e = occurrences(e)/2.
We need no choice of a basis among different routings of the same spins.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def add(target, source, scale=1):
    for k, x in source.items():
        y = target.get(k, 0) + scale*x
        if y:
            target[k] = y
        else:
            target.pop(k, None)
    return target


def inverse(word):
    return tuple(-x for x in word[::-1])


def trace(word):
    stack = []
    for x in word:
        if stack and stack[-1] == -x:
            stack.pop()
        else:
            stack.append(x)
    while stack and stack[0] == -stack[-1]:
        stack = stack[1:-1]
    if not stack:
        return ()
    w = tuple(stack)
    return min(t[k:]+t[:k] for t in (w, inverse(w)) for k in range(len(w)))


def key(*loops):
    return tuple(sorted(w for w in map(trace, loops) if w))


@lru_cache(50000)
def spins(m):
    return tuple(sorted(Counter(abs(e) for word in m for e in word).items()))


@lru_cache(50000)
def energy(m):
    return Q(sum(n*(n+2) for _, n in spins(m)), 4)


def contractions(m, edge=None):
    """Off-diagonal part of h on an ordinary monomial, from -Delta_R4/4."""
    places = {}
    for i, word in enumerate(m):
        for a, e in enumerate(word):
            places.setdefault(abs(e), []).append((i, a))
    out = {}
    for e0, slots in places.items():
        if edge is not None and edge != e0:
            continue
        for (i, a), (j, b) in combinations(slots, 2):
            x, y = m[i], m[j]
            same = x[a] == y[b]
            rest = tuple(w for k, w in enumerate(m) if k not in (i, j))
            if i != j:
                A, B = x[a+1:]+x[:a], y[b+1:]+y[:b]
                term = (A+(inverse(B) if same else B),)
                weight = Q(-1, 2)
            else:
                A, B = x[a+1:b], x[b+1:]+x[:a]
                term = (inverse(A)+B,) if same else (A, B)
                weight = 1 if same else -2
            add(out, {key(*rest, *term): weight})
    return out


@lru_cache(40000)
def expand(m):
    """Ordinary monomial -> spectral monomials. Every contraction lowers E."""
    result = {m: Q(1)}
    for p, x in contractions(m).items():
        for k, y in expand(p).items():
            require(energy(k) < energy(m), 'triangularity')
            add(result, {k: x*y/(energy(k)-energy(m))})
    return result


@lru_cache(30000)
def lift(m):
    """Spectral monomial -> ordinary monomials."""
    result = {m: Q(1)}
    for k, x in expand(m).items():
        if k != m:
            add(result, lift(k), -x)
    return result


def ordinary(f):
    out = {}
    for m, x in f.items():
        add(out, lift(m), x)
    return out


@lru_cache(30000)
def product(a, b):
    out = {}
    for m, x in lift(a).items():
        for n, y in lift(b).items():
            add(out, expand(tuple(sorted(m+n))), x*y)
    return out


def gamma(f, g):
    out = {}
    for a, u in f.items():
        for b, v in g.items():
            if not set(dict(spins(a))).intersection(dict(spins(b))):
                continue
            total = energy(a)+energy(b)
            for k, z in product(a, b).items():
                add(out, {k: u*v*z*(total-energy(k))/2})
    return out


def atom_bound(f, h_power=1):
    """Project each routing onto its highest spins. No intertwiner rank test."""
    return sum((abs(x)*energy(m)**h_power *
                2**(sum(map(len, m))//2-len(m)) for m, x in f.items()), Q())


def check_transform(m):
    """Test h on lifted words by direct Euclidean contractions."""
    error = {}
    for k, x in lift(m).items():
        add(error, {k: x*(energy(k)-energy(m))})
        add(error, contractions(k), x)
    require(not error, 'lifted Casimir')
