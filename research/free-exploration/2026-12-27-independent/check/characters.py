"""Peter-Weyl projection by character convolution. All traces here are UNNORMALIZED.

A signed integer is a variable or its inverse. A tuple of words is a product
of traces. Link 100 is reserved for the integration variable. Empty product
means 1, empty trace means 2.
"""

from fractions import Fraction as Rat
from functools import lru_cache
from math import comb
from lattice import guard


def inverse(w):
    return tuple(-x for x in reversed(w))


@lru_cache(maxsize=32000)
def loop(w):
    v = []
    for x in w:
        if v and -x == v[-1]:
            v.pop()
        else:
            v.append(x)
    while v and v[0] == -v[-1]:
        v = v[1:-1]
    if not v:
        return ()
    # Start at the largest positive label, using tr(U)=tr(U^-1).
    v = tuple(v)
    first = max(map(abs, v))
    return min(z[i:] + z[:i] for z in (v, inverse(v)) for i, y in enumerate(z) if y == first)


def monomial(words):
    factors = [loop(x) for x in words]
    return tuple(sorted(w for w in factors if w)), 2 ** factors.count(())


def accum(poly, term, value):
    if value:
        v = poly.get(term, 0) + value
        if v:
            poly[term] = v
        else:
            poly.pop(term, None)


def plus(out, poly, factor=1):
    for term, x in poly.items():
        accum(out, term, factor * x)


def times(out, p, q, a=1):
    for m, x in p.items():
        for n, y in q.items():
            accum(out, tuple(sorted(m + n)), a * x * y)


def paired(m, e):
    """Pair a distinguished e leg with each remaining occurrence.

    The S^3 even-moment recursion has coefficient 1/(n+2). Contraction
    with sum over the four quaternion basis vectors gives signed 2 times
    a shorter unnormalized trace product. No Casimir inversion here.
    """
    spots = [(i, j) for i, w in enumerate(m) for j, x in enumerate(w) if abs(x) == e]
    (i, a), *other = spots
    s = m[i]
    for k, b in other:
        t = m[k]
        equal = s[a] == t[b]
        unaffected = tuple(w for h, w in enumerate(m) if h != i and h != k)
        if i != k:
            left = s[a + 1 :] + s[:a]
            right = t[b + 1 :] + t[:b]
            shorter = (left + (inverse(right) if equal else right),)
            sign = 1
        else:
            left = s[a + 1 : b]
            right = s[b + 1 :] + s[:a]
            shorter = (left + inverse(right),) if equal else (left, right)
            sign = -1 if equal else 1
        word, mult = monomial(shorter)
        yield tuple(sorted(unaffected + word)), sign * mult


def occurrences(m, e):
    return sum(w.count(e) + w.count(-e) for w in m)


@lru_cache(maxsize=24000)
def integrate(m, e):
    """Single-variable Haar average, a polynomial in the other links."""
    n = occurrences(m, e)
    if n == 0:
        return {m: Rat(1)}
    if n % 2:
        return {}
    z = {}
    for p, mult in paired(m, e):
        plus(z, integrate(p, e), Rat(2 * mult, n + 2))
    return z


@lru_cache(maxsize=60000)
def full_haar(m):
    """Scalar average for a product of traces."""
    if not m:
        return Rat(1)
    counts = {}
    for w in m:
        for x in w:
            x = abs(x)
            counts[x] = counts.get(x, 0) + 1
    if any(n % 2 for n in counts.values()):
        return Rat(0)
    e = min(counts, key=counts.get)
    return sum((v * full_haar(k) for k, v in integrate(m, e).items()), Rat(0))


@lru_cache(maxsize=12000)
def convolution(m, e, ell):
    """(ell+1) int chi_(ell/2)(V^-1 U_e) m(...,V,...) dV."""
    if ell == 0:
        return integrate(m, e)
    z = {}
    renamed = tuple(tuple((100 if x > 0 else -100) if abs(x) == e else x for x in w) for w in m)
    for k in range(ell // 2 + 1):
        extra = ((-100, e),) * (ell - 2 * k)
        plus(z, integrate(renamed + extra, 100), (ell + 1) * (-1) ** k * comb(ell - k, k))
    return z


def channels(m, e):
    """Project on spins ell/2. Recover the top channel by subtracting all the others."""
    n = occurrences(m, e)
    top = {m: Rat(1)}
    for ell in range(n % 2, n, 2):
        part = convolution(m, e, ell)
        plus(top, part, -1)
        yield ell, part
    yield n, top


def decompose(poly, links):
    """Sequential commuting Fourier projections, one link at a time."""
    space = {(): poly}
    for e in range(1, links + 1):
        new = {}
        for prefix, f in space.items():
            for m, c in f.items():
                for ell, col in channels(m, e):
                    plus(new.setdefault(prefix + (ell,), {}), col, c)
        space = {s: p for s, p in new.items() if p}
    return space


def norm2(poly, sigma, direct=False):
    """Terms missing an ell/2 leg are orthogonal to the projected polynomial."""
    y = Rat(0)
    for m, c in poly.items():
        if not direct and any(ell > occurrences(m, e) for e, ell in enumerate(sigma, 1) if ell):
            continue
        for n, d in poly.items():
            y += c * d * full_haar(tuple(sorted(m + n)))
    guard(y >= 0, (sigma, "Haar norm", y))
    return y
