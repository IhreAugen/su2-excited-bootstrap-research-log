"""Local electric singlets and pair Casimirs, for numerical proposals."""

from functools import cache
from collections import Counter
from math import comb, prod
from itertools import product
import numpy as np


@cache
def spins(a):
    x = Counter({0: 1})
    for v in a:
        y = Counter()
        for i, m in x.items():
            for j in range(abs(i - v), i + v + 1, 2):
                y[j] += m
        x = y
    return x


def decode(code):
    x, v = divmod(code, 18)
    x, step = divmod(x, 4)
    x, j = divmod(x, 6)
    word, i = divmod(x, 6)
    a = tuple(map(int, str(word)))
    return v, a, i, j, 1 if step & 2 else -1, 1 if step & 1 else -1


@cache
def info(code):
    v, a, *_ = decode(code)
    return v, a, spins(a)[0], code // 18


def patterns(a, stack=(), i=0, pairs=()):
    if not a:
        if not stack:
            yield pairs
        return
    for k in range(min(a[0], len(stack)) + 1):
        extra = tuple((j, i) for j in stack[len(stack) - k :])
        left = stack[: len(stack) - k] + (i,) * (a[0] - k)
        yield from patterns(a[1:], left, i + 1, pairs + extra)


def contract(pairs, n):
    data = Counter({(0,) * n: 1})
    for u, v in pairs:
        out = Counter()
        for e, t in data.items():
            p = list(e)
            p[u] += 1
            out[tuple(p)] -= t
            p = list(e)
            p[v] += 1
            out[tuple(p)] += t
        data = out
    return data


def cas(n):
    return n * (n + 2)


def cas_pair(a, r, i, j):
    u = a[i] - 2 * r[i]
    v = a[j] - 2 * r[j]
    yield r, cas(a[i]) + cas(a[j]) + 2 * u * v
    for k, ell in ((i, j), (j, i)):
        if r[k] > 0 and r[ell] < a[ell]:
            b = list(r)
            b[k] -= 1
            b[ell] += 1
            yield tuple(b), 4 * r[k] * (a[ell] - r[ell])


@cache
def basis(a):
    mon = [x for x in product(*[range(v + 1) for v in a]) if sum(x) * 2 == sum(a)]
    states = [contract(g, len(a)) for g in patterns(a)]
    assert len(states) == spins(a)[0]
    w = np.array([1 / prod(comb(v, r) for v, r in zip(a, e)) for e in mon])
    W = w**0.5
    p = np.array([[s[e] for e in mon] for s in states]).T
    Q, R = np.linalg.qr(p * W[:, None])
    assert np.min(np.abs(np.diag(R))) > 1e-9
    return Q, W, mon


@cache
def spectrum(a, i, j):
    Q, W, mon = basis(a)
    ids = {e: t for t, e in enumerate(mon)}
    B = np.zeros((len(mon), len(mon)))
    for k, e in enumerate(mon):
        for f, t in cas_pair(a, e, i, j):
            B[ids[f], k] += t
    z = Q.T @ (B * W[:, None] / W[None, :]) @ Q
    val, V = np.linalg.eigh(z)
    other = tuple(x for k, x in enumerate(a) if k not in (i, j))
    ell = sorted(
        [
            e
            for d in range(abs(a[i] - a[j]), a[i] + a[j] + 1, 2)
            for e in [d] * spins(other)[d]
        ]
    )
    assert max(abs(val - np.array([cas(c) for c in ell]))) < 1.0e-8
    return ell, V


@cache
def shrink(raw):
    _, a, i, j, s, t = decode(18 * raw)
    ell, V = spectrum(a, i, j)
    v, w = a[i], a[j]
    p = 2 * (v + 1 + s) * (w + 1 + t)
    vals = np.array([p - s * t * (cas(k) - cas(v) - cas(w)) for k in ell])
    assert min(vals) >= 0 and max(vals) > 0, (a, i, j, s, t, ell, vals)
    z = np.ceil(10**6 * (vals / vals.max()) ** 0.5) / 10**6
    return (V * z) @ V.T
