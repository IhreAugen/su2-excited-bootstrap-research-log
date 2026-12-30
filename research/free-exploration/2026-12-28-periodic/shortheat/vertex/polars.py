"""Rational singlet bases and the positive polar factor at each vertex."""

from collections import Counter
from functools import cache, lru_cache
from math import factorial, isqrt, prod
from itertools import product
from flint import fmpz_mat as Z, fmpq_mat as R

UNIT = 10**6


def require(ok, *data):
    if not ok:
        raise ArithmeticError(data)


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
def eye(d):
    return Z([[int(i == j) for j in range(d)] for i in range(d)])


@cache
def basis(a):
    mon = [x for x in product(*[range(v + 1) for v in a]) if sum(x) * 2 == sum(a)]
    states = [contract(g, len(a)) for g in patterns(a)]
    require(len(states) == spins(a)[0] and states, "basis dimension", a)
    weight = [prod(factorial(v - r) * factorial(r) for v, r in zip(a, e)) for e in mon]
    p = Z([[s[e] for s in states] for e in mon])
    pt = Z([[s[e] * w for e, w in zip(mon, weight)] for s in states])
    gram = pt * p
    require(gram.det() > 0, "basis rank", a)
    return p, pt, mon, gram


@cache
def projectors(a, i, j):
    p, pt, mon, gram = basis(a)
    ids = {e: t for t, e in enumerate(mon)}
    B = Z(len(mon), len(mon))
    for k, e in enumerate(mon):
        for f, t in cas_pair(a, e, i, j):
            B[ids[f], k] += t
    A = R(gram).solve(R(pt * B * p))
    require(
        R(B * p) == R(p) * A and R(gram) * A == A.transpose() * R(gram),
        "invariance",
        a,
        i,
        j,
    )
    other = tuple(x for k, x in enumerate(a) if k not in (i, j))
    t = spins(other)
    choices = [r for r in range(abs(a[i] - a[j]), a[i] + a[j] + 1, 2) if t[r]]
    unit = R(eye(gram.nrows()))
    resolved = R(gram.nrows(), gram.ncols())
    result = {}
    for k in choices:
        V = unit
        for u in choices:
            if u != k:
                V = V * (A - cas(u) * unit) / (cas(k) - cas(u))
        require(
            V * V == V and A * V == cas(k) * V and V.rank() == t[k],
            "projector",
            a,
            i,
            j,
            k,
        )
        result[k] = V
        resolved += V
    require(resolved == unit, "resolution")
    return result


@cache
def site(raw):
    if raw < 0:
        return eye(-raw), 1
    _, a, i, j, s, t = decode(18 * raw)
    require(
        0 <= i < j < len(a) and len(a) <= 6 and tuple(sorted(a)) == a and min(a) > 0,
        "leg",
        raw,
    )
    P = projectors(a, i, j)
    x, y = a[i], a[j]
    v = {
        k: 2 * (x + s + 1) * (y + t + 1) - s * t * (cas(k) - cas(x) - cas(y)) for k in P
    }
    d = max(v.values())
    require(d > 0 and min(v.values()) >= 0, "CG", raw)
    T = R(spins(a)[0], spins(a)[0])
    for k, num in v.items():
        if not (abs(x + s - y - t) <= k <= x + s + y + t):
            require(num == 0, "forbidden channel")
        z = 1 + isqrt((UNIT**2 * num - 1) // d) if num else 0
        require(0 <= z <= UNIT and d * z * z >= UNIT**2 * num, "upper")
        T += z * P[k]
    H, r = (T / UNIT).numer_denom()
    require(r > 0)
    return H, int(r)


@cache
def flat(raw):
    mat, d = site(raw)
    return tuple(tuple(int(x) for x in row) for row in mat.tolist()), d


def kron(A, B):
    return tuple(tuple(x * y for x in a for y in b) for a in A for b in B)


@lru_cache(8000)
def tensors(key):
    if len(key) == 1:
        return flat(key[0])
    a, d = tensors(key[:-1])
    b, e = flat(key[-1])
    return kron(a, b), d * e


@lru_cache(28000)
def penalty(key):
    mat, d = tensors(key)
    return eye(len(mat)) * d - Z(mat), d
