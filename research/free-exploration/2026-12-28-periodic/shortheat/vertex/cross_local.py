"""An independent map on the kernel of the raising operator.
No recoupling norm formula is used to calculate the matrix of T* T.
"""

from itertools import product
from math import factorial, gcd, prod, isqrt
from functools import cache
from flint import fmpz_mat as Z, fmpq_mat as R, fmpq as Q


def need(test, *where):
    if not test:
        raise ArithmeticError(where)


@cache
def identity(n):
    return Z(n, n, [int(i == j) for i in range(n) for j in range(n)])


@cache
def tensors(a):
    q = sum(a) // 2
    zero = []
    one = []
    for r in product(*(range(n + 1) for n in a)):
        if sum(r) == q:
            zero.append(r)
        if sum(r) == q - 1:
            one.append(r)
    return zero, {r: i for i, r in enumerate(one)}


@cache
def weights(a):
    return [
        prod(factorial(r) * factorial(n - r) for n, r in zip(a, t))
        for t in tensors(a)[0]
    ]


@cache
def top(a):
    zero, one = tensors(a)
    C = Z(len(one), len(zero))
    for i, x in enumerate(zero):
        for j, n in enumerate(x):
            if n:
                v = list(x)
                v[j] -= 1
                C[one[tuple(v)], i] = n
    P, d = C.nullspace()
    need(d > 0 and C.rank() + d == len(zero), "nullity")
    L = []
    for j in range(d):
        t = [int(P[i, j]) for i in range(len(zero))]
        z = gcd(*t)
        L.append([v // z for v in t])
    B = Z(L).transpose()
    need((C * B).is_zero() and B.rank() == d, "kernel")
    H = form(a, B)
    return B, H


def form(a, B):
    w = weights(a)
    G = Z(
        B.nrows(),
        B.ncols(),
        [v * w[i] for i, row in enumerate(B.tolist()) for v in row],
    )
    return B.transpose() * G


def leg(a, k, s, v):
    if s > 0:
        return k + v, 1
    # The two derivatives with epsilon contraction.
    return (k, a - k) if v else (k - 1, -k)


@cache
def polar(raw):
    h, t = divmod(raw, 2)
    h, s = divmod(h, 2)
    h, j = divmod(h, 6)
    h, i = divmod(h, 6)
    a = tuple(map(int, str(h)))
    s = 2 * s - 1
    t = 2 * t - 1
    b = list(a)
    b[i] += s
    b[j] += t
    b = tuple(b)
    B, H = top(a)
    incoming = tensors(a)[0]
    out = {e: k for k, e in enumerate(tensors(b)[0])}
    T = Z(len(out), len(incoming))
    for k, e in enumerate(incoming):
        for v in range(2):
            p = list(e)
            p[i], x = leg(a[i], e[i], s, v)
            p[j], y = leg(a[j], e[j], t, 1 - v)
            if x * y:
                T[out[tuple(p)], k] += (-1) ** v * x * y
    H2 = form(b, T * B)
    factor = Q(factorial(a[i]) * factorial(a[j]), factorial(b[i]) * factorial(b[j]))
    if s < 0:
        factor /= a[i] * (a[i] + 1)
    if t < 0:
        factor /= a[j] * (a[j] + 1)
    T2 = R(H).solve(R(H2)) * factor
    # Obtain possible eigenvalues from the physical map, via the rational
    # roots of its characteristic polynomial on the singlet space.
    values = T2.charpoly().roots()
    need(
        sum(n for t, n in values) == B.ncols() and min(y for y, n in values) >= 0,
        "roots",
        a,
        i,
        j,
        s,
        t,
    )
    largest = max(u for u, n in values)
    need(largest > 0)
    d = B.ncols()
    unit = R(identity(d))
    S = R(d, d)
    for u, n in values:
        P = unit
        for y, k in values:
            if y != u:
                P = P * (T2 - y * unit) / (u - y)
        need(P.rank() == n and (T2 - u * unit) * P == R(d, d), "eig")
        ratio = u / largest
        coeff = 1 + isqrt((int(ratio.p) * 10**12 - 1) // int(ratio.q)) if u else 0
        need(coeff <= 10**6 and coeff**2 >= 10**12 * ratio)
        S += Q(coeff, 10**6) * P
    need((R(H) * S).transpose() == R(H) * S)
    return a, H, S


def compare(path):
    from polars import site, basis

    used = set()
    with open(path, "rb") as f:
        for row in f:
            used.update(int(x) // 18 for x in row.split()[3:])
    count = 0
    for raw in sorted(used):
        word = tuple(map(int, str(raw // 144)))
        B, H = top(word)
        if H.nrows() == 1:
            continue
        a, H2, M = polar(raw)
        A, d = site(raw)
        P, _, mon, G = basis(a)
        need(mon == tensors(a)[0])
        S = B.transpose() * P
        X = R(B.transpose() * B).solve(R(S))
        need(R(B) * X == R(P) and X * R(A) == d * M * X, "consistency", raw)
        count += 1
    print(
        "direct raising-kernel contractions",
        count,
        "all key types",
        len(used),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    compare(sys.argv[1])
