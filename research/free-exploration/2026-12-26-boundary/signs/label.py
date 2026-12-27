"""Exact real-coordinate checks of the odd-harmonic label test."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod

ZERO = (0, 0, 0, 0)


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def shift(m, i, shift_by):
    return m[:i]+(m[i]+shift_by,)+m[i+1:]


def harmonics(kmax, two_w):
    # (k+1) H_k for fixed w. Use 2w integral.
    check(sum(c*c for c in two_w) == 4, 'unit')
    prior, current = {}, {ZERO: 1}
    yield current
    for k in range(kmax):
        nxt = defaultdict(int)
        for m, v in current.items():
            for i, c in enumerate(two_w):
                nxt[shift(m, i, 1)] += v*c
        for m, v in prior.items():
            for i in range(4):
                nxt[shift(m, i, 2)] -= v
        prior, current = current, {m: v for m, v in nxt.items() if v}
        yield current


def laplacian(p):
    terms = defaultdict(int)
    for m, v in p.items():
        for i, d in enumerate(m):
            if d >= 2:
                terms[shift(m, i, -2)] += v*d*(d-1)
    return {m: v for m, v in terms.items() if v}


def gaussian(p, centre, variance):
    # Normal moments by integration by parts, separate from the Laplacian.
    degree = max(map(sum, p))
    moments = []
    for x in centre:
        a = [1, x]
        for j in range(1, degree):
            a.append(x*a[-1]+j*variance*a[-2])
        moments.append(a)
    return sum(c*prod(a[d] for a, d in zip(moments, m)) for m, c in p.items())


def noise_check():
    points = [(1, -1, 1, -1), (2, 0, 0, 0)]
    centre = (2, 5, -3, 1)
    total = 0
    for direction in points:
        counts = []
        for k, p in enumerate(harmonics(15, direction)):
            check(all(sum(m) == k for m in p) and not laplacian(p), ('degree', k))
            check(gaussian(p, direction, 0) == (k+1)*2**k, 'pole')
            ref = gaussian(p, centre, 0)
            for variance in [1, 17, 1024]:
                check(gaussian(p, centre, variance) == ref, ('noise', k))
                total += 1
            counts.append(len(p))
        print('twice pole', *direction, 'monomials', *counts)
    print('Gaussian means compared', total)


def eigenvalue(j):
    return F(j*(j+2), 4)


def support():
    cases = 0
    for k in range(1, 34, 2):
        for r, l in product(range(k+1), range(33)):
            loss = eigenvalue(r)-eigenvalue(max(0, r-l))
            rise = eigenvalue(r+l)-eigenvalue(r)
            check(loss <= F((k+1)*l, 2), 'loss')
            check(max(loss, rise) <= F(l*(2*k+l+2), 4), 'telescoping')
            cases += 1
    print('partial slot estimates', cases)
    for j in range(8, 128):
        check(eigenvalue(j)-8 >= F(j*j, 8), 'factorial step')
    for a, rho in [(F(0), F(3, 4)), (F(1, 4), F(1, 8)), (F(33, 100), F(1, 200))]:
        b = (1-a-rho)/4
        check(2*b > a and 1-2*a-2*b > rho, 'budget')
        print('a', a, 'rho', rho, 'b', b,
              'update margin', 2*b-a, 'test margin', 1-2*a-2*b-rho)


if __name__ == '__main__':
    noise_check()
    support()
