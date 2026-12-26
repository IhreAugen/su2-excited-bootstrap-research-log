"""Conditional two-link path correlation at r <= 1 by rational residuals.

The radial ground vector and two resolvent columns use U_n(t), Chebyshev
polynomials of the second kind, orthonormal for normalized Haar half trace.
The answers concern particular test functions. They bound maximal correlation
from below. No external numerical spectra or fit coefficients are needed.
"""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'2026-12-25-local-gap'))
from geometry import ROOT, sides, touching

N = 18
PREC = 10**36


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def ceil_root(a):
    k = isqrt((a.numerator*PREC**2)//a.denominator)
    result = Q(k + int(k*k*a.denominator < a.numerator*PREC**2), PREC)
    check(result**2 >= a and (result == 0 or (result-Q(1, PREC))**2 < a), 'square root direction')
    return result


def round_grid(a):
    return Q(round(a*PREC), PREC)


def vectors_add(a, b, factor=1):
    v = [Q()]*max(len(a), len(b))
    for j, c in enumerate(a):
        v[j] += c
    for j, c in enumerate(b):
        v[j] += factor*c
    return v


def multiply_t(v):
    w = [Q()]*(len(v)+1)
    for n, a in enumerate(v):
        w[n+1] += a/2
        if n:
            w[n-1] += a/2
    return w


def derivative(v):
    w = [Q()]*len(v)
    for n, a in enumerate(v):
        for j in range(n-1, -1, -2):
            w[j] += 2*(j+1)*a
    return w


def inner(v, w, s=0):
    weighted = vectors_add(w, multiply_t(w), s)
    return sum(a*b for a, b in zip(v, weighted))


def action(v, r, s=0, energy=0):
    h = [a*(Q(n*(n+2), 2)+Q(3*s*s, 4)-energy) for n, a in enumerate(v)]
    h = vectors_add(h, multiply_t(v), -r)
    if s:
        dv = derivative(v)
        h = vectors_add(h, vectors_add(multiply_t(dv), dv, -s), Q(1, 2))
    return h


def ground_trial(r, N):
    """Solve the truncated scalar Schur equation, then certify in full space."""
    lo, hi = -PREC, 0
    while hi-lo > 1:
        i = (hi+lo)//2
        z = Q(i, PREC)
        tail = Q()
        for n in range(N, 0, -1):
            den = Q(n*(n+2), 2)-z-tail
            check(den > 0, 'scalar pivot')
            tail = r*r/4/den
        if -z-tail > 0:
            lo = i
        else:
            hi = i
    z = Q(hi, PREC)
    ratios = []
    q = Q()
    for n in range(N, 0, -1):
        q = r/(n*(n+2)-2*z-r*q)
        ratios.append(q)
    v = [Q(1)]
    for ratio in reversed(ratios):
        v.append(round_grid(v[-1]*ratio))
    err = action(v, r, energy=z)
    delta = ceil_root(inner(err, err)/inner(v, v))
    check(z <= 0 and delta < Q(1, 4), 'scalar spectral enclosure')
    return z, v, delta


def column(v, r, s, z):
    """Solve a finite linear system by row elimination. No truncation in residual."""
    n = len(v)
    basis = [[Q(int(i == j)) for j in range(n)] for i in range(n)]
    columns = [action(w, r, s, z)[:n] for w in basis]
    M = [list(row)+[b] for row, b in zip(zip(*columns), v)]
    for j in range(n):
        check(M[j][j], 'column pivot')
        for k in range(j+1, n):
            if M[k][j]:
                ratio = M[k][j]/M[j][j]
                for a in range(j, n+1):
                    M[k][a] -= ratio*M[j][a]
    w = [Q()]*n
    for j in range(n-1, -1, -1):
        w[j] = (M[j][-1]-sum(M[j][k]*w[k] for k in range(j+1, n)))/M[j][j]
    return list(map(round_grid, w))


def susceptibility(v, r, s, z, delta):
    w = column(v, r, s, z)
    residual = vectors_add(v, action(w, r, s, z), -1)
    eta = ceil_root(inner(residual, residual, s)/inner(v, v))
    estimate = inner(v, w, s)/inner(v, v)
    error = 6*eta+32*delta+32*delta/(Q(1, 2)-z)
    check(estimate > error, 'resolvent interval')
    return estimate-error, estimate+error, eta


def outward(lo, hi, digits=14):
    d = 10**digits
    a = (lo*d).__floor__()
    b = (hi*d).__ceil__()
    check(Q(a, d) <= lo <= hi <= Q(b, d), 'outward rounding')
    def show(n):
        return ('-' if n < 0 else '')+str(abs(n)//d)+'.'+str(abs(n)%d).zfill(digits)
    return '['+show(a)+', '+show(b)+']'


def witness(r, N=N, verbose=True):
    r = Q(r)
    check(0 <= r <= 1, 'range of vector-sector lower bound')
    z, v, delta = ground_trial(r, N)
    check(Q(1, 4)*(Q(7, 4)-Q(1, 4)) >= Q(3, 16), 'vector Schur')
    x = inner(multiply_t(v), v)/inner(v, v)
    dx = 4*delta/(Q(1, 2)-z)
    lp, up, ep = susceptibility(v, r, 1, z, delta)
    lm, um, em = susceptibility(v, r, -1, z, delta)
    low, high = (lp-um)/(lp+um), (up-lm)/(up+lm)
    if verbose:
        print('r', r, 'order', N, 'ground', outward(z-delta, z+delta))
        print('  residuals <=', *[str(int(a*PREC))+'e-36' for a in (delta, ep, em)])
        print('  equal time', outward(x-dx, x+dx))
        print('  D+', outward(lp, up), 'D-', outward(lm, um))
        print('  time mean', outward(low, high), '12 times', outward(12*low, 12*high))
    return x-dx, x+dx, low, high


def private_staples():
    """A private boundary edge lets us prescribe each of the six fields."""
    for a, b in combinations(sides(ROOT), 2):
        faces = [p for e in (a, b) for p in sorted(set(touching(e))-{ROOT})]
        check(len(set(faces)) == 6, 'six separate fields')
        private = [set(sides(p))-set.union(*(set(sides(q)) for q in [ROOT]+faces if q != p))
                   for p in faces]
        check(all(private), 'missing private edge')
        e = [min(group) for group in private]
        check(len(set(e)) == 6, 'shared private edge')
        print('pair', a, b, 'private counts', *(len(group) for group in private))


if __name__ == '__main__':
    private_staples()
    for r in (0, Q(1, 10), Q(1, 8), Q(1, 6), Q(2, 9), Q(1, 4), Q(1, 2), 1):
        a, b, c, d = witness(r)
        if r == 0:
            check(a == b == 0 and c <= 0 <= d, 'zero-coupling reference')
        if r == 1:
            check(a > Q(1, 12) and c > Q(1, 12), 'direct row-sum refutation')
