"""Full-rotor comparison for two square faces sharing a link.

All energies here include the constant magnetic shift. The certification
uses rational inertia at a lower or upper endpoint, no floating spectra.
"""
from fractions import Fraction as Q

N = 32
SCALE = 128


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def hopping_square(n, ell):
    return Q((n-ell+1)*(n+ell+2), 4*(n+1)*(n+2))


def inertia(A, ell, r, y, lower, N=N):
    """Negative pivots. lower=True includes the adverse tail Schur term."""
    tail = Q(A*(N+1)*(N+3), 4)
    require(tail > y, 'trial threshold above free tail')
    negatives = 0
    pivot = None
    for n in range(ell, N+1):
        diagonal = Q(A*n*(n+2), 4)+r-y
        if n == N and lower:
            diagonal -= r*r*hopping_square(n, ell)/(tail-y)
        if pivot is not None:
            diagonal -= r*r*hopping_square(n-1, ell)/pivot
        if diagonal == 0:
            return None
        negatives += int(diagonal < 0)
        pivot = diagonal
    return negatives


def threshold(A, ell, r, index, lower, N=N):
    """Find and verify a nonsingular threshold. Index is zero based."""
    lo = -1
    hi = (2*int(r)+16)*SCALE+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        y = Q(mid, SCALE)
        count = inertia(A, ell, r, y, lower, N)
        if count is None:
            count = inertia(A, ell, r, y+Q(1, SCALE*1009), lower, N)
            require(count is not None, 'unresolved zero pivot')
        if count <= index:
            lo = mid
        else:
            hi = mid
    for offset in range(8):
        y = Q(lo-offset if lower else hi+offset, SCALE)
        count = inertia(A, ell, r, y, lower, N)
        if count is not None and ((count <= index) == lower):
            return y
    raise ArithmeticError('search bracket or pivot')


def certify(left, right, N=N):
    require(0 <= left <= right, 'endpoints')
    a = threshold(3, 0, left, 0, True, N)
    b = threshold(3, 0, left, 1, True, N)
    c = threshold(3, 1, left, 0, True, N)
    d = threshold(4, 0, right, 0, False, N)
    gap = min(a+b, 2*c)-2*d
    return [left, right, a, b, c, d, gap]


if __name__ == '__main__':
    rows = [certify(Q(i, 2), Q(i+1, 2)) for i in range(200)]
    print(min(rows, key=lambda row: row[-1]))
    for r in (0,1,4,16,64,100,400):
        print(r, certify(Q(r), Q(r)))
