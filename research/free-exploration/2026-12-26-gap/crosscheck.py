"""Checks separate from coefficient generation and from LDL pivot evaluation."""
from fractions import Fraction as Q
import csv
from pathlib import Path
from math import comb

HERE = Path(__file__).resolve().parent


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def variations(A, ell, r, y, lower):
    """Sturm changes of leading minors, using unnormalized Gegenbauer recurrence."""
    dets = [Q(1)]
    for k in range(33-ell):
        n = k+ell
        forward = Q(k+1, 2*(k+ell+1))
        back = 1-Q(k+2, 2*(k+ell+2))
        diag = Q(A*((n+1)**2-1), 4)+r-y
        if n == 32 and lower:
            tail = Q(A*(34**2-1), 4)
            check(tail > y, 'Schur direction')
            diag -= r*r*forward*back/(tail-y)
        dets.append(diag*dets[-1]-(last*dets[-2] if k else 0))
        last = r*r*forward*back
    check(all(dets), 'zero determinant')
    return sum(x*y < 0 for x, y in zip(dets, dets[1:]))


def check_table():
    with (HERE/'pair.csv').open() as f:
        rows = list(csv.reader(f))[1:]
    check(len(rows) == 207, 'row count')
    for i, row in enumerate(rows):
        l, r, a, b, c, d, g = map(Q, row)
        if i < 200:
            check(2*l == i and 2*r == i+1, 'interval cover')
        else:
            check(l == r, 'point')
        check(variations(3, 0, l, a, True) == 0, 'ground')
        check(variations(3, 0, l, b, True) <= 1, 'radial')
        check(variations(3, 1, l, c, True) == 0, 'angular')
        check(variations(4, 0, r, d, False) >= 1, 'trial')
        check(g == min(a+b, 2*c)-2*d and g >= 1, 'pair')
    print('leading-minor sign checks:', 4*len(rows))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def value(m, assignment, replace):
    result = 1
    for i, w in enumerate(m):
        q = (1, 0, 0, 0)
        for j, k in enumerate(w):
            x = replace.get((i, j), assignment[abs(k)])
            q = mul(q, x if k > 0 else (x[0], -x[1], -x[2], -x[3]))
        result *= q[0]
    return result


def casimir(m, assignment):
    """Differentiate each occurrence along exp(t i sigma/2) U, no Fierz rules."""
    from itertools import combinations
    places = [(i, j, abs(k)) for i, w in enumerate(m) for j, k in enumerate(w)]
    total = Q(3*len(places), 4)*value(m, assignment, {})
    for (i, j, e), (p, q, f) in combinations(places, 2):
        if e == f:
            for unit in ((0,1,0,0), (0,0,1,0), (0,0,0,1)):
                dx = mul(unit, assignment[e])
                total -= Q(1, 2)*value(m, assignment, {(i, j): dx, (p, q): dx})
    return total


def check_words():
    from clusters import haar
    from trace_algebra import key, energy, contractions, gamma, lift, product
    for n in range(1, 7):
        m = key(*([(1, 2, 3, 4)]*(2*n)))
        check(haar(m) == Q(comb(2*n, n), (n+1)*4**n), 'Catalan moments')
    for m in [key((1, 2, 1, 3)), key((1, 2, -1, 3)), key((1, 2), (1, 3)),
              key((1, 2), (-1, 3)), key((1,2,-3,1,4,-1,2), (3,2,-1))]:
        for offset in range(5):
            x = {}
            for k in range(1, 5):
                v = (k+offset, k*k+2, 1-2*offset)
                d = sum(t*t for t in v)
                x[k] = (Q(1-d, 1+d), *(Q(2*t, 1+d) for t in v))
            exact = energy(m)*value(m, x, {})
            exact += sum(a*value(w, x, {}) for w, a in contractions(m).items())
            check(exact == casimir(m, x), 'pointwise Casimir')
    p = key((1, 2, 3, 4))
    q = key((-1, 5, 6, 7))
    same = product(p, p)
    check(same[()] == Q(1, 4) and len(same) == 2, 'constant')
    check(gamma({p: 1}, {p: 1}) == {m: (int(not m)-a) for m, a in same.items()},
          'one face')
    mix = product(p, q)
    check({energy(m): a for m, a in mix.items()} == {Q(9, 2): Q(1, 4), Q(13, 2): 1},
          'shared edge')
    check(all(lift(m) for m in mix), 'nonempty')
    print('Haar Catalan moments through degree 12, 25 quaternion derivative tests and two fusions passed')


if __name__ == '__main__':
    check_table()
    check_words()
