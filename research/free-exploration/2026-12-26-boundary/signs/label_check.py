"""Check quaternion elimination and symmetric slots by exact small matrices."""
from fractions import Fraction as F
from itertools import product
from math import factorial, comb

ONE = (1, 0, 0, 0)
AXES = [tuple(int(i == j) for i in range(4)) for j in range(4)]
Q = [ONE, *AXES[1:], (1, 1, -1, -1), (1, -1, -1, 1), (0, 3, 4, 0)]


def check(ok, reason):
    if not ok:
        raise AssertionError(reason)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def scale(c, q):
    return tuple(c*x for x in q)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def conj(x):
    return (x[0], *(-a for a in x[1:]))


def mul(x, y):
    a, b, c, d = x
    w, i, j, k = y
    return (a*w-b*i-c*j-d*k, a*i+b*w+c*k-d*j,
            a*j-b*k+c*w+d*i, a*k+b*j-c*i+d*w)


def two_by_two(x):
    # Exact Gaussian integers as pairs. These matrices multiply in the
    # same order as mul.
    a, b, c, d = x
    return (((a, b), (c, d)), ((-c, d), (a, -b)))


def times(x, y):
    a, b = x
    c, d = y
    return (a*c-b*d, a*d+b*c)


def compressed_trace(slots):
    # Symmetric projector couples all bit strings of the same weight.
    k = len(slots)
    blocks = [[0, 0] for _ in range(k+1)]
    for row, col in product(range(1 << k), repeat=2):
        if row.bit_count() != col.bit_count():
            continue
        z = (1, 0)
        for j, t in enumerate(slots):
            z = times(z, t[(row >> j) & 1][(col >> j) & 1])
        index = row.bit_count()
        blocks[index] = add(blocks[index], z)
    # Weight j and k-j are complex conjugates. Each separate block
    # can have an imaginary trace (already on a single slot).
    for j, (u, v) in enumerate(blocks):
        check((u, -v) == tuple(blocks[k-j]), 'conjugate weights')
    check(sum(F(v, comb(k, j)) for j, (_, v) in enumerate(blocks)) == 0,
          'imaginary trace')
    return sum(F(u, comb(k, j)) for j, (u, _) in enumerate(blocks))


def character(z, k):
    # Eigenvalues x +/- i|vector part|, evaluated by the binomial formula.
    return sum(comb(k+1, 2*j+1)*z[0]**(k-2*j)*(-dot(z[1:], z[1:]))**j
               for j in range(k//2+1))


def mixed(xs):
    # Polarisation by subset sums, with no matrix calculation.
    value, k = 0, len(xs)
    for mask in range(1 << k):
        z = (0, 0, 0, 0)
        for j, x in enumerate(xs):
            if (mask >> j) & 1:
                z = add(z, x)
        value += (-1)**(k-mask.bit_count())*character(z, k)
    return F(value, factorial(k))


def slot_test():
    for x, y in product(Q, repeat=2):
        a, b, c = map(two_by_two, [x, y, mul(x, y)])
        for i, j in product(range(2), repeat=2):
            check(add(times(a[i][0], b[0][j]), times(a[i][1], b[1][j])) == c[i][j],
                  'order')
    for k in range(1, 8):
        values = []
        for shift in range(3):
            xs = [mul(conj(Q[4+shift]), Q[(2*j+shift+4) % len(Q)])
                  for j in range(k)]
            t = compressed_trace([two_by_two(x) for x in xs])
            check(t == mixed(xs), ('polarisation', k, shift))
            values.append(t)
        print('slots', k, 'polarised traces', *values)


def cells():
    units = Q[:4]+[scale(F(1, 2), q) for q in Q[4:6]]
    cases = 0
    for u, v in product(units, repeat=2):
        # Fix two noncommuting transports and vary the other two.
        a = [units[2], u, units[4], units[3]]
        b = [units[5], units[1], v, units[4]]
        x = [units[5], units[1], units[0], units[2]]
        hol_a, hol_b, total = ONE, ONE, (0, 0, 0, 0)
        for j in range(4):
            y = add(x[j], mul(mul(a[j], x[(j+1) % 4]), conj(b[j])))
            total = add(total, scale((-1)**j, mul(mul(hol_a, y), conj(hol_b))))
            hol_a, hol_b = mul(hol_a, a[j]), mul(hol_b, b[j])
        check(total == add(x[0], scale(-1, mul(mul(hol_a, x[0]), conj(hol_b)))),
              'telescope')
        # Independent isotropic edge noises produce 4 I before left inversion.
        cols = [mul(mul(hol_a, e), conj(hol_b)) for e in AXES]
        check(all(dot(cols[i], cols[j]) == int(i == j)
                  for i, j in product(range(4), repeat=2)), 'isometry')
        check(dot(total, total) >= (hol_a[0]-hol_b[0])**2, 'real-part bound')
        cases += 1
    print('quaternion cells', cases)


if __name__ == '__main__':
    slot_test()
    cells()
