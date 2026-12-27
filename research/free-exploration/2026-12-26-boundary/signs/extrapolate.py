"""Exact tests of the two-endpoint observation and the odd-degree extrapolation."""
from fractions import Fraction as F
from math import comb, prod, factorial


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


I = [[F(i == j) for j in range(4)] for i in range(4)]


def transpose(x):
    return [list(row) for row in zip(*x)]


def multiply(x, y):
    return [[sum(a*b for a, b in zip(row, column)) for column in transpose(y)] for row in x]


def add(x, y):
    return [[a+b for a, b in zip(rx, ry)] for rx, ry in zip(x, y)]


def scale(c, x):
    return [[c*a for a in row] for row in x]


def polar():
    # Use four equally spaced samples with independent axis sign patterns,
    # conjugating by a delocalised orthogonal change of basis.
    q = [[F((-1)**((i & j).bit_count()), 2) for j in range(4)] for i in range(4)]
    check(multiply(q, q) == I, 'basis')
    r = I[1:]+I[:1]  # an orthogonal, orientation-reversing map
    for negative in [(0, 0, 0, 0), (2, 2, 2, 2), (0, 1, 2, 0), (1, 2, 1, 2)]:
        def diagonal(f):
            return multiply(q, multiply([[f(i)*I[i][j] for j in range(4)] for i in range(4)], q))
        d = [1-F(j, 2) for j in negative]
        def stack(ts):
            # Normalise the inner product by embedding the columns divided by 2.
            return [row for a in ts for row in scale(F(1, 2), a)]
        a = stack([I]*4)
        b = stack([multiply(diagonal(lambda i: (-1)**(t < negative[i])), r)
                   for t in range(4)])
        check(multiply(transpose(a), b) == multiply(diagonal(lambda i: d[i]), r), 'factor')
        inverse = diagonal(lambda i: 1/(1+d[i]))
        m = multiply(inverse, add(transpose(a), multiply(r, transpose(b))))
        check(multiply(m, a) == I and multiply(m, b) == r, 'both sources')
        check(multiply(m, transpose(m)) == scale(2, inverse), 'noise')
        print('polar singular values', *d, 'trace', sum(2/(1+x) for x in d))


def h(l, z):
    # Unit quaternion pole 1. Evaluate the symmetric character by recurrence.
    a, b = F(0), F(1)
    for _ in range(l):
        a, b = b, 2*z[0]*b-sum(x*x for x in z)*a
    return b/(l+1)


def extrapolate(k, d):
    levels = list(range(k, k+2*d+1, 2))
    coeff = [prod(F(-j, l-j) for j in levels if l != j) for l in levels]
    tail = [sum(c*comb(l, j) for c, l in zip(coeff, levels)) for j in range(levels[-1]+1)]
    check(tail[:d+1] == [1]+[0]*d and tail[d+1], 'vanishing')
    check(sum(map(abs, coeff))*factorial(d) <= (k+2*d)**d, 'amplification')
    # A non-axis-aligned vector, a radial vector and the origin.
    for v in [(F(1, 3), 2, -4, 1), (3, 0, 0, 0), (0, 0, 0, 0)]:
        x = (v[0]+1, *v[1:])
        for l in levels:
            check(h(l, x) == sum(comb(l, j)*h(j, v) for j in range(l+1)), 'shift')
        p = sum(c*h(l, x) for c, l in zip(coeff, levels))
        check(p == 1+sum(tail[j]*h(j, v) for j in range(d+1, len(tail))), 'test')
        check(-p == sum(c*h(l, tuple(-u for u in x)) for c, l in zip(coeff, levels)), 'odd')
    print('first, last degrees', levels[0], levels[-1], 'cancelled', d,
          'weight l1', sum(map(abs, coeff)), 'next', tail[d+1])


if __name__ == '__main__':
    polar()
    for start, count in [(5, 1), (11, 2), (17, 4), (31, 7)]:
        extrapolate(start, count)
