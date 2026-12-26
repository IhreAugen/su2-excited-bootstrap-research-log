"""Rational checks for the overlapping-block criteria and their time scales."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def fmt(x, upper=False, digits=10):
    n = 10**digits
    rounded = (x*n).__ceil__() if upper else (x*n).__floor__()
    return ('-' if rounded < 0 else '')+str(abs(rounded)//n)+'.'+str(abs(rounded)%n).zfill(digits)


def profile(m):
    w = [j*(m+1-j)*(2*(m+1)**2-3*j*(m+1-j)) for j in range(1, m+1)]
    square = sum(x*x for x in w)
    corr = [Q(sum(x*y for x,y in zip(w,w[k:])),square) for k in range(m)]
    eta = Q(sum(w)**2, m*square)
    return corr, eta


def threshold(d, m):
    """Variance on m^d centers -> lower bound for the full sum of projections."""
    corr, eta = profile(m)
    c = corr[1]
    alpha = c*((1+2*c)/3)**(d-1)
    loss = (1-c)*(1+2*c)**(d-1)
    check(0 < max(corr[2:]) <= alpha < 1, 'non-neighbor coefficient')
    # Evaluate the Fourier upper envelope at every vertex of the cube.
    values = [prod(1+2*c*t for t in v)-alpha*prod(1+2*t for t in v)
              for v in product([-1, 1], repeat=d)]
    check(max(values) == loss and values.count(loss) == d+1, 'corner majorant')
    return loss/eta**d, eta**d/alpha


def certificate(angles, m):
    g = prod(1-2*x for x in angles)
    need, multiple = threshold(len(angles), m)
    gamma = multiple*(g-need)
    check(gamma > 0 and all(0 <= x < Q(1,2) for x in angles), 'finite-size test')
    print('angles', [str(x) for x in angles], 'm', m, 'width', 2*m+1,
          'patch', g, 'threshold <=', fmt(need, True), 'auxiliary gap >=', fmt(gamma))
    return gamma


def exp_upper(x, n):
    check(0 <= x < n+2, 'Taylor ratio')
    return sum(x**j/factorial(j) for j in range(n+1))+x**(n+1)/factorial(n+1)/(1-x/(n+2))


def elementary_scale():
    # Testing spatial separation at r=1 on a time interval of length T.
    T = Q(1, 40)
    k = 12*T
    for b in (1, 2, 3, 4, 5, 8, 12, 20):
        d = b+1
        print('r=1 T=1/40 buffer', b, 'spatial HGR <=', (d+1)*k**d)
    # Spatial test, negative comparison with the temporal test.
    check(4*k**3 < Q(3, 20), 'one short bridge')
    # tanh(1/10)>1/12 follows from exp(1/5)>13/11.
    check(1+Q(1, 5) > Q(13, 11), 'short-time necessity')
    print('12 tanh(3 tau) < 1 requires 5 tau < 1/6')


def antipodal():
    """Sphere heat-kernel image formula. The estimates hold for all S <= 1/6."""
    S = Q(1, 6)
    # Relative image weights outside |n|=1 are < 10^-6.
    # n=2j+1, n^2 <= 9^j, exp(-8*pi^2/S) < exp(-400) < 2^-400.
    q = Q(9, 2**400)
    tail = 2*q/(1-q)
    check(tail < Q(1, 10**6), 'antipodal tail')
    # cos(pi/5) > .809, cos(2pi/5) > .309 from sqrt(5)>2.236
    check(Q(2236, 1000)**2 < 5, 'radical')
    for a, lower in [(Q(1, 5), Q(809, 1000)), (Q(2, 5), Q(309, 1000))]:
        v = a*(1-a)*S/2
        correction = S*(1-2*a)*Q(22, 7)/(2*(9-S/2))
        value = (1-v/2)*lower - correction - 3*tail
        check(value > (Q(78, 100) if a == Q(1, 5) else Q(28, 100)), 'first cosine')
        print('free cos lower alpha', a, fmt(value))
    # cos(4pi/5)<-.809, and the extra sine contribution is negative.
    check((1-2*Q(2, 5)*Q(3, 5)*S/2)*Q(809, 1000)-3*tail > Q(3, 4),
          'second cosine')
    # Energy loss for the imaginary vector; use the real component to improve it.
    diff = 2-2*Q(78, 100)-(2*Q(28, 100))**2
    den = 2*Q(7, 8)
    check(exp_upper(8*S, 10) < 4, 'tilt')
    lower = 1-4*diff/den
    check(lower > Q(7, 10), 'short-time obstruction')
    print('r=1, 5 tau <= 1/6: temporal HGR >=', lower, '>', Q(7, 10))


def examples():
    for d, ms in [(3,[6,8,10,12,16,20,24,32]), (4,[13,16,20,24,30,32,40,64])]:
        for m in ms:
            g, _ = threshold(d, m)
            print('dimension', d, 'm', m, 'threshold <=', fmt(g, True))
    certificate([Q(1, 5)]*3, 16)
    certificate([Q(1, 4)]*3, 24)
    certificate([Q(3, 20)]*4, 30)
    certificate([Q(1, 6)]*3+[Q(1, 16)], 32)


if __name__ == '__main__':
    examples()
    elementary_scale()
    antipodal()
