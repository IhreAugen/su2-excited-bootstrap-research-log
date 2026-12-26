"""Infrared bound on the conditioned transverse sheet, exact checks and examples.

Each square-root witness is rounded outward.  pi is enclosed with the alternating
series of the Machin identity.  The all-size comparison is in the proof.
"""
from fractions import Fraction as Q
from math import isqrt

GRID = 10**22


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def ceildiv(a, b):
    return -((-a)//b)


def sqrt_bounds(x):
    n = isqrt((x.numerator*GRID*GRID)//x.denominator)
    lo, hi = Q(n, GRID), Q(n+1, GRID)
    require(lo*lo <= x < hi*hi, 'root')
    return lo, hi


def atan_bounds(n):
    terms = [Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(21)]
    return sum(terms[:-1]), sum(terms)


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    require(Q('3.14') < lo < hi < Q(22, 7), 'Machin bounds')
    return lo, hi


def sin_lower(x):
    """Argument in [0, pi/2], end the alternating series with a negative term."""
    t = x
    total = t
    for j in range(1, 16):
        t *= -x*x/(2*j*(2*j+1))
        total += t
    return Q((total*GRID).__floor__(), GRID)


def elementary():
    pi, _ = pi_bounds()
    # f(t)=t/sin(pi*t), with its continuous value at zero.
    samples = [Q(319, 1000), Q(327, 1000), Q(354, 1000), Q(406, 1000), Q(1, 2)]
    require(1/pi < samples[0], 'endpoint')
    for k in (1, 2, 3):
        t = Q(k, 8)
        require(t/sin_lower(t*pi) < samples[k], 'convex trapezoid')
    integral = (samples[0]+2*sum(samples[1:-1])+samples[-1])/4
    require(integral < Q(3, 4) and Q(5, 7)**2 > Q(1, 2), 'shell')
    bound = Q(19, 21)*Q(3, 4)
    require(Q(3, 2)*bound**2 < Q(5, 6)**2, 'uniform magnetization')
    print('4*integral f <=', integral, '< 3/4; I_L <', bound)
    print('r=1: magnetization squared > 1/6; conditional gap < 9/(2 L^2)')
    print('all r >', Q(3, 2)*bound**2, 'give a positive ordering bound')


def discrete(L):
    pi, _ = pi_bounds()
    m = L//2
    require(2*m == L and L >= 6, 'even torus')
    weights = [1]+[2]*(m-1)+[1]
    squares = [(int(GRID*sin_lower(pi*i/L)))**2 for i in range(m+1)]
    total = 0
    shell = [0]*(m+1)
    for i, a in enumerate(squares):
        for j, b in enumerate(squares):
            if i == j == 0:
                continue
            w = weights[i]*weights[j]
            # 1/sqrt(epsilon) <= GRID/(2 floor(sqrt(a+b))).
            total += w*ceildiv(GRID*GRID, 2*isqrt(a+b))
            shell[max(i,j)] += w
    require(shell[1:] == [8*i for i in range(1,m)]+[2*L-1], 'shell count')
    I = Q(total, GRID*L*L)
    mu = 1-sqrt_bounds(Q(3, 2))[1]*I
    gap = Q(3, 4)/(mu*L*L)
    require(mu > Q(1, 6), 'sum rule')
    return I, mu, gap


def dec(x, up=False, digits=10):
    d = 10**digits
    i = (x*d).__ceil__() if up else (x*d).__floor__()
    return ('-' if i < 0 else '')+str(abs(i)//d)+'.'+str(abs(i)%d).zfill(digits)


def table():
    elementary()
    print('L | I_L upper | mu lower | conditional gap upper | two quarter-strips rho lower')
    for L in (6, 8, 12, 16, 32, 64, 128, 256, 512):
        I, mu, gap = discrete(L)
        if L % 4 == 0:
            # Var of nonzero modes in the normalized strip average, one component.
            # epsilon_min >= 16/L^2, strip size L^2/4.
            err = sqrt_bounds(Q(3, 32))[1]*3/(4*L)
            rho = max(0, (mu/4-err)/(mu/4+err))
            cross = dec(rho)
        else:
            cross = '-'
        print(L, dec(I, True), dec(mu), dec(gap, True), cross, sep=' | ')


if __name__ == '__main__':
    table()
