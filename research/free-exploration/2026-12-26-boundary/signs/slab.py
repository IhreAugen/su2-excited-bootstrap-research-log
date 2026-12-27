"""Exact rational margins in SLAB.md. No lattice data or floating-point tests."""
from fractions import Fraction as F
from math import factorial, prod

STEP, T = F(1, 128), 2**33


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def exp_upper(x, n=14):
    """Upper bound the tail by its first term with a geometric ratio."""
    check(0 <= x < n+2, x)
    return sum(x**j/factorial(j) for j in range(n+1)) + (
        x**(n+1)/factorial(n+1)/(1-x/(n+2)))


def negative_exp(x):
    # e^.7 > 2, so e^-x <= 2^-floor(x/.7).
    check(sum(F(7, 10)**j/factorial(j) for j in range(4)) > 2, 'log 2')
    return F(1, 2**(x//F(7, 10)))


def chord(d):
    return d-d**3/24


def time_bonds(h):
    r = F(3, 8)
    cos_lower = 1-r*r/2
    check((1+2/r)**4 <= 2048, 'net')
    pi_lower = 16*(F(1, 5)-F(1, 3*5**3))-F(4, 239)
    check((pi_lower-1)/2 > F('1.07'), 'distance')
    v = chord(F(1))*cos_lower-4*h
    w = chord(F('1.07'))*cos_lower-3*h/8
    check(v > F('.85') and v*v > F('.72'), 'vacuum')
    check(w > F('.94') and 2*w*w-1 > F('.75'), 'midpoint')
    # Gaussian integral after rescaling, with sqrt(8*pi) < 11/2.
    check(exp_upper(h/8)*(2*F(11, 2)+8+F(11, 4)) < 32, 'diagonal')
    check(2**22 >= h**-3 and h*F(5, 2) < F('.72'), 'monotonicity')
    a = 2048 * negative_exp(F('.72')/h)
    b = 2**(17+11) * negative_exp(F('.75')/h)
    check(b < F(1, 4), 'unit capacity')
    column = (T+1)*(a+b)/h
    check(column < F(1, 2**64), 'vertical')
    print('projections', v, w, 'column upper x 2^64', column*2**64)


def paired_response(h):
    # log(8/7) <= 1/7 and pi < 22/7.
    check(3*h/32+F(22, 49) < F(1, 2), 'bridge')
    lower = 4*(F(1, 16)-(exp_upper(h)-1))
    check(lower > F(1, 5), 'pair projection')
    moment8 = prod(range(1, 9, 2))
    check((2*exp_upper(16*h))**8*moment8 < 5**8, 'L4 difference')
    check(moment8 < 11**2, 'independent normal coordinates')
    drift = 7*4
    cost = 2*(12*4//2)+13*drift//2
    check(exp_upper(cost*h) < 7, 'L4 likelihood ratio')
    denominator = 5*5*11*7
    check(denominator < 2048, 'joint weight')
    rate = F(1, 20**2*2*2048)
    check(rate > F(1, 2**21), 'activation rate')
    print('pair lower x 1000, floor', int(1000*lower),
          'Cauchy denominator coefficient', denominator, 'rate lower', rate)


def crossing(h):
    colours = (2+2*3)*4
    exponent = (F(T, colours)-h)/2**21-1
    check(negative_exp(exponent) < F(1, 2**64), 'horizontal')
    ratio = F(4*2*3, 2**(64//8))
    check(ratio < F(1, 8), 'contour cost')
    # General L >= 6: M >= (L-1)/2, floor(M/2) >= (L-3)/4.
    # With L = 6+x, the polynomial 2(L-1)^2-L^2 has positive coefficients.
    check(all(z > 0 for z in [2*5**2-6**2, 4*5-12, 2-1]), 'area')
    for length in range(6, 6+8):
        m = length//2
        check(4*m*(length-1) >= length**2, 'vertices')
        check(8*(m//2) >= length, 'prefix')
    print('colours', colours, 'horizontal exponent', exponent, 'dual ratio', ratio)


if __name__ == '__main__':
    time_bonds(STEP)
    paired_response(STEP)
    crossing(STEP)
