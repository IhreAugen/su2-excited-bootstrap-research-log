"""Rational angle-square certificate and sums over planar dual paths."""
from fractions import Fraction as F
from math import factorial


def check(ok):
    if not ok:
        raise ArithmeticError("plane estimate")


def angle():
    # (g'-g^2-17+q*(y-y^3/6))*(1+a*y)^2 / y
    a, q = F(19,10), F(1360,19)
    terms = (q-34*a, 2*q*a-289-17*a*a, q*(a*a-F(1,6)), -q*a/3, -q*a*a/6)
    lower = (F(69,10), -79, 246, -46, -44)
    check(all(x >= y for x, y in zip(terms, lower)))
    print("coefficients", *terms)
    cuts = [F(0), F(1,4), F(1,2), F(1), F(5,4), F(8,5)]
    for x, y in zip(cuts, cuts[1:]):
        v = 246-46*y-44*y*y
        check(v > 0)
        if x:
            check(2*v*x >= 79 and F(69,10)-79*x+v*x*x > 0)
        else:
            check(4*v*F(69,10) > 79**2)
        print("angle interval", x, y, "quadratic", v)
    check(F(19,1440)*q == F(17,18))
    return F(19,1440)*(17-1)


def costs(c):
    t = F(1,18)
    check(2*t*F(19,40)/4 == F(19,1440))
    delete = F(6,100)*(1-t)
    s = 2+delete-t
    d = delete-2*t*F(23373,100000)+c
    g, u = F(24,100), F(576,100)
    check(s >= 2 and d >= g and 3*2-g == u)
    print("single rotor", c, "active face", s, "horizontal face", d, "rates", u, g)
    return g, u


def contours(g, u):
    lower = 16*(F(1,5)-F(1,3*5**3))-4*F(1,239)
    check(lower > F(314,100))
    h, a = F(157,100), F(6,1000)
    s = sum(h**(2*j+1)*(4*u-1)**j/factorial(2*j+1) for j in range(10))
    check(a*s > 1 and F(9,4)**2 > 5)
    print("hitting transform below", a, "product floor x 1e6", int(a*s*10**6))
    for v, top in [(g, F(92,100)), (g-F(1,100), F(96,100))]:
        b = 9*a+F(9,4)*a*a
        q = 2*(a+2*b/v)
        check(q < top)
        print("vertical test", v, "step mass", q, "upper", top)
    q = F(92,100)
    m = 400
    j = m//2
    tail = 2*q**j*(j/(1-q)+q/(1-q)**2)
    check(tail < F(1,64))
    print("central width", m, "short-path tail x 1e9 (ceiling)", int(tail*10**9)+1)


if __name__ == "__main__":
    contours(*costs(angle()))
