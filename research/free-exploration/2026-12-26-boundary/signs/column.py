"""Rational renewal and one-link spectral checks; no Monte Carlo input."""
from fractions import Fraction as Q
from math import factorial


def need(ok):
    if not ok:
        raise ArithmeticError("column certificate")


def sinh_lower(x):
    return sum(x**j/factorial(j) for j in range(1,24,2))


def main():
    h=Q(2211,1000)
    # Jacobi diagonal, with the sole outgoing edge bounded by -2 at each end.
    p=h+Q(7*9,4)-2
    need(p>0)
    for j in reversed(range(7)):
        p=h+Q(j*(j+2),4)-4/p
        need(p>0)
        print("pivot",j,"floor ppm",p*10**6//1)
    a0=Q(3297,1000)
    alpha=Q(104,1000)
    need(a0 < 2*sum(Q(1,2**j*factorial(j)) for j in range(9)))
    z=Q(3431,1000)
    need(9<z**2<4*(a0-alpha)-1)
    # phi decreases, pi > 3.14; check at the lower z.
    upper=a0*z/sinh_lower(Q(157,100)*z)
    need(upper < alpha and (a0-alpha)/a0>Q(24,25))
    print("renewal test upper ppm",-((-upper*10**6)//1))
    print("total exponent",h+4-a0+alpha)
    need((h+4-a0+alpha)*Q(33,100)<1)


if __name__=='__main__':
    main()
