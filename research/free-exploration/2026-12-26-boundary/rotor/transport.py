"""Support certificates for the moving connection. Pure rational arithmetic."""
from fractions import Fraction as F
from math import factorial

# Each candidate is (rate, multiplier on gradient, score coefficient).
# Only the candidates are input. Minimization and rounding are done below.
CANDIDATES = (
    ("1/16", "70.681", ".06984"), ("1/8", "36.024", ".06837"),
    ("1/4", "18.711", ".06551"), ("1/2", "10.085", ".06018"),
    ("1", "5.824", ".05107"), ("2", "3.770", ".03811"),
    ("4", "2.817", ".02442"), ("8", "2.384", ".01388"),
    ("16", "2.185", ".00738"),
)


def quadratic(gamma, t, theta):
    """Coefficients in increasing order, including the 4 gamma shift."""
    if not (0 < theta < t and t != 2*theta and gamma > 0):
        raise ValueError("support domain")
    h = (1-2*theta/t)**2 / (4*theta*(1-theta/t))
    return (4*gamma-2*(3/t+17*theta+h)/t, 6/t-4*gamma, 2*h/t)


def minimum(coeffs):
    a,b,c = coeffs
    if c <= 0:
        raise ArithmeticError("expected strictly convex quadratic")
    x = min(F(1),max(F(-1),-b/(2*c)))
    return x, a+x*(b+x*c)


def main():
    # Trace of the conditional log-density Hessian at distance at least 3.
    # Bound sqrt2 above in the multiplier and below in the coth argument.
    high, low = F(14143,10000), F(14142,10000)
    e = sum((6*low)**i/factorial(i) for i in range(24))
    if not low**2 < 2 < high**2 or 12*high*(e+1) >= 17*(e-1):
        raise ArithmeticError("time cutoff")
    print("12 sqrt(2) coth(3 sqrt(2)) < 17")
    print("gamma t theta vertex_ppm_floor bottom_ppm_floor")
    for row in CANDIDATES:
        x,m = minimum(quadratic(*map(F,row)))
        if m <= 0:
            raise ArithmeticError(row)
        print(*row, x*10**6//1, m*10**6//1)


if __name__ == '__main__':
    main()
