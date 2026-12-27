"""Enclose the static heat action in rational arithmetic. No saved data read."""
from fractions import Fraction as Q
from math import isqrt

UNIT = 10**14


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def lower(x):
    return Q(isqrt(x.numerator * UNIT**2 // x.denominator), UNIT)


def upper(x):
    return lower(x) + Q(1, UNIT)


def show(x, digits=10):
    return (x * 10**digits).__ceil__()


def atan(z, terms):
    return sum(Q((-1)**j, (2*j+1)*z**(2*j+1)) for j in range(terms))


def exponential_lower(x, terms=25):
    v = 1
    for j in range(terms, 0, -1):
        v = 1+x*v/j
    return v


# Machin identity. Positive series in exponential_lower, alternating for atan.
pi = 16*atan(5, 15)-4*atan(239, 6)
check(pi < Q(355, 113), "pi")
eta = Q(89, 109)
gamma = Q(263, 179)
C = Q(44, 75)
a = Q(3, 2)


def base():
    r = upper(Q(2))
    e = exponential_lower(4*lower(Q(2)))
    k = 4*r*(e+1)/(e-1)
    check(k < Q("5.71"), "single-edge curvature")
    d = 1-Q(4, 100000)
    w = (upper(Q(571, 871))+1-d)/d
    check(w < Q(".81"), "odd endpoints")
    check(exponential_lower(Q("4.616")) > 101, "log")
    eta0 = 1-Q(1, 6)-Q(4, 216)
    ell = pi*Q("4.616")*upper(eta0/Q("1.62"))
    action = 4*upper(Q("1.62")*eta0)+Q("1.62")*ell/10000
    check(ell < 11 and action < Q("4.6"), "rotation length and action")
    B = (2*pi*pi*r + 2*upper(2/eta0)*r + (16+2*r)*upper(eta0/2))
    check(B < 45, "all angles")
    Tb = 3*pi/5
    check(Q(9, 5) < Q(3, 5)*(16*atan(5, 2)-4*atan(239, 1)), "Tb lower")
    check(Q(9, 5*100000)*exponential_lower(Q("1.62")*36*Q(9, 5)) > 1,
          "large odd energy")
    check(Tb < 2 and Q(9, 259) > Q(1, 30), "matching")
    u = Q(4, 5)
    check(a*u*u > (2*u+1+Q(1, 216))*(1-u*u), "magnetic")
    check(Q(6, 11)*Q("1.6") == Q(48, 55), "by hand")
    check(Q(6, 11)*pi*Q(".92362936") < Q("1.583"), "first-order Gauss")
    print("ceil x 10^10: curvature odd_W length action all-angles")
    print(*map(show, [k, w, ell, action, B]))


def row(name, w0, b, Tcap, Jcap, Dcap, h=eta, g=gamma):
    T0 = pi*upper(h/g)/a
    inv = upper(1/(1+2*b))
    T = T0*(inv+1/(1+b))/2
    J = T0*(inv+3/(1+b))/4
    D = Jcap*(w0+g*b*b/C)
    check(T < Tcap and J < Jcap and D < Dcap, name)
    print(name, show(T), show(J), show(D), Dcap)


if __name__ == "__main__":
    base()
    # Traceless Hessian square and Fisher normalization.
    quartic = Q(1, 5)-Q(9, 10)**2 * Q(2, 3) / (4*Q(3, 2))
    check(16**2*quartic/32 == a*C, "Riccati")
    w = 4*(Q(".31276")-Q(".08185266"))
    check(w == Q(".92362936"), "star input")
    c = 2*Q(".06367")+4*Q(".00828")
    check(c == Q(".16046"), "deletion")
    check(Q(1, 4)-Q(5, 12)/5 == Q(1, 6), "low tail")
    check(2*Q(1, 2)**2/8**2 == Q(1, 128), "high tail")
    print("ceil x 10^10: T J D(using Jcap), published rational Dcap")
    row("linear-Gauss", w, Q(".195"), Q("1.44372"), Q("1.438842"),
        Q("1.443"), Q(9, 11), Q(11, 9))
    row("elementary", Q("1.6"), Q(".268"), Q("1.24555"), Q("1.238434"), Q("2.20427"))
    row("star", w, Q(".165"), Q("1.34701"), Q("1.343593"), Q("1.33260"))
    row("pressure", 2*Q(".4551"), Q(".165"), Q("1.34701"), Q("1.343593"), Q("1.31455"))
