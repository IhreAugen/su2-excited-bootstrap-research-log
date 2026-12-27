"""One-sided rational bounds for the whole physical space and the Fisher lemmas."""
from fractions import Fraction as Q
from costs import gamma, pi, check, show


def fisher(l, r):
    """Weighted trace and trace-free estimates. Returns a, C."""
    v = 1-l
    aa = l*Q(25, 16)+v*Q(25, 24)
    bb = -l*Q(18, 16)-v*(Q(30, 24)+2*r/3)
    cc = l*Q(5, 16)+v*(Q(9, 24)-r**2/3)
    floor = cc-bb*bb/(4*aa)
    check(floor >= 0, "quadratic sign")
    a = 1+l/2
    C = 8*(v*(1+r)**2/3+floor)/a
    return a, C


def arc(a, freq=3, rows=120):
    """Lower bound for the angular mean of cos^(2 freq/a)."""
    nu = freq/a
    check(1 <= nu <= 2, "binomial tail")
    total = term = Q(1)
    for j in range(1, rows+1):
        term *= (j-1-nu)/j * Q(2*j-1, 2*j)
        total += term
    return Q(total*10**10//1, 10**10)


def pressure(l, r, b, anchor):
    a, c = fisher(l, r)
    h = arc(a*gamma)
    time = pi/(a*gamma*b)
    t, q = Q(29, 20), Q(".28704")
    s = 1-(1-h)/t
    v = anchor
    # Tangent to -1/u at v, exact remaining quadratic.
    slope = 1+b*b/v**2-2*s*v
    maximum = (v-1+b*b*(1-1/v)-s*(v*v-1)+slope**2/(4*s))/c
    cost = 6*time*((1-h)*q/t+maximum)
    print("pressure", l, r, "a", a, "C", c, "H_floor", h)
    print("T, D", show(time), show(cost))
    return time, cost


def simple():
    a = Q(3, 2)
    h = arc(a*gamma)
    time = pi/(a*gamma)
    cost = 6*time*(1-h)
    print("linear: H_floor, T, D", h, show(time), show(cost))
    return time, cost


def large():
    a, c = fisher(Q(1, 2), Q(".338"))
    h = arc(a*gamma)
    v = Q("1.062")
    time = pi/(a*gamma*v)
    cost = 6*time*(1-h+v**2/c)
    print("root: a, C, H_floor, T, D", a, c, h, show(time), show(cost))
    return time, cost


if __name__ == "__main__":
    print("ceil(T*10^10), ceil(D*10^10) with coupling factored out")
    t1, d1 = simple()
    t2, d2 = large()
    t3, d3 = pressure(Q(".92"), Q("1.64"), Q(".728"), Q("1.147"))
    check(t1 < Q("1.426") and d1 < Q("4.78"), "all r first")
    check(t2 < Q("1.612") and d2 < Q("11.42"), "all r second")
    check(t3 < Q("2.012") and d3 < Q("1.605"), "uniform one")
