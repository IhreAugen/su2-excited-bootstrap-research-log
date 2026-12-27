"""Exact arithmetic for the rotation and sign bounds. Uses the separate
pressure certificates for upper support values at 1 and 3/2."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def pressure_witness():
    # Classical trial derivative in a common polynomial, evaluated by Horner.
    b = Q(33, 50)
    t = b*b/4
    def coeff(i):
        return Q(1, factorial(i)*factorial(i+1))
    top, bottom = Q(), 2*coeff(12)
    for i in reversed(range(12)):
        top = t*top + 2*i*coeff(i)
        bottom = t*bottom + coeff(i)
    p = (1-3*b/4)*top/(b*bottom)
    lower = Q(int(10**8*p), 10**8)
    w = 2*Q(30931, 10**5)+Q(12444, 10**5)-3*lower
    print('trial pressure floor', lower, 'oriented magnetic ceiling before excitation', w)
    return w


def margins(w):
    L, n, v = 6, 36, Q(399, 400)
    q = Q(1, 100000*n)
    cost = 2*(w + q*(1+Q(1,L**3)))
    check(cost < v*v, 'speed')
    # The only use of pi is pi < 22/7; one can integrate x^4(1-x)^4/(1+x^2) on [0,1].
    # Monotonicity log(1+n)/n; e^4>37 by positive series.
    check(sum(Q(4**k, factorial(k)) for k in range(7)) > 1+n, 'log upper')
    check(Q(25,66)*sum(Q(1, factorial(k)) for k in range(5)) > 1, 'entropy lower')
    D = Q(999, 1000)
    excess = (8*v/Q(100000) + v*Q(22,7)*4/n)/D
    check(1-2*q >= D and excess < Q(37,100), 'defect')
    check(D*(1-excess)/2 > Q(1,4), 'prefactor')
    check(v*4 >= 3 and (3*n)**5 > 25000*L**3*factorial(5), 'other case')
    print('v^2 - cost >=', v*v-cost, 'log correction <=', excess)
    print('prefactor before T >=', D*(1-excess)/2, 'area coefficient', 4*v)


def geometry(L, axis):
    vertices = list(product(range(L),repeat=3))
    def shift(x, i):
        return tuple((u + (i==d)) % L for d,u in enumerate(x))
    def layer(e):
        x,d = e
        return {x[axis]} if d == axis else set()
    counts = [0]*L
    for x in vertices:
        for d in range(3):
            for j in range(d):
                plane = ((x,d), (shift(x,d),j), (shift(x,j),d), (x,j))
                normal = [e for e in plane if e[1] == axis]
                if normal:
                    check(len(set(normal)) == len(normal) == 2, 'two legs')
                    a,b = normal
                    check(layer(a) == layer(b), 'same layer')
                    counts[a[0][axis]] += 1
        for d in range(3):
            y = shift(x,d)
            for j in range(1,L):
                slab = (0 < x[axis] <= j) != (0 < y[axis] <= j)
                check(slab == bool(layer((x,d)) & {0,j}), 'center gauge')
    check(counts == [2*L*L]*L, 'face multiplicity')
    return sum(counts)


def binary():
    # Unequal weights. Sum over actual signs versus the product and
    # compare the coefficient of each formal logarithm in the two KLs.
    for L in range(1,11):
        pairs = [(2*i+1,3*i+2) if i%2 else (5*i+4,i+1) for i in range(L)]
        totals = [0]*L
        corr = mass = 0
        for signs in product((0,1), repeat=L):
            weight = 1
            for ab,s in zip(pairs,signs):
                weight *= ab[s]
            mass += weight
            corr += weight*(-1)**sum(signs)
            for i,s in enumerate(signs):
                totals[i] += weight*(-1)**s
        z = 1
        for (a,b), c in zip(pairs, totals):
            check(c*(a+b) == mass*(a-b), 'oriented log')
            z *= Q(a-b,a+b)
        check(z == Q(corr,mass), 'product of sign means')
    print('binary orientation and product sums checked', sum(2**L for L in range(1,11)))


if __name__ == '__main__':
    margins(pressure_witness())
    for L in (6,7,8,9,12):
        values = [geometry(L,k) for k in range(3)]
        print('period', L, 'oriented faces', *values)
    binary()
