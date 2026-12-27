"""Rational or integer checks of finite constants, characters and box counts."""
from fractions import Fraction as F
from itertools import product
from math import comb


def require(claim):
    if not claim:
        raise ArithmeticError('failed finite check')


def constants():
    # Lower bound on log(2) from the atanh series. Upper via the geometric tail.
    lo = 2*(F(1, 3)+F(1, 81))
    hi = lo + F(2, 5*3**5)*F(9, 8)
    pi = F(22, 7)
    require(lo*67 > 46 and hi < F(7, 10))
    heat = 3*hi*3/2 + 8*pi**2/7
    require(heat < 15 and 8*30 < 16**2)
    require(3*pi**3 < 100)
    require(F(32, 512)+F(8, 128) <= F(1, 8))
    require(F(15, 16)*(1-F(1, 8)) > F(1, 2))
    require(2*(15+F(8, 128**2)) < 46)
    # p <= 1/2, h <= 1/128. Use exp(x) <= 1/(1-x) for 0 <= x < 1.
    require(1/(1-F(1, 2)*(1+F(1, 128))) < 4)
    require(1/(1-F(1, 4*128)) <= F(9, 8))
    hs = F(4, 128)+F(32, 3)
    vs = 1+2*F(9, 8)/(1-F(9, 16))
    require(hs <= 16 and vs <= 8)
    require(16*4*12 <= 4096 and F(8*4*12*2, 4096) <= F(1, 2))
    require(F(24, 2400) == F(1, 100))
    print('heat osc upper', heat, '67 log 2 lower', lo*67)
    print('weighted sums after scaling', hs, vs)
    print('bridge prefactor ratio', F(24, 2400))


def characters():
    # Enumerate eight sign configurations instead of using the closed rate formula.
    z = range(8)
    char = lambda i, j: (-1)**((i & j).bit_count())
    for i, j in product(z, repeat=2):
        require(sum(char(i, k)*char(j, k) for k in z) == 8*(i == j))
    rows = []
    for mask in (1, 3, 7):
        rows.append([sum(char(mask, b) for b in z if b.bit_count() == k) for k in range(4)])
    for row in rows:
        print('inverse Fourier row times 8', *row)
    for j, mask in enumerate((1, 3, 7)):
        rates = [sum(1-char(mask, b) for b in z if b.bit_count() == k) for k in (1, 2, 3)]
        inverse = [-sum(rates[i]*rows[i][k] for i in range(3)) for k in (1, 2, 3)]
        require(inverse == [8*(k == j) for k in range(3)])
        print('generator row', *rates, 'times inverse times 8', *inverse)


def graph(L, a):
    cuts = (L+a-1)//a
    coords = {j*L//cuts for j in range(cuts)}
    visible = lambda u: any(t in coords for t in u)
    step = lambda v, i: tuple((x+(d == i)) % L for d, x in enumerate(v))
    vertices = list(product(range(L), repeat=3))
    hidden = {(v, i) for v in vertices for i in range(3) if not
              (visible(v) and visible(step(v, i)))}
    # Union via actual face incidence, with no assumption on rectangular components.
    parent = {e: e for e in hidden}
    def root(e):
        while parent[e] != e:
            parent[e] = parent[parent[e]]
            e = parent[e]
        return e
    for v in vertices:
        for i, j in ((0, 1), (1, 2), (2, 0)):
            boundary = [(v, i), (step(v, i), j), (step(v, j), i), (v, j)]
            sub = [e for e in boundary if e in hidden]
            for e in sub[1:]:
                parent[root(e)] = root(sub[0])
    counts = {}
    for e in parent:
        r = root(e)
        counts[r] = counts.get(r, 0)+1
    observed = 3*L**3-len(hidden)
    largest = max(counts.values())
    require(len(counts) == cuts**3 and largest <= 3*a*(a-1)**2)
    require(observed <= 6*cuts*L**2)
    print('graph L a visible components max', L, a, observed, len(counts), largest)


def quadrature():
    # Haar moments of a linear coordinate of S^3 by the Hopf parameterization
    # and, independently, the even moments of the semicircle density.
    for j in range(31):
        radial = F(1, j+1)
        angular = F(comb(2*j, j), 4**j)
        moment = F(1)
        for k in range(1, j+1):
            moment *= F(2*k-1, 2*k+2)
        require(radial*angular == moment)
    print('one-coordinate Haar moment comparisons', j+1)


if __name__ == '__main__':
    constants()
    characters()
    quadrature()
    for spacing in (3, 4, 5, 7):
        for period in (2*spacing, 2*spacing+1, 3*spacing-1):
            graph(period, spacing)
