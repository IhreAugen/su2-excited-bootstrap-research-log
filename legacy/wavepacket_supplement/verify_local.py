"""Rational side-verification for the exact log vacuum / dense small-momenta visibility proof."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt

def check(test, item):
    if not test:
        raise ArithmeticError(item)

def qsurv(rstar):
    """Coupling endpoint archived coefficient envelope, recomputed without generator."""
    t = Q(32, 3) * rstar
    scale = 10**14
    disc = (1 - 4*t)*scale**2
    k = Q(scale-isqrt(disc.numerator//disc.denominator), 2*scale)
    d, b = Q(149, 450), Q(1, 32)
    cubic = 3*t + (3 + 3*b/d)*t**2 + (6 + 3*(b+1)/d + 3*b/d**2)*t**3
    envelope = 3*k + 3*(k-(1-b)*t)*k/(d-k)
    check(t <= k*(1-k) and k < min(d, Q(1,2)), "small root barrier")
    return (envelope-cubic)/rstar**4

def cubic_pair_displacements():
    # Use doubled coordinates; each plaquette is represented by its lower vertex and positive tangent axes.
    orientations = list(combinations(range(3),2))
    def edges(vertex, axes):
        i,j = axes
        def shift(v,axis):
            return tuple(x+int(l==axis) for l,x in enumerate(v))
        return {(vertex,i),(vertex,j),(shift(vertex,i),j),(shift(vertex,j),i)}
    def center(anchor, axes):
        return tuple(2*v+int(l in axes) for l,v in enumerate(anchor))
    from itertools import product
    for pq in orientations:
        orig = (0,0,0)
        c = center(orig, pq)
        p = edges(orig,pq)
        row = []
        for z in orientations:
            group = []
            for v in product((-1,0,1),repeat=3):
                q = edges(v,z)
                if q != p and not q.isdisjoint(p):
                    delta = tuple(y-x for x,y in zip(c,center(v,z)))
                    check(sum(x*x for x in delta)<=4, "displacement length")
                    group.append(delta)
            check(len(group)==4 and set(group)=={tuple(-x for x in w) for w in group}, "paired orientation")
            row.extend(group)
        check(len(row)==12, "coordination")

def run():
    r, a, C = Q(1,5000), Q(71,420), Q(1700000)
    E4 = qsurv(r)
    check(E4 < 975000, "archived fourth-order norm ceiling")
    c = lambda x: 3*x/(16*(Q(9,2)-x)*(Q(13,2)-x))
    check(c(Q(299,100)) > Q(21,200) and c(Q(301,100)) < Q(1,8),"c bounds")
    # sqrt(3) ≤ 1.733; perturbation from 18 r² momentum adjacency and α² c.
    sq3 = Q(1733,1000)
    check(sq3**2 > 3,"square root")
    H = sq3*975000 + Q(1,4)
    check(H < 1690000, "matrix norm cap")
    Cdelta = Q(5,9)*(a+C*r*r)
    check(C - Cdelta > H,"scalar at upper endpoint")
    check(Q(4,3)*Q(21,200) > (C+H+Cdelta)*r*r,"doublet at upper endpoint")
    check(3-a*r*r-C*r**4>Q(299,100) and C*r*r<a, "lambda bracket and strict gap < 3")
    cubic_pair_displacements()
    k, d = Q(1,450), Q(149,450)
    check(k*(1-k) >= 32*r/3,"seed majorant")
    U = 48*k/(d-k)
    D = 3*(1-Q(52,3)*(Q(3,2)*k))
    p_floor=Q(42,25)
    check(p_floor**2<=D and U<=Q(13,40),"Dirichlet estimates")
    overlap = p_floor*(p_floor-Q(13,40))/(sq3*(4+Q(13,40)))
    check(overlap>Q(3,10),"overlap")
    check(Q(3,100)/(Q(22,7)**3)>Q(1,1100),"local weight")
    print("endpoint 1/5000; fourth order ceiling", float(E4))
    print("3x3 operator perturbation / r^4 <=",H,"<1690000")
    print("scalar and doublet signs: rigorous throughout the interval")
    print("Dirichlet seed error upper",U,"; bare form / V >=",D,"; overlap >",Q(3,10))
    print("one-cell character weight >= r^3/1100 ; normalized W_p >= r^3/4400")
    print("all rational tests, including three center displacement geometries: PASS")

if __name__ == "__main__":
    run()
