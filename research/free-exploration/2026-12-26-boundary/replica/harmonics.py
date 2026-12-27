"""Finite checks of the normalizations in OBSERVABLES.md, independent of C++ RNG."""
from fractions import Fraction as F
from math import comb
from itertools import product


def require(ok):
    if not ok:
        raise ArithmeticError("normalization")


def haar(k):
    if k % 2:
        return F(0)
    l = k//2
    return F(comb(k,l),(l+1)*4**l)


def character(k,x):
    # U_k(cos theta) from the binomial expression.
    return sum((-1)**i*comb(k-i,i)*(2*x)**(k-2*i) for i in range(1+k//2))


def five(x):
    # The polynomial used in copies.cpp with d=2*x.
    d = 2*x
    return 2*d/3+4*d*(d*d-2)/15+6*d*(d**4-4*d*d+3)/35


def main():
    require(haar(2)==F(1,4))
    for j in range(-19,20):
        t = F(j,19)
        require(five(t)==sum((k+1)*character(k,t)/(k*(k+2)) for k in (1,3,5)))
    # Expanded powers of the Haar inner product, independent of orthogonality.
    terms = {1:F(4,3)-F(16,15)+F(36,35),3:F(32,15)-F(192,35),5:F(192,35)}
    require(all(five(x)==sum(a*x**k for k,a in terms.items()) for x in map(F,range(6))))
    norm = sum(a*b*haar(j+k) for (j,a),(k,b) in product(terms.items(),repeat=2))
    spectral = sum(F((k+1)**2,k*k*(k+2)**2) for k in (1,3,5))
    require(norm==spectral)
    # (1-beta)/4 >= 1/15 iff sqrt(sqrt(2)-1) <= 29/45.
    require((1+F(29,45)**2)**2>=2)
    require(F(22,7)**4<98)
    z = F(18,25)
    require(sum(z**k for k in range(4))*F(420,4*419)<F(2,3))
    print("39 Green evaluations, L2 squared",norm)
    print("linear and density rational margins passed")
    for L in (6,8,10,12,16):
        counts=[0]*(L//2+1)
        near=0
        for i,j in product(range(L),repeat=2):
            u,v=min(i,L-i),min(j,L-j)
            counts[max(u,v)]+=1
            near+=int(u+v==1)
        require(near==4 and counts[0]==1 and sum(counts)==L**2)
        print("torus",L,"near",near,"shell counts",*counts)


if __name__ == "__main__":
    main()
