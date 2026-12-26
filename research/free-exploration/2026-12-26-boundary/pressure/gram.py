"""Symmetry-adapted moments of the six rotors at an octahedral vertex."""
from functools import cache
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter
from math import prod


def check(ok,message):
    if not ok:
        raise ArithmeticError(message)


# The opposite directions are pairs (0,1), (2,3), (4,5).
EDGES=tuple(combinations(range(6),2))
PAIRS={k:i for i,k in enumerate(EDGES)}
BONDS=tuple(i for i,(a,b) in enumerate(EDGES) if a//2!=b//2)


def permutations_on_edges():
    for order,bits in product(permutations(range(3)),product(range(2),repeat=3)):
        p=[2*order[i//2]+(bits[i//2]^(i%2)) for i in range(6)]
        yield tuple(PAIRS[tuple(sorted((p[x],p[y])))] for x,y in EDGES)


OCT=tuple(permutations_on_edges())


@cache
def orbit(m):
    return sorted({tuple(sorted(p[k] for k in m)) for p in OCT})


def bases(n):
    terms=[]
    for size in range(n+1):
        used=set()
        for m in combinations_with_replacement(range(15),size):
            if m not in used:
                terms.append(m)
                used.update(orbit(m))
    return terms


def joined(m,n):
    return tuple(sorted(m+n))


def degrees(m):
    d=[0]*6
    for k in m:
        i,j=EDGES[k]
        d[i]+=1
        d[j]+=1
    return d


def reduced(m,i,j,vertex):
    k=EDGES[m[i]]
    l=EDGES[m[j]]
    r=m[:i]+m[i+1:j]+m[j+1:]
    if k==l:
        return r
    x=sum(k)-vertex
    y=sum(l)-vertex
    return joined(r,(PAIRS[min(x,y),max(x,y)],))


def laplacian(m):
    # Return the expansion of 4 h acting on a raw monomial.
    terms=Counter({m:sum(x*(x+2) for x in degrees(m))})
    for i,j in combinations(range(len(m)),2):
        for v in EDGES[m[i]]:
            if v in EDGES[m[j]]:
                terms[reduced(m,i,j,v)]-=2
    return terms


@cache
def haar_even(m):
    if not m:
        return Q(1)
    d,v=min((x,i) for i,x in enumerate(degrees(m)) if x)
    ids=[i for i,k in enumerate(m) if v in EDGES[k]]
    return sum(haar_even(reduced(m,ids[0],j,v)) for j in ids[1:])/(d+2)


@cache
def parity(m):
    a=0
    for k in m:
        i,j=EDGES[k]
        a^=(1<<i)|(1<<j)
    return a


@cache
def with_V(m,power):
    # Haar integral of m times V^power, using vertex sign parities.
    if power==0:
        return haar_even(m) if parity(m)==0 else Q()
    if power==1:
        x=parity(m)
        if x not in BOND_MASK:
            return Q()
        return haar_even(joined(m,(BOND_MASK[x],)))
    return sum(with_V(joined(m,(k,)),power-1) for k in BONDS)


BOND_MASK={parity((e,)):e for e in BONDS}


def build(degree):
    """G, 4 h, V and V^2 in orbit averages of dot products."""
    basis=bases(degree)
    ids={v:i for i,m in enumerate(basis) for v in orbit(m)}
    n=len(basis)
    empty=lambda:[[Q() for j in range(n)] for i in range(n)]
    G,V,S=empty(),empty(),empty()
    for i,m in enumerate(basis):
        for j,k in enumerate(basis[:i+1]):
            x,y=(m,k) if len(orbit(m))>len(orbit(k)) else (k,m)
            merged=[joined(x,r) for r in orbit(y)]
            for p,A in enumerate([G,V,S]):
                a=sum(with_V(z,p) for z in merged)/len(merged)
                A[i][j]=A[j][i]=a
    K=empty()
    for i,m in enumerate(basis):
        coeff=laplacian(m)
        for j in range(n):
            K[i][j]=sum(c*G[ids[k]][j] for k,c in coeff.items())
            if j<i:
                check(K[i][j]==K[j][i],"Casimir self adjointness")
    return G,K,V,S
