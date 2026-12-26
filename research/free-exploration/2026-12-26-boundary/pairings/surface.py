"""Local continuation counts for a closed singly occupied surface in Z^3."""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from bounds import certificate,require


# Vertices of the octahedron are the six oriented rays. Its edges are
# exactly the twelve elementary faces through the chosen lattice site.
EDGES=[(i,j) for i,j in combinations(range(6),2) if i//2!=j//2]
INC=[sum(1<<k for k,e in enumerate(EDGES) if i in e) for i in range(6)]


def degrees(mask):
    return [(v&mask).bit_count() for v in INC]


@cache
def fill(mask):
    d=degrees(mask)
    if max(d)>2:
        return ()
    if 1 not in d:
        return (mask,)
    ray=d.index(1)
    out=[]
    for i,edge in enumerate(EDGES):
        if ray in edge and mask>>i&1==0:
            out.extend(fill(mask|1<<i))
    require(len(set(out))==len(out),'no duplicate extensions')
    return tuple(out)


def verify():
    z=Q(2,5)
    freq=Counter()
    for mask in range(1<<len(EDGES)):
        d=degrees(mask)
        if max(d)>2 or 1 not in d:
            continue
        poly=Counter((w^mask).bit_count() for w in fill(mask))
        freq[tuple(sorted(poly.items()))]+=1
    print('enumerated',2**len(EDGES),'pending legal masks',sum(freq.values()),'polynomials',len(freq))
    top=0
    for poly,count in sorted(freq.items()):
        u=sum(m*z**k for k,m in poly)
        print('count',count,'terms',poly,'value',u)
        top=max(u,top)
    print('maximum',top)
    require(top<1,'positive extension slack')


def arithmetic():
    B=Q(9,100)
    a=Q(1,5)
    zeta=Q(51,50)
    certificate(B,a,zeta/4)
    c=Q(2,3)*B
    exponent=Q(3,4)-c-a/4
    ratio=zeta/(4*exponent)
    print('attachments',c,'remaining heat',exponent,'growth ratio',ratio)
    require(ratio<=Q(2,5),'closed surface')
    # Maximize n^2 (101/102)^n by its ratio.
    i=1
    y=Q(101,102)
    while (i+1)**2*y>i**2:
        i+=1
    value=4*zeta*i**2*y**i
    print('marks maximum at',i,'ceiling',-(-value.numerator//value.denominator))
    require(value<23000,'marks')


if __name__=='__main__':
    verify()
    arithmetic()
