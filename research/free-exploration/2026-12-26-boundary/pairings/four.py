"""Contract the 4 events on each of four links. Explicit quaternions, no spin recoupling."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from math import comb


def mul(i,j):
    if not i or not j:
        return i+j,1
    if i==j:
        return 0,-1
    return 6-i-j,(1 if j-i in (1,-2) else -1)


def trace(values):
    # Real product of four quaternions. Orienting each link alike is allowed.
    u,c=0,1
    for i in values:
        u,y=mul(u,i)
        c*=y
    return c if u==0 else 0


def four():
    signs={w:trace(w) for w in product(range(4),repeat=4)}
    # Assign the first color on every link. Each is paired to one
    # of events 1,2,3. The second color is on the two remaining events.
    sums=Counter()
    by_k=Counter()
    for partners in product((1,2,3),repeat=4):
        k=sum(i!=j for i,j in zip(partners,partners[1:]+partners[:1]))
        v=0
        for x,sgn in signs.items():
            if not sgn:
                continue
            for y in signs:
                val=sgn
                for r in (1,2,3):
                    w=tuple(a if i==r else b for a,b,i in zip(x,y,partners))
                    val*=signs[w]
                    if not val:
                        break
                v+=val
        ratio=Q(v,4**8)*16
        if ratio!=Q(-1,2)**k:
            raise ArithmeticError((partners,k,v))
        by_k[k]+=1
        n=partners.count(1)
        for j in range(n+1):
            sums[4-n+j]+=ratio*comb(n,j)*Q(-1,3)**j*Q(2,3)**(4-n)
    poly=[sums[i] for i in range(5)]
    print('color changes',sorted(by_k.items()),'normalized polynomial',*poly)
    if poly!=[1,0,0,0,1]:
        raise ArithmeticError('polynomial')
    same=(sum(poly[j]/(2*j) for j in range(1,5))-Q(2,6))/144
    # Four alternating or nested placements, 6 unordered neighboring
    # pairs per face. The common interval of length b carries 6 private odd links.
    adj=4*(Q(1,4)/Q(9,2)+Q(3,4)/Q(13,2)-Q(1,6))/144
    print('p2',Q(1,4)/3,'p4 same',same,'one neighboring pair',adj,'all',same+6*adj)
    print('unrestricted double-tree',8*adj,'remainder',same-2*adj)


if __name__=='__main__':
    four()
