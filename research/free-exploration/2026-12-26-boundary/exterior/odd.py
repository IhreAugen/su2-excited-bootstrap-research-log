"""Signed time differences for the two odd layers in CONDITIONAL.md."""
from collections import Counter
from math import comb
from fractions import Fraction as Q

from sides import G,T,certify,require,marked
from legs import barrier
from bounds import casimir

RATE=Q(1,5)
EPS=Q(1,10)
POWER=Q(11,100)
RATIO=Q(972,1000)
BASE=Q(521,500)
COST=Q(5,2)


def active():
    full=barrier(Q(20,7),Q(12,25),Q(1221,200),Q(86,25))
    weak=barrier(Q(15,7),Q(3,5),Q(259,50),Q(89,25))
    lower=casimir(5,[full]*4+[weak],Q(38,1000),Q(117,10),Q(21,100))
    require(lower>=RATE,'terminal')


def convolution(k,pinned):
    # (3/16) J * (exp(-c |.|) H^(k-1)); return polynomial coefficients.
    A,B=Counter(),Counter()
    for j in range(k):
        v=Q(3,16)*comb(k-1,j)*EPS**(k-1-j)
        p=POWER*j+(RATE if pinned else 0)
        require(p<G,'pole')
        plus,minus=1/(G+p),1/(G-p)
        A[p]+=v*(plus**2+minus**2+(plus+minus)/G)
        A[G]+=v*(plus**2-minus**2+(plus-minus)/G)
        B[G]+=v*(plus-minus)
    return A,B


def bound(k,pinned):
    m=RATIO*BASE**(k-2)
    if not pinned:
        m*=COST**(4-k)
    print('tree degree',k,'vertical',int(pinned),'claimed',m)
    A,B=convolution(k,pinned)
    left=Counter({0:m*EPS,POWER:m})
    left.subtract(A)
    right=Counter()
    right.subtract(B)
    certify(left,right)


def run():
    active()
    for k in range(1,5):
        if k<4:
            bound(k,True)
        bound(k,False)
    extra=Q(201,200)
    require((RATIO*extra*Q(101,100))**160*COST**2<1,'reserve')
    root=(1+EPS)**3/(4*(RATE-T))
    print('per face',RATIO,'per stub',COST,'cycles per 160','root',root)
    marked(10**6,4*root/RATIO,1/extra,2)


if __name__=='__main__':
    run()
