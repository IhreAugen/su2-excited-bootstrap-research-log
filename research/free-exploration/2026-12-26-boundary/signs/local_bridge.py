"""Exact checks for the patch, the overlap identity and leading constants."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial


def require(ok):
    if not ok:
        raise ArithmeticError("conditional bridge check")


def faces(L):
    def step(v,j):
        w=list(v)
        w[j]=(w[j]+1)%L
        return tuple(w)
    def kept(v,j):
        # Last layer includes the periodic seam.
        return (v[0]==L-1) if j==0 else (v[0] in (0,L-1))
    count={}
    for v in product(range(L),repeat=3):
        for i,j in combinations(range(3),2):
            edges=((v,i),(v,j),(step(v,i),j),(step(v,j),i))
            selected=[a for w,a in edges if kept(w,a)]
            if not selected:
                continue
            key=(len(selected),selected.count(0))
            count[key]=count.get(key,0)+1
    require(count=={(4,2):2*L*L,(4,0):2*L*L,(1,0):4*L*L})
    print('L',L,'patch faces',count[(4,2)],count[(4,0)],count[(1,0)])


def overlap():
    for n in range(1,8):
        law={}
        for x in product((-1,1),repeat=n):
            mass=F(1)
            for j,a in enumerate(x):
                mass*=F(j+4+a,2*(j+4))
            law[x]=mass
        eu=eu2=d=F(0)
        for x,p in law.items():
            minus=law[tuple(-a for a in x)]
            u=(p-minus)/(p+minus)
            d+=2*p*minus/(p+minus)
            eu+=p*u
            eu2+=p*u*u
        require(eu2-eu**2==d*eu2)
    print('extremal odd variance equality n=1..7')


def constants():
    require(sum(F(3**j,factorial(j)) for j in range(12))>20)
    t=F(1,20)
    require((1+t)/(1-t)**3-1<=5*t)
    require(F(8*25*4,3)<267)
    # S^3 second moment of the first derivative 4(a+b).s at a=b.
    var=F((4*2)**2,4)
    require(var==16 and var/2==8)
    print('coarse exponent upper 267, matched-end variance',var,'cost',var/2)


if __name__=='__main__':
    for L in range(6,13):
        faces(L)
    overlap()
    constants()
