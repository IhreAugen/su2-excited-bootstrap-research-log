"""Exact continuous-time free coefficient for a corner with two exposed edges.

Even functions on R are represented on x>=0 as finite sums of
c x^d exp(-j x), stored under the key (j,d).
"""
from fractions import Fraction as Q
from math import factorial, isqrt, comb
from collections import defaultdict


def check(value, label):
    if not value:
        raise ArithmeticError(label)


def root_hi(a, digits=32):
    scale = 10**digits
    k = isqrt((a.numerator*scale**2)//a.denominator)
    b = Q(k+1,scale)
    check((b-1/Q(scale))**2 <= a < b**2,'square root')
    return b


def moment(d, alpha):
    """Integral from zero to infinity of y^d exp(-alpha y)."""
    return Q(factorial(d),alpha**(d+1))


def inner(f,g):
    return 2*sum(a*b*moment(d+e,j+k+1)
                 for (j,d),a in f.items() for (k,e),b in g.items())


def apply(f):
    """Integral kernel (1+|x-y|)exp(-|x-y|) against exp(-|y|)dy."""
    ans = defaultdict(Q)
    for (j,d),a in f.items():
        # y<=0, substitute y=-s.
        ans[1,0] += a*(moment(d,j+2)+moment(d+1,j+2))
        ans[1,1] += a*moment(d,j+2)
        # y>=x, substitute y=x+s.
        for i in range(d+1):
            ans[j+1,d-i] += a*comb(d,i)*(moment(i,j+2)+moment(i+1,j+2))
        # 0<=y<=x, factor out exp(-x), leaving (1+x-y) y^d exp(-j y).
        for b,u,v in [(1,0,d),(1,1,d),(-1,0,d+1)]:
            if j==0:
                ans[1,u+v+1] += a*b/(v+1)
            else:
                ans[1,u] += a*b*moment(v,j)
                for i in range(v+1):
                    ans[j+1,u+v-i] -= a*b*comb(v,i)*moment(i,j)
    return {k:a for k,a in ans.items() if a}


def fmt(x, up=False, digits=22):
    base = 10**digits
    m = (x*base).__ceil__() if up else (x*base).__floor__()
    return str(m//base)+'.'+str(m%base).zfill(digits)


def corner():
    lam = Q(3,4)
    # Integrate (1+u)^3 exp(-3u) on the positive half-line.
    hs2 = 2*sum(comb(3,i)*moment(i,3) for i in range(4))
    check(hs2 == Q(52,27), 'Hilbert-Schmidt square')
    factor = 1/(16*lam**2)
    same = factor * 2*sum(comb(2,i)*moment(i,3) for i in range(3))
    print('HS^2',hs2,'multiplier',factor,'equal-time-word time mean',same)
    f = {(0,0):Q(1)}
    intervals = []
    for i in range(13):
        z = apply(f)
        norm = inner(f,f)
        beta = inner(f,z)/norm
        variance = inner(z,z)/norm-beta**2
        c = root_hi(hs2-beta**2)
        check(variance>0 and c<beta,'Temple separation')
        lo = beta*factor
        hi = (beta+variance/(beta-c))*factor
        if i:
            check(intervals[-1][0] <= lo <= hi <= intervals[-1][1], 'nested intervals')
        else:
            check(beta==Q(5,4), 'constant test')
            print('K(1)',{k:str(z[k]) for k in sorted(z)})
        print('step',i,'terms',len(f),'corner in',fmt(lo),fmt(hi,True))
        intervals.append((lo,hi))
        f = z
    print('squared in',fmt(lo**2),fmt(hi**2,True))
    # Same-edge Schur bound with g<=1/4. At x=sqrt(3/2) the
    # extremum is exp(-x)*(1+x). Use a one-sided exponential Taylor sum.
    x = Q(1224,1000)
    check(x*x<Q(3,2) and Q(1225,1000)**2>Q(3,2), 'location')
    expo = sum(x**i/factorial(i) for i in range(8))
    one = (1+Q(1225,1000))/expo*factor
    print('same-edge bound <=',fmt(one,True))
    check(one < Q(2,27) < same < lo < hi < Q(1,6), 'comparison')
    # Fixed-start moving-frame first derivative.
    ehalf = sum(Q(1,2)**i/factorial(i) for i in range(7))
    print('fixed-start linear bound <=',fmt(1/(4*lam*ehalf),True))


if __name__=='__main__':
    corner()
