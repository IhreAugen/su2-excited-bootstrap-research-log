"""Rational enclosures. Log is calculated by the atanh series, not floats."""
from fractions import Fraction as Q
from math import isqrt


def logbounds(x,terms=240):
    if x<1:
        lo,hi=logbounds(1/x,terms)
        return -hi,-lo
    t=(x-1)/(x+1)
    lo=sum(2*t**(2*j+1)/(2*j+1) for j in range(terms))
    hi=lo+2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return lo,hi


def square_root(x):
    scale=10**24
    lo=isqrt(int(x*scale**2))
    return Q(lo,scale),Q(lo+1,scale)


def estimate(a,R,s=Q(1)):
    u,v=logbounds(R/s)
    w,z=logbounds(R/a)
    c,d=square_root(9-48*a)
    return c*u/z,d*v/w


if __name__=='__main__':
    a=Q(1,10)
    for R,B in ((Q(5,4),Q(2,25)),(Q(3,2),Q(7,50)),(Q(2),Q(1,5))):
        x,y=estimate(a,R)
        scale=10**12
        print(R,'unpenalized x',scale,'in',int(scale*x),int(scale*y)+1,
              'B <=',B,'gap >',Q(int(scale*(x-2*B)),scale))
    for R in (Q(5,4),Q(3,2),Q(2)):
        x,a=max((estimate(Q(i,1000),R)[0],Q(i,1000)) for i in range(68,123))
        print(R,'best on grid',a,'guarantees x 10^9 >',int(x*10**9))
