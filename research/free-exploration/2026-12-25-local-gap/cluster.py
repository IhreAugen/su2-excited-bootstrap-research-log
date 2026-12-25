#!/usr/bin/env python3
"""Exact low-order check on SU(2) clusters. Standard library only.

Compute the r^2 coefficient of <A p(K) A> from the differential operator,
without using spin-network norm estimates or the majorant recursions.
Only the first two vacuum amplitudes 1 + r W/3 are needed since p(3)=0.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb
from collections import defaultdict

def require(test, label):
    if not test:
        raise ArithmeticError(label)

class Poly(dict):
    def __add__(self, other):
        d=defaultdict(Q,self)
        for k,v in aspoly(other).items():
            d[k]+=v
        return Poly((k,v) for k,v in d.items() if v)
    __radd__=__add__
    def __neg__(self):
        return self*(-1)
    def __sub__(self,other):
        return self+(-other)
    def __rsub__(self,other):
        return -self+other
    def __mul__(self,other):
        d=defaultdict(Q)
        for k,v in self.items():
            for t,u in aspoly(other).items():
                d[tuple(a+b for a,b in zip(k,t))]+=v*u
        return Poly((k,v) for k,v in d.items() if v)
    __rmul__=__mul__
    def der(self,i):
        d=Poly()
        for k,v in self.items():
            if k[i]:
                e=list(k)
                e[i]-=1
                d[tuple(e)]=v*k[i]
        return d
    def integral(self):
        return sum((v*haar(k) for k,v in self.items()),Q(0))

def aspoly(x):
    if isinstance(x,Poly):return x
    return Poly({(0,0,0):Q(x)}) if x else Poly()

def semi(n):
    return Q(comb(n,n//2),(n//2+1)*4**(n//2)) if n%2==0 else Q(0)
def weighted(n,t):
    return sum((-1)**j*comb(t,j)*semi(n+2*j) for j in range(t+1))
@lru_cache(None)
def haar(key):
    # z=xy+sqrt((1-x^2)(1-y^2))*u; u uniform on [-1,1].
    i,j,k=key
    return sum(Q(comb(k,2*s),2*s+1)*weighted(i+k-2*s,s)*weighted(j+k-2*s,s)
               for s in range(k//2+1))

x,y,z=[Poly({k:Q(1)}) for k in [(1,0,0),(0,1,0),(0,0,1)]]
xy=Q(1,4)*(z-x*y)
xz=Q(3,4)*(y-x*z)
yz=Q(3,4)*(x-y*z)
metric=[[1-x*x,xy,xz],[xy,1-y*y,yz],[xz,yz,Q(3,2)*(1-z*z)]]
def h(poly):
    grad=[poly.der(i) for i in range(3)]
    linear=sum(f*d for f,d in zip([3*x,3*y,Q(9,2)*z],grad))
    return linear-sum(metric[i][j]*grad[i].der(j) for i in range(3) for j in range(3))

def first(p,q,adjacent):
    return -Q(4,15)*(p*p-Q(1,4)) + (Q(2,21)*(2*z-p*q) if adjacent else 0)
def coefficient(pair,sign,dress,beta):
    V=x+y if pair else x
    a=2*(x+sign*y) if pair else 2*x
    a1=(first(x,y,pair)+(sign*first(y,x,pair) if pair else 0))*dress
    v=[a,a*V*Q(1,3)+a1,Poly()]
    k=v
    n=2 if pair else 1
    t={}
    for power in range(1,6):
        k=[h(k[0]),h(k[1])-V*k[0],h(k[2])-V*k[1]+Q(n,12)*k[0]]
        if power%2:
            t[power]=[sum((v[j]*k[l-j]).integral() for j in range(l+1))/n for l in range(3)]
    def val(l):
        return t[5][l]-(9+beta*beta)*t[3][l]+9*beta*beta*t[1][l]
    require(val(0)==val(1)==0,'zero and first orders')
    return val(2)

def main():
    require(h(z)==Q(9,2)*z and h(x*y-z*Q(1,4))==Q(13,2)*(x*y-z*Q(1,4)), 'neighbor shells')
    require(h(4*x*x-1)==8*(4*x*x-1),'adjoint shell')
    f=first(x,y,True)
    require(h(f)-3*f==Q(4,3)*(Q(1,4)-x*x+xy),'first graph column')
    for beta in (Q(33,10),Q(18,5)):
        p=lambda e:e*(e*e-9)*(e*e-beta*beta)
        slope=18*(beta*beta-9)
        for theta in [Q(0),Q(1,2),Q(1)]:
            one=coefficient(False,0,theta,beta)
            plus=coefficient(True,1,theta,beta)
            minus=coefficient(True,-1,theta,beta)
            require(one== -slope*Q(7,60)+(1-theta)**2*p(8)/225,'single plaquette')
            require(minus==one,'exchange odd')
            per=slope/84+(1-theta)**2*(p(Q(9,2))/144+p(Q(13,2))/2352)
            require(plus==one+2*per,'exchange even')
            threshold=(one+12*(plus-one))/slope
            require(threshold==Q(71,420)+(1-theta)**2*(p(8)/225+
                24*(p(Q(9,2))/144+p(Q(13,2))/2352))/slope, 'cubic lattice')
            print(f'beta={str(beta):5s} dressing={str(theta):3s}  one={str(one):15s} '
                  f'even={str(plus):15s} odd={str(minus):15s}  g_crit={threshold} ({float(threshold):.9f})')
    print('PASS: differential/Haar calculation at order two. No finite-r conclusion from this check alone.')
if __name__=='__main__':
    main()
