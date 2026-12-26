"""Check the observed drift, cross variation and the common rotation exactly.
Test messages are sums of products of positive backwards heat solutions.
No estimated physical data are used.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random
from winding import check


class Jet:
    """Value and two real derivatives along a single group curve."""
    def __init__(self,v,d=0,dd=0):
        self.v,self.d,self.dd=Q(v),Q(d),Q(dd)

    def __add__(self,x):
        if not isinstance(x,Jet):
            x=Jet(x)
        return Jet(self.v+x.v,self.d+x.d,self.dd+x.dd)
    __radd__=__add__

    def __neg__(self):
        return Jet(-self.v,-self.d,-self.dd)

    def __sub__(self,x):
        return self+(-x)

    def __rsub__(self,x):
        return -self+x

    def __mul__(self,x):
        if not isinstance(x,Jet):
            x=Jet(x)
        return Jet(self.v*x.v,self.d*x.v+self.v*x.d,self.dd*x.v+2*self.d*x.d+self.v*x.dd)
    __rmul__=__mul__

    def inverse(self):
        return Jet(1/self.v,-self.d/self.v**2,2*self.d**2/self.v**3-self.dd/self.v**2)


def add(*v):
    return tuple(map(sum,zip(*v)))


def scale(a,v):
    return tuple(a*b for b in v)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def times(a,b):
    r,x,y,z=a
    s,u,v,w=b
    return (r*s-x*u-y*v-z*w,r*u+x*s+y*w-z*v,
            r*v-x*w+y*s+z*u,r*w+x*v-y*u+z*s)


def star(a):
    return (a[0],-a[1],-a[2],-a[3])


def adjoint(a,v):
    return times(times(a,(0,*v)),star(a))[1:]


basis=[(1,0,0),(0,1,0),(0,0,1)]
zero=(0,0,0)
one=(1,0,0,0)


def bracket(a,b):
    q=times((0,*a),(0,*b))
    return scale(2,q[1:])


def slopes(x,params,curve=None,time=False):
    X=[]
    for k,u in enumerate(x):
        tangent=curve[k] if curve else zero
        du=times((0,*tangent),u)
        X.append(tuple(Jet(p,d,-dot(tangent,tangent)*p) for p,d in zip(u,du)))
    prefix=[one]
    for u in X:
        prefix.append(times(prefix[-1],u))
    # At the evaluation time delta=0 use g(delta,x)=sum_c prod_i
    # (1+exp(3 delta/4) p_{ci}.x_i). Each term solves the backward PDE.
    coeff=Jet(1,Q(3,4) if time else 0,Q(9,16) if time else 0)
    norms=[]
    values=[]
    for fields in params:
        h=[1+dot(p,u)*coeff for p,u in zip(fields,X)]
        norms.append(prod(h))
        b=[]
        for i,(p,u) in enumerate(zip(fields,X)):
            v=tuple(dot(p,times((0,*e),u)) for e in basis)
            b.append(scale(coeff*h[i].inverse()*Q(1,2),v))
        values.append(b)
    weight=[p*sum(norms).inverse() for p in norms]
    b=[add(*(scale(w,v[j]) for w,v in zip(weight,values))) for j in range(len(X))]
    Y=[adjoint(prefix[j],b[j]) for j in range(len(X))]
    return Y,b,prefix,weight,values


def val(v):
    return tuple(a.v if isinstance(a,Jet) else Q(a) for a in v)


def test(x,params):
    m=len(x)
    Y,b,P,wt,vecs=slopes(x,params,time=True)
    drift=[tuple(a.d for a in y) for y in Y]
    A=[val(p) for p in P]
    v=list(map(val,Y))
    hidden=[[adjoint(A[j],val(r[j])) for j in range(m)] for r in vecs]
    prob=val(wt)
    diff={}
    for i,e in product(range(m),basis):
        direct,db,*_=slopes(x,params,[e if k==i else zero for k in range(m)])
        for j in range(m):
            drift[j]=add(drift[j],tuple(a.dd/4+a.d*dot(e,val(b[i])) for a in direct[j]))
            diff[i,j,e]=tuple(a.d for a in direct[j]),adjoint(A[j],tuple(a.d for a in db[j]))
    missed=rotated=0
    for j in range(m):
        cross=zero
        naive=zero
        for i in range(j):
            actual=add(*(scale(p,bracket(w[i],w[j])) for w,p in zip(hidden,prob)))
            cross=add(cross,actual)
            naive=add(naive,bracket(v[i],v[j]))
        check(drift[j]==add(scale(-2*j,v[j]),cross),'drift identity')
        missed+=int(cross!=naive)
        for axis in basis:
            horizontal=zero
            corrected=zero
            for i in range(m):
                left=adjoint(star(A[i]),axis)
                dz,dh=zip(*(diff[i,j,e] for e in basis))
                observed=add(*(scale(c,d) for c,d in zip(left,dz)))
                frozen=add(*(scale(c,d) for c,d in zip(left,dh)))
                if i!=j:
                    expect=add(*(scale(2*p*dot(axis,w[i]),w[j]) for p,w in zip(prob,hidden)),
                               scale(-2*dot(axis,v[i]),v[j]))
                    check(expect==frozen,'posterior covariance')
                horizontal=add(horizontal,observed)
                corrected=add(corrected,frozen)
            check(horizontal==add(corrected,scale(j,bracket(axis,v[j]))),'common noise')
            rotated+=int(horizontal!=corrected)
    return missed,rotated


def unit(rng):
    z=[Q(rng.randrange(-7,8),5) for _ in range(3)]
    r=dot(z,z)
    return ((1-r)/(1+r),*(2*u/(1+r) for u in z))


if __name__=='__main__':
    rng=Random(261227)
    tests=parts=wrong1=wrong2=0
    for m in (1,2,3,4,6):
        for repeat in range(2):
            x=[unit(rng) for j in range(m)]
            params=[[scale(Q(1,2),unit(rng)) for j in range(m)] for c in range(2)]
            a,b=test(x,params)
            wrong1+=a
            wrong2+=b
            tests+=m
            parts+=3*m*(m-1)
    print('rational drift vectors',tests,'posterior columns',parts,'innovation columns',3*tests)
    print('failed if missing mixed derivative',wrong1,'if missing common rotation',wrong2)
    check(wrong1>0 and wrong2>0,'negative controls')
