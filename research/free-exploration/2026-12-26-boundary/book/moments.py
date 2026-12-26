"""Haar norms of monomials and their first and second variations on S^3."""
from fractions import Fraction as Q
from math import factorial,comb,prod
from functools import cache

# The variables are s=z.x, t=z.y, w=x.y, h=v.x and g=v.y. Unit v is
# tangent at z. Vectors are represented in the redundant frame v,P_z x,P_z y.
zero=(0,)*5
def unit(i):
    return tuple(int(i==j) for j in range(5))


def add(*p):
    out={}
    for f in p:
        for j,c in f.items():
            out[j]=out.get(j,0)+c
    return {j:c for j,c in out.items() if c}


def mul(*p):
    out={zero:1}
    for f in p:
        if isinstance(f,int):
            f={zero:f}
        temp={}
        for a,u in out.items():
            for b,c in f.items():
                j=tuple(i+k for i,k in zip(a,b))
                temp[j]=temp.get(j,0)+u*c
        out=temp
    return {j:c for j,c in out.items() if c}


def diff(f,i):
    return {tuple(x-y for x,y in zip(j,unit(i))):a*j[i] for j,a in f.items() if j[i]}


@cache
def sphere(a,b,c,d):
    # Independent coordinate reflections kill any odd exponent.
    if (a|b|c|d)&1:
        return Q()
    m=(a+b+c+d)//2
    return Q(prod(prod(range(1,j+1,2)) for j in (a,b,c,d)),2**m*factorial(m+1))


@cache
def monomial(i,j,k,l,m):
    ans=Q()
    if ((i+k+l)|(j+k+m))&1:
        return ans
    for a in range(k+1):
        for b in range(k-a+1):
            for c in range(k-a-b+1):
                d=k-a-b-c
                r=comb(k,a)*comb(k-a,b)*comb(k-a-b,c)
                ans+=r*sphere(i+a,l+b,c,d)*sphere(j+a,m+b,c,d)
    return ans


def mean(f):
    return sum((c*monomial(*e) for e,c in f.items()),Q())


s,t,w,h,g=[{unit(i):1} for i in range(5)]
one={zero:1}
def gram(a,b,c):
    return add(c,mul(-1,a,b))


def norms(a,b,c):
    """Squared norms under independent Haar; see the energy proof."""
    p={(a,b,c,0,0):1}
    S=add(mul(h,diff(p,0)),mul(g,diff(p,1)))
    A=mul(-1,add(mul(s,diff(p,0)),mul(t,diff(p,1))))
    X=diff(S,0)
    Y=diff(S,1)
    H=add(A,mul(h,X),mul(g,Y))
    HH=add(mul(A,A),mul(X,X,gram(s,s,one)),mul(Y,Y,gram(t,t,one)),
           mul(2,X,Y,gram(s,t,w)),mul(2,A,h,X),mul(2,A,g,Y))
    def fast(i,j,u,b,v,e):
        # Local independent variables u = x.z, b = x.v, w = x.y
        # (or the exchanged frame for y). Frozen v here is y.z, e is y.v.
        l,m,n=diff(S,i),diff(S,j),diff(S,2)
        rad=add(mul(l,u),mul(m,b),mul(n,w))
        cross=add(m,mul(n,e),mul(-1,b,rad))
        square=add(mul(l,l),mul(m,m),mul(n,n),mul(2,l,n,v),mul(2,m,n,e),mul(-1,rad,rad))
        return mean(cross),mean(mul(cross,cross)),mean(square)
    u=fast(0,3,s,h,t,g)
    v=fast(1,4,t,g,s,h)
    if mean(H)!=0:
        raise ArithmeticError("nonzero averaged slow Hessian")
    return mean(p),mean(mul(p,p)),mean(mul(H,H)),mean(HH),u,v
