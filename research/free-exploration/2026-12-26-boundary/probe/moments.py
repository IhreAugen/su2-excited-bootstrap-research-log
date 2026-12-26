"""Cubic path sum rule. Independent finite representations and free circle formulas."""
from fractions import Fraction as F
from itertools import product
from math import exp,sqrt,fsum
from functools import lru_cache


def check(q,msg):
    if not q: raise ArithmeticError(msg)


# Word coordinates are quaternion basis elements I,T_1,T_2,T_3. Tensor factor
# zero is the auxiliary matrix. On the other factors J(T_a) acts as -T_a.
def times(a,b):
    m=1
    word=[]
    for u,v in zip(a,b):
        if u and v and (u==v or v%3+1==u):m=-m
        word.append(u^v)
    return m,tuple(word)


def add(*terms):
    out={}
    for x in terms:
        for w,t in x.items():out[w]=out.get(w,0)+t
    return {k:v for k,v in out.items() if v}


def scale(b,A):return {w:t*b for w,t in A.items() if t*b}


def mul(A,B):
    out={}
    for u,a in A.items():
        for v,b in B.items():
            c,w=times(u,v)
            out[w]=out.get(w,0)+a*b*c
    return add(out)


def comm(A,B):return add(mul(A,B),scale(-1,mul(B,A)))


def trace(A):return {w:t for w,t in A.items() if not w[0]}


def finite(n,active):
    def basis(j,a):
        w=[0]*(1+n)
        w[j]=a
        return {tuple(w):1 if j==0 else -1} if j==0 or j in active else {}
    A=range(1,4)
    B=range(1,n+1)
    def Y(i,a):return add(*(basis(j,a) for j in B if j>=i))
    def X(a):return add(*(Y(i,a) for i in B))
    def dot(i,j):return add(*(mul(Y(i,a),Y(j,a)) for a in A))
    R=scale(F(1,2),add(*(mul(basis(0,a),X(a)) for a in A)))
    h=scale(F(-1,4),add(*(dot(i,i) for i in B)))
    RR=mul(R,R)
    check(trace(RR)==scale(F(-1,4),add(*(dot(i,j) for i,j in product(B,repeat=2)))),'quadratic')
    check(trace(mul(R,RR))==scale(F(1,4),add(*(scale(2*j-1,dot(i,j))
                                             for i,j in product(B,repeat=2)))),'cubic')
    double=scale(F(1,2),trace(comm(R,comm(h,R))))
    def cf(i,j):
        if i==j:return -2*(i-1)
        return 2*abs(i-j)+1-2*min(i,j)
    check(double==scale(F(1,4),add(*(scale(cf(i,j),dot(i,j))
                                     for i,j in product(B,repeat=2)))),'double kinetic')
    return len(R),len(h),len(double)


def third(n,k,j,c,r,w):
    z=[k,(k-j/2)/5,(k-j-c/2)/25]
    kap=n*k+2*sum((n-d)*z[d] for d in range(1,n))
    b=n*(n-1)*k-2*sum((n-d)*(3*d-n)*z[d] for d in range(1,n))
    mu=.75*n
    eta=n+2*sum((n-d)/5**d for d in range(1,n))
    return mu**3+(3*mu-n)*kap+b+1.5*r*eta*w


def C(j):return j*(j+2)*.25


def z(j,t):return fsum((l+1)*exp(-C(l)*t) for l in (j-1,j+1) if l>=0)/(2*(j+1))


def Z(T,K):return fsum((j+1)**2*exp(-C(j)*T) for j in range(K))


def pair(t,u,T,K):
    return fsum((j+1)**2*exp(-C(j)*(T-t-u))*z(j,t)*z(j,u) for j in range(K))/Z(T,K)


@lru_cache(None)
def rho(t,T,K=20):return pair(t,0,T,K)


@lru_cache(None)
def local(n,s,g,T,K=20):
    # Two-dimensional invariant subspace, using the orthonormalized pair basis.
    a=pair(s,s,T,K)
    h=.5*rho(2*s,T,K)
    b=pair(g,T-2*s-g,T,K)
    B=(2*h-a)/sqrt(3)
    D=(4*b-4*h+a)/3
    v,u=1,0
    for i in range(n):v,u=a*v+B*u,B*v+D*u
    return v-rho(s,T,K)**(2*n)


def audit():
    for n in (1,2,3,4,5,6):
        print('tensor n',n,'support sizes R,h,double',finite(n,range(1,n+1)))
        for i in range(1,n+1):finite(n,[i])
        for i in range(1,n+1):
            for j in range(i+1,n+1):finite(n,[i,j])
    # Differentiate free thermal spectral sum by energy differences directly.
    for T in (1.25,4,12,24):
        K=22
        k=fsum((j+1)**2*exp(-C(j)*T)*C(j) for j in range(K))/Z(T,K)
        weights=[]
        for j in range(K):
            for l in (j-1,j+1):
                if l>=0:
                    p=(j+1)*(l+1)*exp(-C(j)*T)/(2*Z(T,K))
                    weights.append((p,C(l)-C(j)))
        m=[fsum(p*d**i for p,d in weights) for i in range(4)]
        check(abs(m[0]-1)<1.e-14 and abs(m[1]-.75)<1.e-14,'free normalize')
        check(abs(m[2]-.75**2-k)<1.e-14,'free curvature')
        err=[]
        for n in (1,2,3):
            cubic=n*m[3]+3*n*(n-1)*m[2]*m[1]+n*(n-1)*(n-2)*m[1]**3
            err.append(abs(cubic-third(n,k,2*k,-2*k,0,0)))
        check(max(err)<1.e-12,'free thermal third moment')
        print('free T',T,'k %.12g max third-order error %.3g'%(k,max(err)))
    for s,g in product([.125,.25,.375,.5,.75,1],[0,.125,.25,.375,.5,.75,1,1.5,2]):
        x=local(3,s,g,12)
        check(abs(local(3,s,g,12,10)-x)<1.e-13,'heat truncation')
        check(x>=0,'circle reflection')
        check(abs(local(3,s,g,100))<1.e-14,'ground free')
    for s in [.125,.25,.375,.5,.75,1]:
        print('T12 s',s,'one mean and xyz connected g=0,1,2',
              ' '.join('%.11g'%x for x in (rho(s,12),*(local(3,s,g,12) for g in (0,1,2)))))


if __name__=='__main__':audit()
