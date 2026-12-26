"""Independent ambient-gradient and Hessian assembly on monomials.

Compare with the full rational rectangular matrices, including off-cutoff
couplings, after the Haar change of basis used by the main verifier.
"""
from functools import cache
from fractions import Fraction as Q
from math import comb, factorial
from coercive import basis, form
from radial import VERTICES, check


@cache
def disk(i,j,k):
    # First two coordinates uniform in the unit disk. Separate radius and angle.
    if (i|j)&1:
        return Q()
    a,b=i//2,j//2
    angular=Q(comb(2*a,a)*comb(2*b,b),4**(a+b)*comb(a+b,a))
    radial=Q(1,(a+b+k+1)*comb(a+b+k,k))
    return angular*radial


def order(p,w):
    m=1
    for r,s in zip(p,w,strict=True):
        if s>r:
            return 0
        m*=comb(r,s)*factorial(s)
    return m


@cache
def ambient(p,q,i,j):
    a,b,k=p
    c,d,l=q
    check(k==l,'mode')
    n,m=sum(p),sum(q)
    I=a+c+i
    J=b+d+j
    raw=disk(I,J,k)
    total=[Q(),Q()]
    for r in (1,2):
        for t in range(r+1):
            for s in range(r+1-t):
                u=r-t-s
                seq=(t,s,u)
                coeff=order(p,seq)*order(q,seq)*2**u*comb(r,t)*comb(r-t,s)
                if coeff:
                    total[r-1]+=coeff*disk(I-2*t,J-2*s,k-u)
    grad,hes=total
    tangential=grad-n*m*raw
    projected=hes-2*(n-1)*(m-1)*grad+n*m*(n*m+2)*raw
    for t,s in [(2,0),(0,2)]:
        c=m*order(p,(t,s,0))+n*order(q,(t,s,0))
        if c:
            projected-=c*disk(I-t,J-s,k)
    return tangential,projected


@cache
def coefficients(k,x,y):
    f=basis(k)[x][2]
    g=basis(k)[y][2]
    ans=[]
    for i in range(4):
        for j in range(int(i<3)+1):
            v,w=Q(),Q()
            for p,c in f.items():
                for q,d in g.items():
                    a,b=ambient((*p,k),(*q,k),i,j)
                    v+=a*c*d
                    w+=b*c*d
            ans.append((i,j,v,w))
    return ans


def direct_weights(a,b,i,j):
    U=[986,329,36,0]
    V=[-286,350,75,0]
    T=[345,-205,75,0]
    if j:
        return Q(V[i],1000)*b,Q(U[i],2000)*b
    return (Q(V[i]*1000-141*T[i],10**6)+a*V[i-1]/1000,
            Q(859*U[i],2*10**6)+a*U[i-1]/2000)


if __name__=='__main__':
    all_entries=0
    for k in range(4):
        count=0
        for a,b in VERTICES:
            table=form(k,a,b)
            weight={(i,j):direct_weights(a,b,i,j) for i in range(4) for j in (0,1)}
            for x,row in enumerate(table):
                for y,value in enumerate(row):
                    s=sum(w*weight[i,j][0]+v*weight[i,j][1] for i,j,w,v in coefficients(k,x,y))
                    check(s==value,('ambient',k,a,b,x,y))
                    count+=1
        print('mode',k,'verified',count,'rational matrix entries')
        all_entries+=count
    print('total',all_entries)
