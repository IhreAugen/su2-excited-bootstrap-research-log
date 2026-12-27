"""Triangular-discrimination derivative on a nonuniform finite chain."""
from fractions import Fraction as F
from math import factorial


def require(ok):
    if not ok:
        raise ArithmeticError("conditional flow")


def opposite(i):
    return i^1


def generator(segment,n):
    Q=[]
    for i in range(n):
        row=[F(1+((i//2+1)*(j//2+3)+segment*(j//2+1)+
                   (i%2!=j%2))%7,20*n) for j in range(n)]
        row[i]=F(0)
        row[i]=-sum(row)
        Q.append(row)
    require(all(Q[i][j]==Q[opposite(i)][opposite(j)]
                for i in range(n) for j in range(n)))
    return Q


def step(p,Q):
    n=len(p)
    d=[sum(p[i]*Q[i][j] for i in range(n)) for j in range(n)]
    a=[(p[i]+p[opposite(i)])/2 for i in range(n)]
    r=[(p[i]-a[i])/a[i] for i in range(n)]
    v=sum(x*y*y for x,y in zip(a,r))
    m1=sum(x*y for x,y in zip(p,r))
    m2=sum(x*y*y for x,y in zip(p,r))
    require(m1==v and m2-m1**2==v*(1-v) and 0<v<1)
    # Differentiate sum (p-p^-)^2 / [2(p+p^-)] without using the generator identity.
    deriv=F(0)
    for i,x in enumerate(p):
        j=opposite(i)
        t,s=x-p[j],x+p[j]
        deriv+=t*(d[i]-d[j])/s-t*t*(d[i]+d[j])/(2*s*s)
    e=sum(a[i]*Q[i][j]*(r[i]-r[j])**2
          for i in range(n) for j in range(n))/2
    ep=sum(p[i]*Q[i][j]*(r[i]-r[j])**2
           for i in range(n) for j in range(n))/2
    require(deriv==-2*e and e==ep)
    require(deriv/v+deriv/(1-v)==-2*ep/(m2-m1**2))
    nxt=[x+y for x,y in zip(p,d)]
    require(sum(nxt)==1 and min(nxt)>0)
    return nxt


def main():
    for n in (2,4,6,10,14,20):
        p=[F(2*j+1,n*n) for j in range(n)]
        for s in range(1,10):
            p=step(p,generator(s,n))
        print(n,'states, 9 local derivatives checked')
    # c1=9+log(12 sqrt(3))<13.
    require(sum(F(4**k,factorial(k)) for k in range(7))>24)
    for L in (6,7,11,16):
        n=L*L
        require(F(16*n,2)*L==8*L**3)
        require(n*16*F(1,4)==4*n)
    print('volume exponent c1 below 13, free leading factor 4n')


if __name__=='__main__':
    main()
