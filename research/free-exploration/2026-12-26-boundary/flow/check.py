"""Rational checks of trace certificates and matching abstract lower examples."""
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path
import json


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def derivative_ratio(h, diagonal):
    """Bareiss elimination to first order. Check every pivot and division."""
    n=len(h)
    a=[row[:] for row in h]
    d=[[0]*n for i in range(n)]
    for i,x in enumerate(diagonal):
        d[i][i]=x
    prev,dp=1,0
    for k in range(n):
        p,q=a[k][k],d[k][k]
        require(p>0,'not positive definite')
        for i in range(k+1,n):
            for j in range(i,n):
                x,r=divmod(p*a[i][j]-a[i][k]*a[k][j],prev)
                require(r==0,'nonintegral minor')
                dx,r=divmod(p*d[i][j]+q*a[i][j]-d[i][k]*a[k][j]
                            -a[i][k]*d[k][j]-x*dp,prev)
                require(r==0,'nonintegral derivative')
                a[i][j]=a[j][i]=x
                d[i][j]=d[j][i]=dx
        prev,dp=p,q
    return Q(dp,prev)


def example(h,z,w):
    """Lower bound on achievable squared overlap for the given reference Gram."""
    n=len(h)
    den=prod(x*x for x in z)
    t=[den//(x*x) for x in z]
    # d = H times (den / max(z_i,z_j)^2)
    d=[[sum(row[j]*t[min(i,j)] for j in range(n)) for i in range(n)] for row in h]
    rho=Q(0)
    for k in range(n):
        bound=sum(Q(abs(sum(d[k][i]*h[i][j] for i in range(n))),
                    den*z[k]*z[j]*w[k]*w[j]) for j in range(n))
        rho=max(rho,bound)
    c=min(Q(d[i][i],den*w[i]) for i in range(n))
    require(rho>0 and c>0,'invalid matching example')
    return c*c/rho


def bounds(item,scale):
    r=Q(item['r'])
    z,w,a,f=(item[k] for k in ['z','w','a','flow'])
    n=len(z)
    require(n>=2 and len(w)==len(a)==n and len(f)==n-1,'size')
    require(all(len(row)==n-i-1 for i,row in enumerate(f)),'row size')
    require(all(type(i) is int for i in z+w+a+sum(f,[])),'integer')
    require(0<r<1 and z[0]==scale and z[-1]==r*scale and min(w)>0,'endpoints')
    require(all(x>=y for x,y in zip(z,z[1:])),'monotone')
    h=[[0]*n for i in range(n)]
    net=[0]*n
    for i in range(n):
        h[i][i]=a[i]*z[i]**2
    for i,row in enumerate(f):
        for j,value in enumerate(row,i+1):
            require(value>=0,'negative flow')
            net[i]+=value
            net[j]-=value
            h[i][j]=h[j][i]=-value*z[i]**2
    require(net[0]==-net[-1]>0 and all(v==0 for v in net[1:-1]),'flow')
    t=sum(a)-2*sum(map(sum,f))
    u=derivative_ratio(h,[(x*v)**2 for x,v in zip(z,w)])
    upper=t*u/sum(w)**2
    lower=example(h,z,w)
    require(t>0 and 0<lower<=upper<1,'bracketing')
    return lower,upper


def sqrtstr(x,up=False,places=8):
    p=10**places
    a=isqrt(int(x*p*p))
    if up and a*a<x*p*p:
        a+=1
    return str(a//p)+'.'+str(a%p).zfill(places)


def main(path):
    inp=json.loads(path.read_text())
    s=inp['scale']
    require(type(s) is int and s>0,'scale')
    print('rho planes c_lo c_hi b_lo b_hi')
    for item in inp['tests']:
        l,u=bounds(item,s)
        print(item['r'],len(item['z']),sqrtstr(l),sqrtstr(u,True),
              sqrtstr(1/u-1),sqrtstr(1/l-1,True))


if __name__=='__main__':
    import sys
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('tests.json'))
