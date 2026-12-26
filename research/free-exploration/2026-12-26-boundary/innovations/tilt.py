"""Scalar rational envelopes for an arbitrarily driven rotor on S^3."""
from fractions import Fraction as Q
from itertools import product
from math import comb,isqrt
from functools import cache
from radial import check,plus,mul,times,tail_moments,bernstein


def up(x,digits=9):
    y=10**digits
    return Q((x*y).__ceil__(),y)


def up_root(x,digits=12):
    s=10**digits
    n=isqrt(int(s*s*x))
    return Q(n+(n*n<x*s*s),s)


def decimal(x):
    return f'{float(x):.10f}'


def tilt(h):
    """Recentered positive message, Laplacian coefficient 1/2."""
    # Monotone search for rational super-solutions. Close the high tail
    # geometrically beyond degree 7. All endpoints are rechecked below.
    end=7
    q=Q(1,6)
    def step(b,w):
        j=(4*w[2]*b+w[3]*b*b/4)/(1-w[2])
        d=b*b*(1+w[2])/8
        v=[1,0]
        for n in range(2,end+1):
            t=((n-1)*b+j)*w[n-1]/2+((n+3)*b+j)*w[n+1]/2
            t+=(w[n-2]+w[n+2])*b*b/8
            v.append(up(t/(Q(n*(n+2),2)-d),10))
        return up(2*(h+j)/3,10),v+[v[-1]*q,v[-1]*q*q],j,d
    b,w=Q(),[Q(1)]+[Q()]*(end+2)
    for _ in range(300):
        c,v,j,d=step(b,w)
        if c<=b and all(x<=y for x,y in zip(v,w)):
            break
        b,w=c,v
        check(b<2 and w[2]<1,'tilt envelope not closed')
    else:
        raise ValueError('tilt iteration limit')
    # Check the differential barriers directly before bounding the tail.
    check(3*b/2>=h+j,"tilt speed")
    for n in range(2,end+1):
        t=((n-1)*b+j)*w[n-1]/2+((n+3)*b+j)*w[n+1]/2
        t+=(w[n-2]+w[n+2])*b*b/8
        check((Q(n*(n+2),2)-d)*w[n]>=t,"harmonic barrier")
    def residual(n):
        return (n*(n+2)/Q(2)-d-((n-1)*b+j)/(2*q)
                -((n+3)*b+j)*q/2-b*b/8*(q**(-2)+q**2))
    check(residual(end+2)>0 and residual(end+3)>residual(end+2),'tail')
    err=sum((i+1)*x for i,x in enumerate(w[2:end],2))+w[end]*((end+1)/(1-q)+q/(1-q)**2)
    check(err<1 and w[2]<1 and d<1,'small deviation')
    print('field',h,'tilt',b,'harmonic sizes',*w[2:end+1],'sup err <=',up(err))
    return b,err


def estimate_gap(r):
    b,l=tilt(r)
    c,u=tilt(r/2)
    # For a density proportional to exp(B), |B|<=3/2, the restricted
    # Schrodinger form minus 3 is positive on the Haar constant complement.
    h=Q(3,2)
    check(b+c<=h,'total tilt')
    mat=[[Q(1,8),-Q(3,4),-h/16],[-Q(3,4),5,-3*h/4],
         [-h/16,-3*h/4,12-3*h/2]]
    for k in range(3):
        check(mat[k][k]>0,'tilt spectral pivot')
        for j in range(k+1,3):
            mat[j]=[v-mat[j][k]*w/mat[k][k] for v,w in zip(mat[j],mat[k])]
    return 3*(1-u)*(1-l)/(1+u)/(1+l)


def envelope(r,forward):
    """Upper L2 sizes of raw mean-one forward or backward harmonics."""
    h=r*(2 if forward else 1)
    ratio=Q(1,15 if forward else 30)
    a=[Q(1),Q(),Q(),Q(),Q(),Q()]
    for _ in range(200):
        # Dini bound at the upper barrier for the first component.
        c=up_root(9+h*h*(1+a[2]))
        b=[Q(1),up((c-3)/h)]
        for n in (2,3,4):
            b.append(up(h*(a[n-1]+a[n+1])/(2*n*(n+2)-(h*a[1] if forward else 0))))
        b.append(b[-1]*ratio)
        if all(x<=y for x,y in zip(b,a)):
            break
        a=b
    else:
        raise ValueError('coefficient iteration')
    check(a[1]<1 and h*(1+a[2]-a[1]*a[1])<=6*a[1],'first bound')
    check(h*(ratio+1/ratio+a[1])<70,'higher tail')
    print('raw','past' if forward else 'future',*a[1:5])
    return a,ratio


def vertices(r):
    a,q=envelope(r,False)
    t=a[1]*Q(96,100)
    h=Q(5,8)*t*a[1]
    for x,j in product([h/t,a[1]],[0,r]):
        y=t*x-h
        check(-8*y+3*t*x+j*(x-x*y-t*(1+y-x*x))/2>=0,'lower slope')
    check(0<t*a[1]-h<a[2],'vertices')
    g,k,l,m=tail_moments(q)
    e=a[4]*(5*g+k)
    f=a[4]*(120*g+74*k+15*l+m)/3
    # Always use the positive upper endpoint of the derivative tail:
    # u' >= 0 by the maximum principle. Individual vertices need not be positive.
    for x,y in [(0,0),(h/t,0),(a[1],t*a[1]-h),(a[1],a[2]),(0,a[2])]:
        for z in (0,a[3]):
            u=(1-y-e,2*x-4*z,4*y,8*z)
            d=(2*x-4*z+f,8*y,24*z)
            check(bernstein(u)>Q(3,5),'inverse floor')
            # (1+x)^(-1) = 1 - x + ... - x^7 + x^8/(1+x).
            v=plus((1,),times(-1,u))
            inv=(Q(5,3),)
            for _ in range(8):
                inv=plus((1,),mul(inv,v))
            yield u,mul(mul(d,d),inv)


@cache
def moment(n):
    if n%2:
        return Q()
    k=n//2
    return Q(comb(n,k),4**k*(k+1))


def integrate(f):
    return sum(a*moment(i) for i,a in enumerate(f))


def cond(k):
    # Given first coordinate s, mean of y_2^{2k}.
    p=(Q(1,2*k+1),)
    for _ in range(k):
        p=mul(p,(1,0,-1))
    return p


@cache
def harmonic(j,n):
    # Angular order j=0 or 2. Gegenbauer C_{n-j}^{j+1}(s).
    if n==j:
        return (Q(1),)
    if n<j:
        return (Q(),)
    return times(Q(1,n-j),plus(times(2*n,(Q(),)+harmonic(j,n-1)),
         times(-(n+j),harmonic(j,n-2))))


def coefficients(u,g):
    # L2 of degree n of g(s)*t^2 - v*u(s), t orthogonal coordinate.
    avg=mul(g,cond(1))
    variance=plus(cond(2),times(-1,mul(cond(1),cond(1))))
    data=[]
    for n in range(len(avg)):
        p=harmonic(0,n)
        h=harmonic(2,n)
        if n>=2:
            w=integrate(mul(mul(g,h),variance))**2/integrate(mul(mul(h,h),variance))
        else:
            w=Q()
        data.append((integrate(mul(avg,p)),integrate(mul(u,p)),w))
    return data


def variance(r):
    a,ratio=envelope(r,True)
    tests=[coefficients(u,g) for u,g in vertices(r)]
    def margin(v):
        out=[]
        for data in tests:
            x,y,_=data[0]
            bound=v*y-x
            for n,(x,y,w) in enumerate(data[1:],1):
                am=a[n] if n<=4 else a[4]*ratio**(n-4)
                bound-=am*up_root((x-v*y)**2+w)
            out.append(bound)
        return min(out)
    hi=10**8
    lo=0
    while hi-lo>1:
        mid=(hi+lo)//2
        if margin(Q(mid,10**8))>0:
            hi=mid
        else:
            lo=mid
    v=Q(hi,10**8)
    check(margin(v)>0,'score variance')
    return v


def run(r):
    print('\ncoupling',r)
    lam=estimate_gap(r)
    v=variance(r)
    k=up_root(v/lam,8)
    check(k<Q(2,5),'innovation')
    b=2*k/(1-k*k)
    angle=2*b/(1+b*b)
    print('Poincare >=',-up(-lam,8),'score variance <=',v,'k <=',k)
    print('ratio <=',up(b,8),'HGR <=',up(angle,8),decimal(up(angle,8)))
    return angle


if __name__=='__main__':
    for j in [1,Q(11,10),Q(23,20),Q(6,5),Q(5,4)]:
        run(Q(j))
