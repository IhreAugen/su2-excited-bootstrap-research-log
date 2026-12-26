"""Fourier contraction of long Wilson words in space and on a time mesh."""
from fractions import Fraction as Q
from math import factorial,isqrt
from bounds import check,sqrt_up,up


def kappa(h):
    # C=4. Two-sided room h/2 with endpoint constraints. None: infinite room.
    m=Q(isqrt(2*10**24),10**12)
    t=m+Q(1,10**12)
    if h is None:return 4*t
    L=sum((m*h)**j/factorial(j) for j in range(48))
    return up(4*t*(L+1)/(L-1))


def norm(n,K,fisher=None):
    r=K/(K+n*(n+2))
    if fisher:
        r=min(r,fisher/(fisher+(n+2)**2))
    return sqrt_up(r)


def error(m,K,I=None,cut=40):
    # Each Fourier block has multiplicity (n+1)^2 in the density bound.
    # Bound the tail by the integral of (sqrt(K))^m (x+1)^(2-m).
    check(m>3,'tail')
    e=sum((j+1)**2*norm(j,K,I)**m for j in range(1,cut+1))
    return e+sqrt_up(K)**m*Q(1,(m-3)*(cut+1)**(m-3))


def fisher():
    # Barrier in charged/README for one forced link without a free endpoint.
    H=4
    b=Q('.383')
    c=Q('7.403')
    t=Q('3.37')
    A=(1+b)*b*b/6
    B=(1+b)*(1-b*c/3)-2*H*b*b/t
    D=(1+b)*c*c/6-H*(9+t*t)/(2*t)
    check(4*A*D>B*B and 1+b>2*H*b*b/t,'Fisher tangent')
    return 2*c/(1+b/2)


def bound(m,K,I=None):
    # Supremum density error and L2-density control.
    d=error(m,K,I)
    l2=error(2*m,K,I)
    z=min(d*d,l2/(1-d+l2)) if d<1 else Q(1)
    return d,l2,sqrt_up(z)


def multiple(d,l2,p):
    # For a product of p densities, E(1/rho) <= (1 + l2/(1-d))^p.
    # Use (1+x)^p <= 1/(1-p*x) for a short rational certificate.
    if d>=1:return Q(1)
    return min(Q(1),sqrt_up(p*l2/(1-d)))


def main():
    f=fisher()
    print('time-unpinned Fisher <=',up(f))
    for h in [None,Q(4),Q(2),Q(1),Q(1,2),Q(1,4),Q(1,8)]:
        k=kappa(h)
        I=f if h is None else None
        print('spacing',h,'K <=',up(k),'first Fourier norm <=',up(norm(1,k,I)))
        goals=[(1,1),(1,4),(16,4),(256,4),(4096,4)]
        m=4
        while goals:
            d,l2,theta=bound(m,k,I)
            while goals:
                p,r=goals[0]
                x=theta if p==1 else multiple(d,l2,p)
                if x>=Q(1,r):break
                print('  snapshots',p,'target 1/'+str(r),'m',m,'linf <=',up(d),
                      'squared-l2 <=',up(l2),'rho <=',up(x))
                goals.pop(0)
            m+=1
            check(m<=4096,'cutoff')
    print('detailed unrestricted one-time tests')
    for m in (6,8,10,12,16,20,24,32,48):
        a,b,c=bound(m,kappa(None),f)
        print(m,up(a,10),up(b,10),up(c,10))


if __name__=='__main__':
    main()
