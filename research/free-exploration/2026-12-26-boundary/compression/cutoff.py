"""One-time electric cutoff: explicit constants, no matrix assumed to pass."""
from fractions import Fraction as Q
from math import factorial,isqrt


def require(ok,name):
    if not ok:
        raise ArithmeticError(name)


def root(x,p=10**12):
    n=isqrt(int(p*p*x))
    return Q(n+(n*n<p*p*x),p)


def exp_upper(x,n=18):
    require(0<=x<n+2,'Taylor bound')
    return sum(x**j/factorial(j) for j in range(n+1))+x**(n+1)/factorial(n+1)/(1-x/(n+2))


def lower_cosh(x):
    return sum(x**(2*j)/factorial(2*j) for j in range(64))


Y=Q(5,4)
C=sum((-1)**j*Y**(2*j)/factorial(2*j) for j in range(6))
PI=Q(314159,100000)
require(C>Q(31,100),'cosine')
# Integral of exp(2 y |t|) |k(t)|^2 by Plancherel and cosh >= 1+x^2/2.
EM=exp_upper(1-C)/Q(isqrt(int((PI*C/2)*10**24)),10**12)


def velocity(L,M,B,k0,k):
    """Find a certified speed s for the analytic multiplier on the Hodge operator."""
    require(0<=k0<k and L>0,'test')
    # a fixed, modest flat high-frequency error. A is an integer.
    a=1
    while lower_cosh(Q(a))<1+2*(B+8):
        a+=1
    require(sum(Q(8)**j/factorial(j) for j in range(22))>2900,'flat reduction')
    def loss(s):
        b=L/(2*s)
        require(b<Y,'weighted propagation')
        j=root(EM/(Y*(Y-b)*(2*Y-b)))
        return (j+Q(1,2900*a))*(M+L*k0)/s
    lo,hi=Q(1),Q(1)
    while 2*Y*hi<=L or loss(hi)**2>k*k-k0*k0:
        hi*=2
    for _ in range(52):
        m=(lo+hi)/2
        if 2*Y*m<=L or loss(m)**2>k*k-k0*k0:
            lo=m
        else:
            hi=m
    s=Q(hi.__ceil__())
    require(k0**2+loss(s)**2<=k**2,'tail error')
    return a,s,loss(s)**2


def arithmetic(x,y,k0,k):
    # x is observed link count, y hidden link count.
    L=Q(32,3)*root(Q(y))
    M=Q(16,3)*root(Q(x))
    B=Q(32*y,3)
    a,s,loss=velocity(L,M,B,k0,k)
    return a,s,(a*s)**2,loss


def rectangle(a,b,c):
    # Spatial chain along the first direction, complete incident stars.
    x=2*b*c+b+c
    return x,(a+1)*b*c+(a-1)*x


def record(label,shape,k0,k):
    x,y=rectangle(*shape)
    a,s,cut,loss=arithmetic(x,y,k0,k)
    print(label,'box',*shape,'x',x,'y',y,'k0',k0,'k',k,'A',a,'s',s,'cutoff',cut,
          'total K <=',Q(((k0*k0+loss)*10**9).__ceil__(),10**9))


def main():
    print('Fourier weighted L2 bound <=',Q((EM*10**10).__ceil__(),10**10))
    record('pilot',(5,3,3),Q(31,100),Q(21,50))
    record('pilot',(5,3,3),Q(7,25),Q(3,10))
    for n,k0,k in [(6,Q(7,25),Q(3,10)),(12,Q(7,20),Q(21,50)),
                   (24,Q(2,5),Q(13,25))]:
        b=n-2
        require(2*k/(1-k*k)<{6:Q(66017,10**5),12:Q(102431,10**5),
                                24:Q(144372,10**5)}[n],'angle margin')
        for thin in [True,False]:
            width=lambda t:((t+1)//2*(b+1)+t//2) if thin else t*(b+1)
            for x,y in [(49,49),(3,49),(3,3)]:
                record(('thin' if thin else 'thick')+str(n),(width(5),width(x),width(y)),k0,k)


if __name__=='__main__':
    main()
