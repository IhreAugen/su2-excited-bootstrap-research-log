"""Exact scalar bounds for closed plaquette measurements vs their whole exterior."""
from fractions import Fraction as Q
from math import factorial,isqrt


def check(x,label):
    if not x:
        raise ArithmeticError(label)


def up(x,n=8):
    return Q((10**n*x).__ceil__(),10**n)


def sqrt_up(x,n=12):
    check(x>=0,'square root')
    s=10**n
    z=isqrt(int(x*s*s))
    return Q(z+(z*z<x*s*s),s)


def angle(frac):
    check(0<frac<=1,'residual variance fraction')
    return up(sqrt_up(1-frac))


def exp_down(x):
    check(0<=x<=10,'Taylor range')
    val=sum((-x)**i/factorial(i) for i in range(36))
    check(val>0,'Taylor')
    return val


Z=Q(373,1000)
W=Q(818,10000)
ZC=Z+Q(1815,10000)
var=Z-W*W
single_m=4*(1-Z)
single_v=2+24*(1+Z)/single_m
sheet_m=4*(1-ZC)
sheet_v=max(2+12*(2+2*Z)/sheet_m,2+12*(2+3*Z)/single_m)


def shape(T,u,v,C):
    # Trapezoid on [-T/2,T/2], linear ramps of length u*T.
    check(T>0 and 0<u<=Q(1,2),'trapezoid')
    p=1-u
    s=1-4*u/3
    y=(Q(1,4)-u/2+u*u/3)/p
    b2=(v+4/(u*T)+C*T*s)/(2*T*s)
    # residual density >= m * a / (2*(b^2+omega^2))
    a=p*p/s*exp_down(T*v*y/2)
    check(0<a<1,'profile')
    return a,b2


def examples(v,C,m,level):
    for om,t,u in [('0.1','.58','.5'),('0.5','.58','.5'),('1','.56','.5'),
                   ('2','.55','.5'),('4','.50','.47'),('10','.36','.41'),
                   ('100','.14','.2'),('1000','.05','.08')]:
        f=Q(om)
        a,b2=shape(Q(t),Q(u),v,C)
        ratio=a*f*f/(b2+f*f)
        print('temporal |omega| >=',om,'T,u',t,u,'rho <=',angle(ratio))
    # All of a finite time window. Round b up to an integer, preserving the lower bound.
    T,u=Q('.35'),Q('.5')
    a,b2=shape(T,u,v,C)
    b=Q(sqrt_up(b2).__ceil__())
    check(b*b>=b2,'comparison')
    print('T,u',T,u,'a >=',-up(-a),'b',b)
    for duration in [Q(1,4),1,4,8,32]:
        rho=angle(a/(1+4*b*level*(1+b*duration/2)/m))
        cz=angle(a/(1+b*b*duration**2/8+b*duration/2))
        print('window length',duration,'rho <=',rho,'zero sum rho <=',cz)


def main():
    # L>=6. The length-L winding Wilson rectangle is linear in a normal edge.
    check(Q(633,1000)**2>Q(6,15),'winding')
    a=Q('.7462')
    t=Q(7,8)
    check(a>=Q('.455') and a**6/(5*t**4)+(2*t/5)**2<=ZC-Z,'finite-volume rectangle')
    print('winding contraction',a,'gradient cross term <=',ZC-Z)
    check(sheet_v<27 and single_v<Q('15.14'),'derivative ratios')
    for name,m,v,c in [('one',single_m,single_v,7),('plane',sheet_m,sheet_v,10)]:
        print(name,'m >=',m,'v <=',up(v),'C',c,'V <=',var,'(one or high transverse)')
        r=m/(v+2*sqrt_up(Q(2*c)))
        print('one time residual >=',-up(-r),'rho <=',angle(r/var))
        if name=='plane':
            for factor in (3,9,25,100):
                print('transverse factor',factor,'rho <=',angle(r/(factor*var)))
        examples(v,c,m,var)


if __name__=='__main__':
    main()
