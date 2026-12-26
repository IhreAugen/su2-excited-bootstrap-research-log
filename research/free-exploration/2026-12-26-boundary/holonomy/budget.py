"""Rational bounds used in the controlled observation estimates."""
from fractions import Fraction as Q
from math import isqrt
from winding import check,up


def constants():
    B=Q(9,2)
    c=13
    check(2*Q(22,7)**2<B**2 and 4*Q(22,7)**2*Q(99,70)<56,'log slope')
    check((1+Q(2,3)**2)**2>2,'adjoint')
    check(2*B**2<=41 and 8*B<=41,'gradient')
    # E exp(3|xi|/8+|xi|^2/8) <= exp(9/32) * 2^(3/2)
    check(8/(1-Q(9,32))**2<16 and 128*B**2==2592,'Gaussian')
    for h in range(13):
        joint=Q(2,13*(26-h))
        check(1<=joint*169<=2,'retention')
    check(24*16*Q(4,6)<=4**4,'fourth moment')
    check(224<(21-6)**2 and B**2+Q(13,4)<24,'ordered pair')
    area=21*B**2*c+144*3*24
    rectangle=17*B**2*c+145*24
    check(area<=16000 and rectangle<=8000,'mixtures')
    print('area',area,'rectangle',rectangle)
    N=2*(8000+16*c*B**2)
    initial2=Q(7*c,4)*B**2
    check(N<=25000 and initial2<22**2,'filter terms')
    check(Q(1,2)*(1+Q(1,8))<=Q(9,16),'common rotation')
    check(8*(25000-22-16001)**2>25000**2,'absorption')
    print('observation noise <=',N,'initial squared <=',initial2,'packet <=',100000)
    return B


def table(B):
    # Exact rational display bounds use log(1+y) <= y. Exponential tails
    # are capped at k=256 solely to get shorter rational integers.
    for n in [10**j for j in (12,14,16,18,20,22,24)]:
        k=min(256,(n+12)//13)
        J=n.bit_length()
        D=36*Q(2,3)**(k-2)+Q((9+200000*J)**2*2,n)
        scale=10**8
        x=min(Q(1),8*D)
        rho=min(scale,isqrt(x.numerator*scale**2//x.denominator)+1)
        check(Q(rho,scale)**2>=x,'square root')
        print('T 1 m',n,'J',J,'rho <=',up(Q(rho,scale),8))
    for k in [16,32,64,128]:
        # Separate n=1 from n>=2 for the initial spin bound
        initial=4*Q(2,3)**k+36*Q(3,7)**(k-2)
        D=initial+Q(7,10000)*B**2
        scale=10**8
        rho=min(scale,isqrt((8*D).numerator*scale**2//(8*D).denominator)+1)
        print('one color T 1/10000 m',k,'rho <=',up(Q(rho,scale),8))


if __name__=='__main__':
    table(constants())
