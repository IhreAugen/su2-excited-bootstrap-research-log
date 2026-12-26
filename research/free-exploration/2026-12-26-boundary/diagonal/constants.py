"""Rational checks for the pressure derivative, residual angle and length bounds."""
from fractions import Fraction as Q
from math import factorial


def check(value, reason):
    if not value:
        raise ArithmeticError(reason)


def haar_moment(j):
    # E[x^(2j)] = Catalan(j) / 4^j for the scalar quaternion coordinate.
    return Q(factorial(2*j),4**j*factorial(j)*factorial(j+1))


def trial(r):
    z = 2*r/3
    n = 8
    num = sum(z**(2*j-1)*haar_moment(j)/factorial(2*j-1) for j in range(1,n+1))
    den = sum(z**(2*j)*haar_moment(j)/factorial(2*j) for j in range(n+1))
    tail = z**(2*n+2)/factorial(2*n+2)/(1-z/(2*n+3))
    return num/(den+tail)/2


def angle():
    R=Q(5,4)
    m=Q(4,5)
    check((8/m-Q(7,2))**2>32*R and 8/m>Q(7,2),'Gram')
    mu=27
    check(Q(1,2)+21/m<=mu,'energy')
    A=100
    check(64*R/m<=A,'skew')
    b=4
    B2=222
    check(B2>b*mu+8*R and (B2-b*mu-8*R)**2>=b*A*mu,'width')
    alpha=Q(b,b+mu)
    penalty=2*B2/m
    print('R',R,'Gram',m,'mu',mu,'skew',A,'alpha',alpha,'penalty',penalty)
    return alpha,penalty


def main():
    alpha,penalty=angle()
    left=Q(4,5)
    lower=trial(left)
    # Endpoint bound proved separately in pressure/README.md.
    upper=Q('0.45491468')
    check(lower>Q(65,1000) and upper-lower<Q(39,100),'slope')
    print('P(4/5)/(4/5) >=',float(lower),'curvature mass <=',float(upper-lower))
    for limit in (2,4,5,10,20,40,100):
        rho=alpha/(1+penalty*limit)
        print('S',limit,'residual >=',rho,'excluded length <',Q(39,100*limit))
        if limit==20:
            check(rho>1-Q('0.9999942')**2,'angle')
    print('short interval: loss at S=100',alpha/(1+100*penalty),
          'excluded length <=',Q(1,100))
    # Uniform example at zero coupling.
    check(2*Q(1,4)/3==Q(1,6),'zero')
    print('zero coupling, single orientation or all, norm',Q(1,6))


if __name__=='__main__':
    main()
