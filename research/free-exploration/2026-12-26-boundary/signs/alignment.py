"""Rational one-sided bounds for the cap, action and speed comparisons."""
from fractions import Fraction as F
from math import factorial


def require(x):
    if not x:
        raise ArithmeticError("alignment check")


def g(x):
    return F(3,64)*x*x/(1-x*x)


def main():
    c=F(24,25)
    # sqrt(1+c)=7/5, sqrt(1-c)=1/5, pi < 22/7
    p=4*F(7,5)*F(1,125)/(3*F(22,7))
    log_upper=F(134,25)
    require(p>F(1,211))
    require(sum(log_upper**j/factorial(j) for j in range(21))>211)
    r=1-F(3,5)*(1-c)
    require(r==F(122,125))
    print("cap mass lower",p,"mean lower",r,"log cost upper",log_upper)
    for a in (F(1,4),F(1,2),F(3,4),F(9,10),F(361,392)):
        y=r*r*a
        cert=2*g(y)
        # Smallest integer certified by these bounds for exponent 4/5.
        length=1+(log_upper+F(4,5))//cert
        require(cert*length>log_upper+F(4,5))
        print("target",a,"block length",length,"rate per site-time",cert)
    require(48*g(r*r*F(9,10))-log_upper>F(4,5))
    margin=F(361,392)-F(24,1200)-F(9,10)
    require(margin>0)
    # The coefficient 3/64 comes from two independent estimates.
    require(F(12**2,4*48*16)==F(3,64))
    print("speed margin",margin,"energy floor at gamma=1",F(1,400*24**2))


if __name__=='__main__':
    main()
