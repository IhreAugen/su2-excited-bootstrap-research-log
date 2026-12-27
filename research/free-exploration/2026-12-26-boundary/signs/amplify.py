"""Independent tests of the counterexample, no empirical fitting.

Even moments of a Haar component from its sin^2(theta) measure. Repeated
convolution gives a lower bound on the partition function, independently
of the linear tangent in AMPLIFY. A separate exact binomial example checks
the normalization of the whole-array sign diagnostic.
"""
from fractions import Fraction as F
from math import comb, factorial


def need(x):
    if not x:
        raise ArithmeticError("block amplification")


def multiply(u,v):
    return [sum(u[i]*v[j-i] for i in range(j+1)) for j in range(len(u))]


def partition():
    power=80
    m=F(1)
    series=[m]
    for j in range(1,power+1):
        m*=F(2*j-1,2*j+2)
        series.append(m/factorial(2*j))
        need(series[-1]==F(1,4**j*factorial(j)*factorial(j+1)))
    for k in range(1,11):
        b=2**k
        series=multiply(series,series)
        if b<32:
            continue
        z=sum(series[j]*factorial(2*j)*F(5,2*b)**j/factorial(j)
              for j in range(power+1))
        # e^(10/b) <= 1/(1-10/b) for b>10.
        upper=b/((1-F(10,b))*z)
        print("block",b,"Z floor",int(z),"trial energy upper (1e-8)",-((-upper*10**8)//1))


def votes():
    # Binary agreements at a prescribed bias, not estimates for the S^3 model.
    p=F(3,4)
    for b in [1,2,4,8,16,32,64,128]:
        q=error=F(0)
        for k in range(b+1):
            a=p**k*(1-p)**(b-k)
            d=p**(b-k)*(1-p)**k
            q+=comb(b,k)*2*a*d/(a+d)
            error+=comb(b,k)*min(a,d)/2
        need(2*error <= q <= 4*error)
        print("binary",b,"q floor (1e-12)",(q*10**12)//1)


if __name__=="__main__":
    need(F(1,32)-F(1,2*32**2)-F(1,40) > F(1,200))
    partition()
    votes()
