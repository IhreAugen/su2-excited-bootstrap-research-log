"""One-link low-energy electric cutoff check with rational upper bounds.
Run with Python 3.10+; all reported PASS tests use exact fractions.
The floating-point math is only a search heuristic for the test value s.
"""
from fractions import Fraction as F
from math import isqrt, sqrt, asinh

def require(ok):
    if not ok:
        raise ArithmeticError("rational check failed")

def root_up(x, bits=72):
    x=F(x)
    a=1<<bits
    i=isqrt(x.numerator*a*a//x.denominator)
    y=F(i+1,a)
    require(y*y>=x)
    return y

def coshm1_up(x):
    x=F(x); require(0<=x<4)
    t=F(1); a=F(0)
    for i in range(1,20):
        t*=x*x/((2*i)*(2*i-1)); a+=t
    return a+t*x*x/(40*39)/(1-x*x/(42*41))

def upper2(b,Lambda,n,s):
    # n=2J is the FIRST EXCLUDED doubled spin.
    require(s>0 and n>0)
    d=2*s*root_up(Lambda)+8*root_up(2*b)*coshm1_up(s/4)-s*n
    if d>=0:
        return F(1)
    # 1/R_J <= (n+1) exp(-ns). Bound exp(d) using lower Taylor sum.
    # Round the exponent toward zero first to reduce integer sizes.
    D=F(int((-d)*10**12),10**12)
    term=v=F(1)
    for i in range(1,110):
        term*=D/i; v+=term
    return min(F(1),F(n+1)/v)

def old(b,Lambda,n):
    t=F(1)
    for i in range(1,n+1):
        c=F(i*(i+2),4)
        if c>Lambda: t=min(F(1),b*t/(c-Lambda))
    return t

def find(R,Lambda=F(1),tol=F(1,10**6)):
    b=F(4)*R
    for n in range(1,5000):
        # Replacing the character average by its highest-weight term is safe.
        s=F(max(1,min(15999,round(4000*asinh((n/2-sqrt(Lambda))/sqrt(2*b))))),1000)
        v=upper2(b,Lambda,n,s)
        if v<=tol**2:
            break
    else: raise ArithmeticError("search limit")
    t=F(1)
    for i in range(1,50000):
        c=F(i*(i+2),4)
        if c>Lambda: t=min(F(1),b*t/(c-Lambda))
        if t<=tol: break
    else: raise ArithmeticError("search limit")
    require(v<=tol**2 and old(b,Lambda,i)<=tol and old(b,Lambda,i-1)>tol)
    print(f"r={str(R):>5}  old J={str(F(i,2)):>6}  new J={str(F(n,2)):>5}  s={str(s):>9}  certified squared norm <= {float(v):.5e} (display rounded)")
if __name__=="__main__":
    print("d=3, Lambda=1, one link, operator norm <= 1e-6, J=first excluded spin")
    for r in [1,10,100,1000,10000]:
        find(F(r))
