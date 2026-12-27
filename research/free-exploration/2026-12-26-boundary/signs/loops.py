"""Independent rational checks for the open and closed time comparison."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def require(ok):
    if not ok:
        raise ArithmeticError('window test')


def mv(mat,x):
    return tuple(sum(a*b for a,b in zip(row,x)) for row in mat)


def messages():
    mats=[((a,b),(c,d)) for a,b,c,d in product((1,2),repeat=4)]
    # Two point sources, all sequences of three nonstationary transfer kernels.
    checks=0
    for kernels in product(mats,repeat=3):
        f,g=(1,0),(0,1)
        for k,M in enumerate(kernels):
            f,g=mv(M,f),mv(M,g)
            r=[F(a,b) for a,b in zip(f,g)]
            require(max(r)/min(r)<=1+3*F(1,2)**k)
            checks+=1
    print('message bounds',checks)


def transfer():
    # The symmetric Haar transfer matrix has eigenvalues 5 and 1,
    # Perron vector (1,2)/sqrt(5). Check a nonconstant survival potential.
    S=((F(9,5),F(8,5)),(F(8,5),F(21,5)))
    require(mv(S,(1,2))==(5,10))
    q=(F(1),F(0))
    rho=S[0][0]/5
    for m in range(1,10):
        paths=product(range(2),repeat=m+1)
        op,cl=F(0),F(0)
        for path in paths:
            base,weight=F(1),F(1)
            for a,b in zip(path,path[1:]):
                base*=S[a][b]
                weight*=q[b]
            op+=base/2
            if path[-1]==path[0]:
                cl+=base*weight
        require(op==F(9*5**m+1,10))
        require(cl==5**m * rho**m)
        require(rho**m<=cl/op<=F(10,9)*rho**m)
        print('m',m,'closed/open',cl/op,'rho^m',rho**m)


def constants():
    # exp(8/3)>12, hence 64/3+1+log(12)<25.
    require(sum(F(8,3)**j/factorial(j) for j in range(9))>12)
    # Uniform single-site refresh on a product law has constants exactly one.
    # Check the endpoint contrast at r=0 by moments of a free pair.
    for a in (F(1,4),F(1,2),F(3,4)):
        # Coordinate multiplier x=a^3, traceless second tensor multiplier x^(8/3).
        x=a**3
        second=F(1,4)+F(3,4)*a**8
        require(x*x<=second<=1)
        print('free coordinate mean',x,'second moment',second)


if __name__=='__main__':
    messages()
    transfer()
    constants()
