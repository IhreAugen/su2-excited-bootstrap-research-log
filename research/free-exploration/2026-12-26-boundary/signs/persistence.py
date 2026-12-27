"""Rational checks of the stationary survival formulas and the volume cost."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def require(ok):
    if not ok:
        raise ArithmeticError("persistence check")


def joint(d,r,m):
    # Two independent two-state chains, only the first is tested.
    states=list(product([0,1],repeat=2))
    p=[F(1,4)]*4
    for _ in range(m):
        after=[]
        for a,b in states:
            prob=sum(w*(d if x!=a else 1-d)*(r if y!=b else 1-r)
                     for (x,y),w in zip(states,p))
            after.append(prob*(a==0))
        p=after
    return sum(p)


def main():
    # e^3>12 and 32/3+1/2+3/2<13.
    require(sum(F(3**j,factorial(j)) for j in range(5))>12)
    require(F(32,3)+F(1,2)+F(3,2)<13)
    print("per link half-step log bound",F(32,3)+F(1,2)+F(3,2))
    for d in (F(1,4),F(1,20),F(1,500)):
        rho=1-d
        for m in (1,2,5,11):
            for r in (F(1,4),F(1,50),F(1,5000)):
                x=joint(d,r,m)
                require(x==rho**(m-1)/2)
                require(x<=rho**m)
            print('d',d,'m',m,'survival',x)
    # Verify product mean and cap without sampling the auxiliary laws.
    for n in (1,2,3,4):
        total=0
        for bits in product((0,1),repeat=n):
            prob=F(1)
            q=F(1)
            theta=F(0)
            for j,b in enumerate(bits):
                p=F(j+1,j+3)
                a=F(j+b,j+2)
                prob*=p if b else 1-p
                q*=1-a
                theta+=a
            require(1-q<=min(1,theta))
            total+=prob*q
        factorized=F(1)
        for j in range(n):
            factorized*=1-(j+F(j+1,j+3))/(j+2)
        require(total==factorized)
        print('layers',n,'all missed',total)


if __name__=='__main__':
    main()
