"""One-sided rational checks and independent small box tests for TAIL.md."""
from fractions import Fraction as F
from math import factorial, sin, pi


def require(ok):
    if not ok:
        raise ArithmeticError('box estimate')


def series(q):
    return (1+q)/(1-q)**3


def exp_lower(x):
    return sum(F(x)**k/factorial(k) for k in range(18))


def constants():
    eps = F(1,10000)
    # Square root upper bounds 10/7 and 17/6, pi>3.
    require(F(10,7)**2 > 2 and F(17,6)**2 > 8)
    require(4*(F(10,7)+F(1,3))**2 < 16)
    require((1+F(17,18))**2 < 4)
    require(F(1,2)-64*eps > F(1,3) and 24*eps < 1)
    require(exp_lower(F(3,4))>2 and exp_lower(3)>16)
    require(series(F(1,2))<=128 and series(F(1,16))-1 < F(1,2))
    require(exp_lower(11) > 2*128**2 and exp_lower(1) > F(5,2))
    print('heat kernel upper',series(F(1,2)),'lower',2-series(F(1,16)))
    X=512**2
    require(4/(3*F(22,7))>F(2,5))
    require((1-F(3,X))**2>F(1,2) and F(9,8)*F(1,2)/6 >= F(1,16))
    # y>=1-3/X, 1-y^2<=6/X. Bound logarithms by log(2)<1.
    cost=32+11+2+1+F(3,2)*18
    require(F(X,96)>cost and F(1,96)>F(3,2*X))
    require(3*F(22,7)**2+8<38)
    print('entropy and bridge allowance',cost,'slack',F(X,96)-cost)


def path_test():
    # LDL inertia at 4/d^2, just the constant eigenvalue below the threshold.
    for d in range(4,129):
        diag=1-F(4,d*d)
        pivot=diag
        for i in range(1,d):
            require(pivot != 0)
            pivot=diag+(i<d-1)-1/pivot
        # Full pivot sequence is checked separately by a sign-change count.
        last,cur=F(1),diag
        changes=0
        for i in range(1,d):
            last,cur=cur,(diag+(i<d-1))*cur-last
            changes+=int(last*cur<0)
        require(changes==1 and pivot==cur/last)
    print('path inertia 4..128 passed')


def trial_test():
    # Evaluate every interior and outgoing edge including four sides of zeros.
    for h in (4,5,8,17,32,61):
        amp={(i,j):sin(pi*i/(h+1))*sin(pi*j/(h+1))
             for i in range(1,h+1) for j in range(1,h+1)}
        norm=sum(a*a for a in amp.values())
        defect=0.0
        for i in range(h+1):
            for j in range(h+1):
                a=amp.get((i,j),0.0)
                for end in ((i+1,j),(i,j+1)):
                    b=amp.get(end,0.0)
                    defect+=(a-b)**2+4*a*b/h**2
        require((defect/norm)*h*h+pi*pi<38)
    print('Dirichlet trials 4 5 8 17 32 61 floating checks passed')


def packing():
    count=0
    for h in range(4,37):
        for L in range(h+2,7*h+3):
            k=L//h
            lengths=[h]*(k-1)+[L-h*(k-1)]
            require(min(lengths)>=h and max(lengths)<=2*h)
            sets=[set(range(i*(h+1),i*(h+1)+h)) for i in range(L//(h+1))]
            for i,S in enumerate(sets):
                near={(x+d)%L for x in S for d in (-1,0,1)}
                require(all(not near.intersection(B) for B in sets[:i]))
            count+=1
    print('periodic interval packings',count)


if __name__=='__main__':
    constants()
    path_test()
    trial_test()
    packing()
