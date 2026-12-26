"""Rational certificates. No dependence on finite oscillator diagonalizations."""
from fractions import Fraction as F
from math import factorial


def check(ok, *details):
    if not ok:
        raise ArithmeticError(details)


def up(q, d=10**9):
    return -(-q*d//1)


m, M = F(13,20), F(6,5)
amin = 3*m
a = F(3,4)
mass = F(1)


def verify(blocks):
    worst = []
    even = []
    for i in range(blocks):
        lo = mass*i/blocks
        hi = mass*(i+1)/blocks
        # Even sector after removing the bare vacuum.
        T = M-lo/3
        d3 = 3*amin+a-T-hi
        d2 = 2*amin-T-3*hi/d3
        d1 = amin+a-T-2*hi/d2
        d0 = 2-T-hi/d1
        check(min(d3,d2,d1,d0) > 0, (i, d0,d1,d2,d3))
        even.append(d0)
        for j in range(blocks):
            width = (1/(a+amin)-F(1,3))/blocks
            p0 = F(1,3)+j*width
            p1 = p0+width
            E = m-lo*p0
            h3 = 3*amin-E-hi
            h2 = 2*amin+a-E-3*hi/h3
            x = E+hi/h2
            check(min(h3,h2,a-E,amin-x,F(5,4)-x) > 0, (i,j))
            aa = (amin+a)*p1/(amin-x)
            bb = p1/(1+(F(5,4)-x)*p1)
            bound = hi*(1/(a-E)+1/h2)*(aa+3*bb)/4
            worst.append(bound)
    value=max(worst)
    print('grid',blocks,'odd upper x 1e9',up(value),'even Schur min x 1e9',min(even)*10**9//1)
    return value


def gap():
    print('m',m,'M',M,'bottom',amin)
    tail = 4*(amin-1)-M-mass
    check(tail>0, tail)
    print('tail slack from n=4',tail)
    loose = verify(20)
    tight = verify(40)
    check(loose > 1 and tight < F(981,1000),loose,tight)
    # Losing all information about q in the two n=1 resolvents:
    E = m-F(1,3)
    h2 = 2*amin+a-E-3/(3*amin-E-1)
    x = E+1/h2
    crude = (1/(a-E)+1/h2)*(1/(amin-x)+3/(2+amin-x))/4
    print('single frequency floor loses the test',up(crude),'/ 1e9')
    check(crude > 1,crude)


def response():
    tau = F(1,1000)
    zeta = F(101,100)
    overlap = 2*(1/(16*m*m)+F(3,4)/(2*m+M)**2-1/(2*m+2*a)**2)
    separated = 2/M*(1/(4*m)-1/(3*m+a))
    trace = overlap+separated
    print('trace: overlap',overlap,'separated',separated,'3x total',3*trace,up(3*trace))
    y = M-tau
    p = [2/y**2,2/y,1]
    hs2=sum(r*s*factorial(i+j+1)/(2*(m-tau))**(i+j+2)
            for i,r in enumerate(p) for j,s in enumerate(p))
    check(hs2 < 64, hs2)
    print('time tilt',tau,'error factor squared upper x 1e9',up(hs2))
    k = F(5,16)
    check(trace+8*tau < k,trace)
    gamma = 3*zeta*zeta*k
    b2 = 4*zeta*zeta/(2*(2*m-tau))
    c0 = 1/(2*(4*m-tau))
    total = c0+b2*k/(1-gamma)
    print('tilted norm <',k,'margin',k-trace-8*tau)
    print('linear contraction',gamma,'two source norm x 1e9',up(total))
    check(gamma < 1 and total < 12,(gamma,total))


def perturb():
    # In the auxiliary linkage argument the bare pressure has time units per link.
    # e^x <= 1/(1-x), u exp(-d u) <= 1/d.
    d, h = F(1,100),F(1,20000)
    b = F(3,5)
    rate = M-2*d
    # Require h as the internal rooted rate and first moment ceiling.
    delta = F(1,1000000)
    c = d+h+2*h/rate
    y = 1-b-2*d-h
    budget = delta/(1-c)
    print('perturbation norm',delta,'moments x 1e9',up(budget),up(budget/y))
    print('rooted decay',b-d-h,'outer moment margin',d-h/d)
    check(0<c<1 and y>0 and max(budget,budget/y)<h and h/d<=d, c,y)


if __name__ == '__main__':
    gap()
    response()
    perturb()
