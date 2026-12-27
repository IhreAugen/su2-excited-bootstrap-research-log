"""Exact finite check of time order, common-field squaring and distance weights."""
from fractions import Fraction as R
from itertools import product
from math import factorial


def need(ok):
    if not ok:
        raise ArithmeticError("tensor propagation")


def mm(a,b):
    cols=list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in a]


def kron(a,b):
    return [[u*v for u in x for v in y] for x in a for y in b]


def matrix(step, state):
    # A two-site propagation of two-component vectors, rotations differ
    # across time. Entries are integer numerators with common divisor 5.
    x,y=[(1,0),(0,1),(-1,0),(0,-1)][(step+state)%4]
    return [[4,0,x,-y],[0,4,y,x],[x,y,4,0],[-y,x,0,4]]


def run():
    alt=0
    for history in product(range(2),repeat=4):
        order=[matrix(j,s) for j,s in enumerate(history)]
        p,q,z=order[0],order[0],kron(order[0],order[0])
        for a in order[1:]:
            p=mm(p,a)
            q=mm(a,q)
            z=mm(z,kron(a,a))
        alt+=p!=q
        weights=[1,1,2,2]
        h=[x*y for x in weights for y in weights]
        for i,j in product([0,2],repeat=2):
            diagonal=sum(R(z[5*u][5*v]*h[5*u],h[5*v])
                         for u in (i,i+1) for v in (j,j+1))
            block=sum(p[u][v]**2 for u in (i,i+1) for v in (j,j+1))
            need(diagonal==R(weights[i],weights[j])**2*block)
    need(alt>0)
    print("weighted diagonal identities",64,"noncommuting histories",alt)
    # Cosine hyperbolic series: every consecutive term ratio is at most 1/128.
    cost=sum(R(1,8**(2*k)*factorial(2*k)) for k in range(1,5))
    cost+=R(1,8**10*factorial(10))*R(128,127)
    need(cost < R(".007823"))
    for rate,target in [(".817032",".3772"),(".5380625",".2377")]:
        need(R(rate)/2-4*cost > R(target))
        print("time exponent above",target)


if __name__=="__main__":
    run()
