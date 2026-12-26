"""Bounds for arbitrarily many isolated plaquettes joining two different faces."""
from collections import Counter
from fractions import Fraction as Q
from math import comb,factorial
from itertools import product

from sides import require,tree,cubic,certify,marked,up,down,SCALE,step,T


RATE=Q(3,5)
VAR=Q(21,1000)
F={0:Q(2,25),Q(1,9):Q(1),3:Q(3,10)}
Z=Q(3,2)
ETA=Q(3,50)
Y=Q(1,100)


def sectors():
    # Ground energy below -2/25 by (1,1/6).
    E=(-Q(1,6)+3*Q(1,6)**2)/(1+Q(1,6)**2)
    require(E<-Q(2,25),'trial')
    # The tail resolvent at 2 or above has norm <= 1/(8-1).
    ratio=1/(2*(3+Q(2,25)-Q(1,28)))
    t=Q(1,14)**2
    kinetic=ratio**2*((1+t)/(1-t)**3+2/(1-t)**2)
    require(kinetic/4<VAR,'ground energy per edge')
    print('trial',E,'first ratio upper',ratio,'kinetic per edge millionths <=',up(kinetic*250000))
    a=RATE-Q(2,25)
    lower=Q(9,4)-a-1/(Q(11,4)-a)
    require(lower>0 and Q(3,4)-a>1/(4*lower),'one open edge')

    # Entry between normalized disjoint-pair states. Reversals are sign changes.
    def mul(i,j):
        if not i or not j:
            return i+j,1
        if i==j:
            return 0,-1
        return 6-i-j,1 if j-i in (1,-2) else -1
    T4=Counter()
    pairs=list(product(range(4),repeat=2))
    for x,y in product(pairs,repeat=2):
        k,s=0,1
        for i in (x[0],y[0],x[1],y[1]):
            k,r=mul(k,i)
            s*=r
        T4[x,y]=Q(s if not k else 0,16)
    for i,j in product(pairs,repeat=2):
        require(sum(T4[i,x]*T4[j,x] for x in pairs)==Q(i==j,64),'matching')
    b=2*RATE-Q(2,25)
    tail=Q(7,2)-1-b
    require(tail>0 and Q(3,2)-b-Q(1,8)>1/(4*tail),'opposite edges')
    print('single-sector Schur margin',Q(3,4)-a-1/(4*lower),
          'two-sector Schur margin',Q(3,2)-b-Q(1,8)-1/(4*tail))


def bridge():
    # Integrate v^j exp(-(delta+p)v) with delta=RATE-T.
    # The geometric count of three completions is already included.
    delta=RATE-T
    a=[Q()]*4
    for p,value in cubic(F).items():
        s=delta+p
        factor=value*VAR*3*Z/4
        for j in range(4):
            a[3-j]+=factor*comb(3,j)*factorial(j)/s**(j+1)
        a[1]+=factor/((1-T)*s**2)
    return a


def interval_bound(a,hz=256,until=60):
    # Lower bound F at right endpoint. Upper bound exp and u powers separately.
    p=RATE-T
    step_low,_=step(Q(1,9*hz))
    fast_low,_=step(Q(3,hz))
    _,step_high=step(p/hz)
    slow=fast=decay=SCALE
    coef=[up(c*SCALE/hz**i) for i,c in enumerate(a)]
    coef[0]+=SCALE
    worst,at=SCALE**2*100,0
    for j in range(until*hz):
        slow=slow*step_low//SCALE
        fast=fast*fast_low//SCALE
        low=down(F[0]*SCALE)+slow+down(F[3]*fast)
        high=sum(c*(j+1)**i for i,c in enumerate(coef))
        margin=low*SCALE-high*decay
        if margin<worst:
            worst,at=margin,j
        decay=(decay*step_high+SCALE-1)//SCALE
    end=F[0]-Q(decay,SCALE**2)*sum(c*(until*hz)**i for i,c in enumerate(coef))
    require(worst>0 and end>0 and p*until>=3,'bridge recursion')
    print('bridge cells',hz*until,'worst left',Q(at,hz),'lower millionths',
          worst*10**6//SCALE**2,'tail millionths',down(end*10**6))


def run():
    sectors()
    certify(*tree(F,{Q(3,4):Q(1)},Z,ETA,Y))
    require(F[Q(1,9)]>=1,'single exterior')
    a=bridge()
    print('bridge polynomial upper millionths',*[up(x*10**6) for x in a])
    interval_bound(a)
    # If the selected root side carries an active bridge, include its integral.
    bare=1/(Q(1,9)-T)
    cost=1/(RATE-T)+sum(c*factorial(j)/(RATE-2*T)**(j+1) for j,c in enumerate(a))
    L=Z*sum(F.values())**3*max(bare,cost)
    reserve=Q(41,40)
    require((Z/reserve/Q(101,100))**64>=Q(4,3)/(Y**2*ETA**5),'cycles')
    print('root integrals upper thousandths',up(bare*1000),up(cost*1000),
          'root upper thousandths',up(L*1000))
    marked(10**14,4*3*4**3*L,1/reserve,5)


if __name__=='__main__':
    run()
