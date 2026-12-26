"""Rational upper bounds in the joined-sheet induction; no fitted values."""
from fractions import Fraction as Q


def require(ok,note):
    if not ok:
        raise ArithmeticError(note)


def exp_upper(x):
    require(0<=x<1,'geometric comparison')
    return 1/(1-x)


def check():
    eta=Q(1,10000)
    tau=eta/4
    contact=2/eta
    g=Q(1002,1000)
    charge=Q(1,4000)
    z=Q(1,2**104)
    kb=Q(1,2**30)
    kg=2000
    require(4*eta+tau<=Q(1,1000),'vertical time')
    ratio=g*exp_upper(charge)/Q(1003,1000)
    require(ratio<Q(1999,2000),'G radius')
    require(12*contact*kb<charge,'children at G')
    require(32*kb<Q(1,2) and 4*kb<Q(1,8),'children at B')
    require(Q(3,4)-tau-Q(1,8)>Q(1,2)+Q(1,10),'horizontal time')
    require(eta-tau>=eta/2,'unit time')
    require(1+contact*kg<2**26,'G decorations')
    # Four times 64^m for a single sheet of m<=2k events, k units.
    # At most 73 spatial tags, exp(1/2)<2, at most 2/eta from each duration.
    per=64**2*73*2*contact*2**26
    link=3*13*4*4
    ratio_b=per*link*z
    mass=4*18*per*z/(1-ratio_b)
    require(0<ratio_b<1 and mass<kb,'B radius')
    # eta*(d+1), two further powers of the event number, z^{-p} with p<=n/2^16.
    # Use log(2)<7/10 from the first five terms of exp(7/10).
    x=Q(7,10)
    require(1+x+x*x/2+x**3/6+x**4/24>2,'log2')
    rate=1-1/g-104*x/2**16
    require(rate>6*eta,'reserved marking radius')
    require(kb*9*2/(3*eta)**2<1,'two marks')
    print('time and distance',tau,eta)
    print('G ratio <=',ratio,'B to G cost',1+contact*kg)
    print('G to B exponent <=',12*contact*kb,'vs',charge)
    print('B geometric ratio <=',ratio_b,'B sum <=',mass,'vs',kb)
    print('density exponent >=',rate,'vs',6*eta)
    print('two marks <=',kb*9*2/(3*eta)**2)


if __name__=='__main__':
    check()
