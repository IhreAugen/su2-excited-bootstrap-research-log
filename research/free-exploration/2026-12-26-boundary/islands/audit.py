"""Independent angle-direction enumeration with polynomial vertical integrals."""
from fractions import Fraction as Q
from itertools import product
from functools import cache
from math import prod

from boundary import g,test
from balanced import setup
from kernel import settings
import growth_audit as independent


def verify(E,P,z,tau,loss,branch,old=False,price=Q(0)):
    independent.e0=tuple(Q(x,10**6) for x in E)
    independent.u=(None,)+tuple(Q(x,10**6) for x in P)
    gamma=Q(3,4)-tau
    half=(Q(1,2),Q(1,2),Q(57736,100000))

    @cache
    def local(bond,color):
        live=[i for i in range(4) if bond>>i&1]
        if len(live)<(1 if old or price else 2):
            return Q()
        if any(color>>i&1 and not(i in live and (i-1)%4 in live) for i in range(4)):
            return Q()
        k=[((color>>i)&1)+((color>>((i+1)%4))&1) for i in live]
        p=[1]
        for power in [3]*k.count(0)+[4]*(k.count(1)//2):
            p=[x-y for x,y in zip(p+[0]*power,[0]*power+p)]
        r=4-len(live)

        def integral(decay):
            return sum(w*gamma/(r*decay+Q(j,2)) for j,w in enumerate(p))
        v=Q(1) if not r else Q()
        if r:
            if r<=2:
                v=integral(gamma-loss-branch)
            if old:
                v+=Q(1,1000)*integral(Q(3,14)-tau-branch)
            elif price:
                v+=price*integral(gamma-loss-branch)
        correction=(Q(11155,10000)**r if old else Q(72058,10**5) if r==1 else Q(13878,10000) if r==3 else 1)
        return z/(4*gamma**2)*prod(half[i] for i in k)*v*correction

    independent.local=local
    independent.moves.cache_clear()
    independent.angle_choices.cache_clear()
    for c,b in product(range(16),repeat=2):
        flags=lambda x:tuple(x>>i&1 for i in range(4))
        independent.check(local(b,c)==g.activity(flags(b),flags(c)),(b,c))
    independent.verify()


if __name__=='__main__':
    print('sparse arbitrary background')
    test(Q(1,1000))
    verify((539000,857200,1353700),(841700,1145700,1139400,1088500,1048000),
           Q(1003,1000),Q(1,1000),0,Q(11,250),True)
    print('unlimited recursive background')
    setup()
    verify((546604,852507,1370146),(839520,1150056,1143404,1091314,1050065),
           Q(103,100),Q(1,100),Q(1,12),Q(76,1000))
    print('absolute event kernel')
    setup(**settings)
    verify(settings['E'],settings['P'],settings['z'],settings['a'],settings['loss'],settings['branch'])
    print('exposed event price 1/100')
    setup(**settings,price=Q(1,100),weak=Q(3,4)-settings['loss'])
    verify(settings['E'],settings['P'],settings['z'],settings['a'],settings['loss'],settings['branch'],
           price=Q(1,100))
