"""Rational tests of the three block estimates and the final absolute sum."""
from fractions import Fraction as F
from pathlib import Path
from math import comb,factorial
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'islands'))
from kernel import settings
from balanced import setup
from boundary import ceiling
from ports import series_power
from octa import mass,require

tau=F(1,1000)
gamma=F(3,4)-tau
g=F(21,20)
y=F(1,2**32)


def local():
    p=F(1,1024)
    require(mass*(1+p)**4<1,'initial face')
    require(g/(4*gamma)<mass and g*g/(8*gamma**2)<2*mass/3,'near closed')
    near=4*16*y/p+2400*128*y*y/p
    require(g*g<=settings['z'] and settings['a']==tau,'input weights')
    require(settings['loss']+settings['branch']==F(81,1000),'true sides')
    require(gamma/(gamma-F(81,1000))<F(5,4),'upper length')
    for r in range(1,4):
        a=4-r
        w=sum(gamma*(-1)**i*comb(a,i)/(F(3*r,4)+F(3*i,2)) for i in range(a+1))
        print('lower vertical',r,w)
        require(w>F(1,8),'lower length')
    require(16*52<64*27,'extension of length forest')
    for price in (F(1,50),F(1,100)):
        branch,root,ratios=setup(**settings,price=price,weak=F(3,4)-settings['loss'])
        worst=max(ratios.values())
        print('price',price,'worst',max(ratios,key=ratios.get),'branch root growth upper billionths',
              *(ceiling(x) for x in (branch,root,worst)))
    require(branch<settings['branch'] and root<1 and worst<1,'patch extension')
    debt=2**6*4*16*F(4,3)**6*10**7*100*7
    require(debt<=2**49,'debt')
    total=8*(near+(2**16+2**49)*y**2)
    require(total<1,'entry')
    print('all anchored block mass upper billionths',ceiling(total))


def tree():
    H=F(1,2**17)
    K=F(1,2**20)
    u=F(1,2**55)
    z=F(1,2**54)
    require(8*gamma/2>=2,'integer radii')
    require(4*(4*64*H+256*K)<F(1,100),'children')
    require(sum(F(199,100)**i/factorial(i) for i in range(7))>7,'decay')
    for n,v in ((1,2),(5,32)):
        bound=F(100,99)*series_power(n,F(1,7))
        require(bound<v,'radius sum')
        print('radius power',n,bound)
    require(6*u/y<H,'patch')
    D=8*5**4*16**2*32
    A=3*13*32
    root=D*z/(1-D*z*A)
    print('patch',6*u/y,'vs',H,'ordinary',root,'vs',K)
    require(D*z*A<1 and root<K,'ordinary component')
    a=16384
    v=F(251,250)
    require(g**a*z*u**16>v**(2*a+1),'weights')
    n=1
    while (n+1)**2>v*n**2:
        n+=1
    cost=K*(F(2*a+1,a)*n)**2/v**n
    require(cost<1,'cost')
    print('marks maximum at',n,'upper billionths',ceiling(cost))


if __name__=='__main__':
    local()
    tree()
