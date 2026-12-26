"""Sharper two-leg response, using the force on the two opposite legs."""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'pressure'))
from channel import stieltjes,budget,check,up


def run():
    mu,c=Q(3,2),Q(394,1000)
    P=Q(8185266,10**8)
    w=Q(45491468,10**8)
    cp=Q(1815,10000)
    ca=Q(369,1000)
    check(ca**2>=Q(3,4)*cp,'reflection')
    force=3+4*cp+8*ca
    check(3*force>=9*w,'increasing')
    v=3*(w-P)-Q(9,2)*w*w/force
    print('force <=',up(force),'variance <=',up(v))
    print('integrated response <=',up(stieltjes(1,mu*mu+v,mu,c)/2))
    budget(4096,Q(86,100),mu,c,v,1+w)
    for k,n in [(6,Q(1424,1000)),(8,Q(1376,1000)),(15,Q(1288,1000))]:
        var=4*v/(3*k)
        check((n-1)**2*(1+var)>=var,'overlap')
        print('Casimir sum >=',k)
        budget(4096,Q(86,100),Q(1),Q(1,6),var,n)


if __name__=='__main__':
    run()
