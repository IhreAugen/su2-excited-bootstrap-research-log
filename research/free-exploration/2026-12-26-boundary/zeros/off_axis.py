"""Exclusion of narrow imaginary sectors using exact thermal power sums."""
from fractions import Fraction as Q
import csv
from pathlib import Path


def moments():
    with open(Path(__file__).parent.parent/'bulk'/'energy.csv') as data:
        raw={int(row['n']):Q(row['P']) for row in csv.DictReader(data) if row['kind']=='all'}
    return {n:n*(-1)**(n-1)*raw[2*n] for n in range(1,7)}


def angular_test(a,slope,radius,inner=Q(3,16)):
    cos=(1-slope**2)/(1+slope**2)
    c2=2*cos**2-1
    c4=2*c2**2-1
    if not 0<c4<c2<cos<=1:
        raise ArithmeticError(slope)
    eta=1+(1-cos**2)/(c2*c4)
    b=a[3]/(a[2]*eta)
    d=b*b*eta
    deficit=2*b*a[3]-a[4]-d*a[2]
    tail=sum(Q(2*k,2*k-1)*f/radius**(2*k-1) for k,f in [(2,d),(3,2*b),(4,Q(1))])
    # All roots asymptotically outside every disk of radius < inner.
    cap=inner**(-8)+2*b*inner**(-6)+d*inner**(-4)
    if deficit<=tail:
        raise ArithmeticError((slope,radius,deficit,tail))
    return eta,b,d,deficit,tail,2*(deficit-tail)/cap


def main():
    a=moments()
    for i,b in sorted(a.items()):
        print('moment',i,b if i<=4 else f'{float(b):.14g}')
    print('minor',a[2]*a[4]-a[3]**2)
    for q,r in ((Q(1,8),15),(Q(1,6),17),(Q(9,50),22),(Q(23,125),35)):
        eta,b,d,delta,tail,lower=angular_test(a,q,r)
        print('slope',q,'outer radius',r,'eta',eta,'deficit x 10^10 >',int(delta*10**10),
              'tail x 10^10 <',int(tail*10**10)+1,'count/(beta*N) liminf x 10^14 >',int(lower*10**14))


if __name__=='__main__':
    main()
