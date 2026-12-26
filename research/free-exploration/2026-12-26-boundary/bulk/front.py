"""All-order leading spatial front, exact powers of a positive integral operator."""
import csv
from fractions import Fraction as Q


def step(coeff):
    # u -> sum_p (a+b*u)exp(-pu), weight exp(-3u), kernel B/4.
    result={}
    def add(p,a,b):
        c,d=result.get(p,(0,0))
        result[p]=c+a,d+b
    for p,(a,b) in coeff.items():
        r=3+p
        for shift in (Q(-3,2),Q(1,2)):
            s=r+shift
            c=Q(3,32) if shift<0 else -Q(3,32)
            # integrate exp(-sz) [(u-z)(A+Bz)+C+Dz] from 0 to u
            A,B=a/r+b/r**2,b/r
            C,D=a/r**2+2*b/r**3,b/r**2
            add(0,c*(C/s+(D-A)/s**2-2*B/s**3),c*(A/s+B/s**2))
            add(s,c*(-C/s+(A-D)/s**2+2*B/s**3),c*(B/s**2-D/s))
    return {p:ab for p,ab in result.items() if any(ab)}


def moments(n):
    v={Q(): (Q(1),Q())}
    for d in range(n+1):
        yield sum(a/(3+p)+b/(3+p)**2 for p,(a,b) in v.items())
        v=step(v)


def enclosure(mu,k):
    # Rayleigh bound, trace bound on the second eigenvalue, Temple bound
    a,b,c=mu[2*k:2*k+3]
    x=b/a
    y=Q(1,126)-x
    if not 0<y<x or not c/a>x*x:
        raise ArithmeticError('spectral separation')
    return x,x+(c/a-x*x)/(x-y)


def main():
    orders=22
    mu=list(moments(orders))
    with open('axis.csv') as table:
        ref={(int(r['n']),int(r['twice_separation'])):Q(r['static'])
             for r in csv.DictReader(table) if r['kind']=='all'}
    for d in range(1,orders+1):
        x=Q(4,3)*mu[d]
        if d<=5 and (ref[2*d,2*d]!=x or ref[2*d,2*d-1]!=4*x):
            raise ArithmeticError((d,x))
        print('distance',d,'outer',f'{float(x):.15g}','quotient',f'{float(mu[d]/mu[d-1]):.15g}')
    scale=10**20
    a,b=enclosure(mu,10)
    print('dominant eigenvalue x',scale, 'in', (int(a*scale),int(b*scale)+1))
    print('width < 10^(-'+str(len(str((b-a).denominator))-len(str((b-a).numerator))-1)+')')


if __name__=='__main__':
    main()
