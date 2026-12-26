"""One-edge commutator certificates and transport on the neighboring stars."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'charged'))
from bounds import barrier,atom,chi,check


def ceil(x,places=10**9):
    return -(-x.numerator*places//x.denominator)


def floor(x,places=10**9):
    return x.numerator*places//x.denominator


def schur(l,a):
    r=(2-2*l)**2/(12*l*a)
    t=2*(1+2*l)**2/(12*l*a)
    # Use a rational upper enclosure, then check positive definiteness directly.
    scale=10**9
    disc=((3+r-t)**2+4*r*t)*scale**2
    w=(1+r+t+Q(1+isqrt(disc.numerator//disc.denominator),scale))/2
    check(w>2+r and (w-2-r)*(w+1-t)>r*t,'horizontal matrix')
    return w


def cost(k,params,lag):
    a,C,I=params
    l=Q(lag,10000)
    w=schur(l,a)
    A,B=3-6/w,6/w
    check(A>0 and 0<l<1 and k>0,'convex conjugate')
    return (k-B)**2/(4*A)+2*l*C/w


def dual(title,potential,legs,target):
    total=sum(n*cost(k,p,l) for n,k,p,l in legs)
    e=(2*potential-total)/4
    check(e>target,title)
    print(title,'lower billionths',floor(e),'certified',target,'edge multiplicities',sum(a for a,*_ in legs))
    return e


def bounds():
    full=barrier(Q(20,7),Q(12,25),Q(1221,200),Q(86,25))
    weak=barrier(Q(15,7),Q(3,5),Q(259,50),Q(89,25))
    check(weak[2]/16<=Q(1,2),'open edge variance')
    u,v,w=Q(1220,1000),Q(226,1000),Q(194,1000)
    dual('adjacent',u,[(1,2*u,full,536),(2,u-v,full,253),(8,u-w,full,261),
                       (10,v,full,58),(32,w,full,50),(4,2*w,full,99)],Q(327,1000))
    u,v,w=Q(1232,1000),Q(228,1000),Q(195,1000)
    dual('missing face',u,[(1,2*u,weak,620),(2,u-v,full,255),(6,u-w,full,263),
                           (10,v,full,58),(32,w,full,50),(3,2*w,full,100),
                           (2,u-w,weak,292),(1,2*w,weak,109)],Q(1,3))

    for title,l,m,u,v,lag,target in [
        ('diagonal',2,0,1480,278,(368,304,71,142),394),
        ('straight two',1,0,1538,291,(381,314,74,149),409),
        ('distance three',0,6,1550,253,(384,326,65,129),411),
        ('four or more',0,0,1600,304,(395,326,78,155),425),
    ]:
        u,v=Q(u,1000),Q(v,1000)
        counts=(2*l,12-2*l,60-10*l-2*m,m)
        dual(title,u,list(zip(counts,(u,u-v,v,2*v),(full,)*4,lag)),Q(target,1000))
        check(cost(2*v,full,lag[3])>=2*cost(v,full,lag[2]),'neighbor cost')

    for name,var in (('periodic general',full[2]/4),
                     ('uniform',3*(Q(455,1000)-Q(818,10000)))):
        value=chi(atom(Q(394,1000),Q(3,2),var))
        print(name,'two-leg susceptibility upper billionths',ceil(value))


if __name__=='__main__':
    bounds()
