"""Rational interval for the periodic-vacuum mass on the cubic SU(2) lattice.
Python standard library. The geometric input and analytic proof are in the lecture.
Momentum is in radians. This file computes the majorant afresh by Lagrange
inversion; it does not read one of the numerical output certificates as input.
"""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import json
from math import ceil, comb, isqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'next_su2'))
from independent_root import graph_bound
from certify import plan as _size_plan

E2=-F(71,420)
E4=-F(12097402853,63567504000)
ALPHA=F(1,12)
BETA=F(1,64)
EMIT=F(27,64)
U=F(45,128)
T=F(16,3)

def need(ok,why):
    if not ok:
        raise ValueError(why)

@lru_cache(maxsize=12)
def weights(d,n):
    # Lagrange coefficients of k(t). Obtain V coefficients by a single
    # multiplication by d-k followed by formal series division.
    k=[F(0)]
    for j in range(1,n+1):
        k.append(sum(F(comb(2*l-2,l-1),l)*comb(l,j-l)*(U-1)**(j-l)
                     for l in range((j+1)//2,j+1)))
    q=[F(0)]
    for i in range(1,n+1):
        c=F(0)
        for j in range(1,i):
            a=BETA if j==1 else ALPHA*k[j]
            b=EMIT if i-j==1 else k[i-j]
            c+=a*b+k[j]*q[i-j]
        q.append(c/d)
    v=[k[i]/4+3*q[i] for i in range(n+1)]
    need(min(v)>=0,'nonnegative dominating series')
    return v

def tail(ref,energy_cap,first):
    d=1-F(2,9)*energy_cap
    t=T*ref
    x=t-(1-U)*t*t
    scale=10**100
    disc=scale**2*(1-4*x)
    k=F(scale-isqrt(disc.numerator//disc.denominator),2*scale)
    need(t<k<min(F(1,2),d) and k*(1-k)>=x,'finite resolvent')
    val=k/4+3*(BETA*t+ALPHA*(k-t))*(EMIT*t+k-t)/(d-k)
    c=weights(d,45)
    removed=sum(z*t**i for i,z in enumerate(c) if i<first or i%2)
    need(val>removed,'positive tail')
    return (val-removed)/ref**first

def s2(z):
    return (F(1,4)+4/(8-z)-F(81,8)/(F(9,2)-z)+F(117,8)/(F(13,2)-z))/9

DF=(F(4,25)-F(81,8)/F(3,2)**2+F(117,8)/F(7,2)**2)/9

def momentum_checks():
    # Prove the Gamma minimum even beyond the interval of signed mass shift.
    r=F(1,1100)
    ref=F(1,250)
    cap=ceil(tail(ref,F(301,100),4))
    upper_sqrt3=F(1733,1000)
    upper_pi=F(22,7)
    need(cap<=1544 and upper_sqrt3**2>3,'weighted Schur bound')
    need(49*(r/ref)**2<=4 and F(64,49)*r/ref<1,'second displacement moment')
    hi=F(301,100);lo=F(299,100)
    a=F(9,2)-hi;b=F(13,2)-hi
    c=lambda z:3*z/(16*(F(9,2)-z)*(F(13,2)-z))
    slope=4/(8-hi)**2+F(9,2)*(1/(a*b)+hi/(a*a*b)+hi/(a*b*b))
    dz=slope*r*r/9+200*upper_sqrt3*cap*r**4
    dnear=F(21,200)/9*F(23,24)**2-2*upper_sqrt3*cap*r*r
    dfar=F(21,200)/9*4/upper_pi**2-2*upper_sqrt3*cap*r*r
    doublet=F(21,200)*12*F(7,8)**2/9-2*upper_sqrt3*cap*r*r
    need(dz<F(1,10**6) and c(lo)>F(21,200),'scalar monotonicity')
    need(doublet>0 and min(dnear,dfar)>(1+dz)/4000,'global coercivity')
    # Continuity in coupling and rank preservation. No zeros cross the outer
    # energy circle: S2 corrected relative to (3-z)I and an independent R tail.
    need((F(1,4)+4/(8-hi)+24*c(hi))*r*r/9+upper_sqrt3*cap*r**4<F(1,1000),'first-band circle')
    need(F(1,100)*(1-F(1,100))>=32*r/3,'coarse complement')
    split=F(1,7);rad=F(1,32);a2=-E2
    need(2*rad<split and upper_sqrt3*cap*r*r+6*c(hi)*F(3,100)/9
         +slope*(a2+split+rad)*r*r/9<rad,'two disjoint Riesz circles')
    return dict(r_max=r,source=ref,fourth_norm_ceiling=cap,coercivity=F(1,4000),
                absolute_z_slope_correction_upper=dz,near_margin_over_r2=dnear,far_margin_over_r2=dfar,
                small_momentum_halfwidth=F(1,10),separation_over_r2=split-2*rad)

def signed_row(r,ref):
    need(0<r<=ref<=F(1,1100),'input outside new minimum theorem')
    cap=F(3001,1000); radius=F(1,4);zmax=cap+radius
    V6=tail(ref,cap,6)
    D4=weights(1-F(2,9)*zmax,4)[4]*T**4/radius
    mc=(F(1,4)+4/(8-zmax)+F(9,2)*zmax/((F(9,2)-zmax)*(F(13,2)-zmax)))/9
    need(mc<2 and 2/radius**2<100,'scalar Taylor remainder')
    C=ceil(V6+D4*abs(E2)+6)
    while True:
        J=abs(E2)+abs(E4)*ref**2+C*ref**4
        used=V6+D4*J+abs(DF)*(abs(E4)+C*ref**2)+100*J*J
        if C>used:break
        C=ceil(used)+1
    need(J*ref**2<F(1,1000) and s2(F(3))==E2,'energy neighborhood')
    center=3+E2*r*r+E4*r**4;eta=r**6/64
    lo,up=center-C*r**6,center+C*r**6
    for z,sign in ((lo,1),(up,-1)):
        residual=3-z+r*r*s2(z)+r**4*(E4-DF*E2)
        need(sign*residual>r**6*V6+r**4*D4*abs(z-3),'strict endpoint clearance')
    cert=graph_bound(dict(r=r,eta=eta,uniform_endpoint_clearance_over_r6=C-used))
    build=_size_plan(r,cert['L0'],cert['n'],eta)
    return dict(r=r,anchor=ref,C6=C,tail_ceiling=ceil(V6),derivative_ceiling=ceil(D4),
                lower_GNS=lo,upper=up,original_floor=lo-16*eta,width=up-lo+16*eta,
                quartic_defect=[E4-C*r*r,E4+C*r*r],below_quadratic=E4+C*r*r<0,
                eta=eta,all_sizes=cert,first_plan=build)

def main():
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--r',type=F)
    a=p.parse_args()
    anchors=tuple(F(1,j) for j in (10000,5000,2500,1800,1100))
    if a.r is not None:
        need(0<a.r<=anchors[-1],'supported interval is (0,1/1100]')
        inputs=[(a.r,next(x for x in anchors if x>=a.r))]
    else:inputs=[(x,x) for x in anchors]
    print(json.dumps({'momentum':momentum_checks(),'rows':[signed_row(r,q) for r,q in inputs]},
                     indent=2,default=str))

if __name__=='__main__':
    main()
