"""All-order physical high-to-face return bound, original global two-level export.

Uses the preceding audited physical ground-state, dispersion and volume transfer
theorems. All polynomial coefficients, endpoints and signs below are rational.
"""
from fractions import Fraction as F
from math import isqrt,ceil
from pathlib import Path
import sys,json,argparse
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'next_su2'))
from independent_root import graph_bound
from independent_geometry import check as sharp_geometry
from gap6 import s2,s2prime
E2=-F(71,420); E4=-F(12097402853,63567504000)
T=F(16,3); U=F(45,128); A=F(1,12); B=F(1,64); D=F(27,64)
ANCHOR=F(1,2500)

def check(ok,text):
    if not ok:raise ValueError(text)

def block_budgets():
    """Charge all summands to input edges with one common root measure."""
    # h_λ=3: χ_pχ_q block L2<=1, nπ<=8, dπ>=64 and at least 3 overlap.
    elementary=F(1,3)*F(1,8)*F(8,3)
    # h_λ>=9/2: nπ=4 implies full overlap; otherwise nπ>=6.
    high=8*F(8,27)*F(3,64)
    check(high==elementary==F(1,9) and F(3,2)*high==F(1,6),'root budgets')
    sharp=sharp_geometry()
    check(sharp['all_order_factor']==A and sharp['first_order_factor']==B,'strong bounds')
    return {'fallback_elementary_p':elementary,'fallback_high_p':high,'sharp':sharp}

def coefficients(d,n):
    # k=t-(1-u)t²+k² at its origin branch; h=(d-k)^-1 .
    k=[F(0),F(1),U]
    h=[1/d]; v=[F(0)]
    for m in range(1,n+1):
        if m>2:k.append(sum(k[j]*k[m-j] for j in range(1,m)))
        h.append(sum(k[j]*h[m-j] for j in range(1,m+1))/d)
        terms=sum((B if j==1 else A*k[j])*(D if q==1 else k[q])*h[m-j-q]
                  for j in range(1,m) for q in range(1,m-j+1))
        v.append(k[m]/4+3*terms)
        check(v[m]>=0,'nonnegative')
    return v

def evaluate(r,d):
    t=T*r; a=t-(1-U)*t*t; grid=10**75
    disc=(1-4*a)*grid**2
    k=F(grid-isqrt(disc.numerator//disc.denominator),2*grid)
    check(t<=k<d and k<F(1,2) and k*(1-k)>=a,'small-root geometry')
    return k/4+3*(B*t+A*(k-t))*(k-(1-D)*t)/(d-k)

def build(r,cap=ANCHOR):
    check(0<r<=cap<=ANCHOR,'domain')
    cap_z=F(3001,1000);d=1-2*cap_z/9
    v=coefficients(d,45);v6=(evaluate(cap,d)-sum(v[i]*(T*cap)**i for i in range(1,46) if i in (2,4) or i%2))/cap**6
    d4=4*coefficients(d-F(1,18),4)[4]*T**4
    check(d4>0 and v6>0,'norms')
    first=s2prime(F(3));q4=E4-first*E2
    check(s2(F(3))==E2,'normalization')
    C=ceil(v6+d4*abs(E2)+5)
    while True:
        J=abs(E2)+abs(E4)*cap**2+C*cap**4
        used=v6+d4*J+abs(first)*(abs(E4)+C*cap**2)+100*J**2
        if used<C:break
        C=ceil(used)+1
    check(J*cap**2<F(1,1000) and E4+C*cap**2<0,'strict quartic separation')
    center=3+E2*r*r+E4*r**4; lo=center-C*r**6; hi=center+C*r**6;eta=r**6/64
    for z,sign in [(lo,1),(hi,-1)]:
        val=3-z+r*r*s2(z)+r**4*q4
        check(sign*val > d4*r**4*abs(z-3)+v6*r**6,'endpoint sign')
    bottom=lo-16*eta
    rec={'r':r,'r_endpoint':cap,'c6':C,'tail6_ceiling':ceil(v6),'s4_derivative_ceiling':ceil(d4),
         'physical_lower':lo,'upper':hi,'original_dual_floor':bottom,
         'certificate_width':hi-bottom,'quartic_ratio_lower':E4-C*r*r,'quartic_ratio_upper':E4+C*r*r,
         'uniform_endpoint_clearance_over_r6':C-used,'eta':eta,
         'improvement_source':block_budgets()}
    transfer=graph_bound(rec)
    rec.update({k:transfer[k] for k in ('n','L0','source','tail_op','allowed_op')})
    return rec
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--r',type=F,default=ANCHOR)
    a=p.parse_args();print(json.dumps(build(a.r),indent=2,default=str))
