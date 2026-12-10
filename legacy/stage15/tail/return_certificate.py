"""Rational all-momentum/all-period scalar endpoint after complete complement return estimate.

--r is a positive rational at most 1/2500; the majorant is evaluated at the fixed
endpoint to make this meaningful even for tiny rational inputs. Only Python stdlib.
"""
import argparse
from fractions import Fraction as Q
import json
from math import ceil, isqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'next_su2'))
from gap6 import s2, s2prime
from independent_root import graph_bound
from certify import plan

E2=-Q(71,420)
E4=-Q(12097402853,63567504000)
END=Q(1,2500)
B=Q(1,32)
A=Q(1,9)
U=Q(45,128)
D=Q(27,64)
G=Q(1,4)

def need(ok,label):
    if not ok:
        raise ArithmeticError(label)

def series(d,n,all_return=A,b=B):
    k=[Q(0),Q(1),U]
    inv=[1/d]
    values=[Q(0)]
    for j in range(1,n+1):
        if j>=3:k.append(sum(k[i]*k[j-i] for i in range(1,j)))
        inv.append(sum(k[i]*inv[j-i] for i in range(1,j+1))/d)
        term=Q(0)
        for i in range(1,j):
            ret=b if i==1 else all_return*k[i]
            for h in range(1,j+1-i):
                emit=D if h==1 else k[h]
                term+=ret*emit*inv[j-i-h]
        values.append(G*k[j]+3*term)
    return values

def evaluate(t,d,all_return=A,b=B):
    x=t-(1-U)*t*t
    scale=10**90
    sq=(1-4*x)*scale**2
    k=Q(scale-isqrt(sq.numerator//sq.denominator),2*scale)
    need(t<=k<Q(1,2) and 0<k<d and k*(1-k)>=x,'small root')
    return G*k+3*(b*t+all_return*(k-t))*(D*t+k-t)/(d-k)

def decimals(q,digits,up):
    n=10**digits
    w=ceil(q*n) if up else q.numerator*n//q.denominator
    return f'{w//n}.{w%n:0{digits}d}'

def certify(r=END,star=END,a=A,b=B,momentum_cap=END):
    # The wider anchor requires the separate full-momentum proof in this edition.
    # The default only invokes the preceding 1/2500 minimum theorem.
    need(momentum_cap in (END,Q(1,1800)) and 0<r<=star<=momentum_cap,'certified GNS minimum range')
    need(a in (A,Q(1,12),Q(1,6)) and b in (B,Q(1,64)), 'certified complete return bounds')
    cap=Q(3001,1000)
    radius=Q(1,4)
    d=1-2*cap/9
    t=16*star/3
    co=series(d,45,a,b)
    tail=evaluate(t,d,a,b)-sum(c*t**i for i,c in enumerate(co) if i%2 or i in (2,4))
    need(tail>0,'positive estimated tail')
    v=tail/star**6
    d4=series(1-2*(cap+radius)/9,4,a,b)[4]*Q(16,3)**4/radius
    df=s2prime(Q(3))
    q4=E4-E2*df
    C=ceil(v+d4*abs(E2)+6)
    while True:
        J=abs(E2)+abs(E4)*star**2+C*star**4
        cost=v+d4*J+abs(df)*(abs(E4)+C*star**2)+100*J*J
        if cost<C:break
        C+=max(1,ceil(cost-C)+1)
        need(C<10**8,'barrier overflow')
    H=cap+radius
    need((Q(1,4)+4/(8-H)+Q(9,2)*H/((Q(9,2)-H)*(Q(13,2)-H)))/9<2,'s2 Cauchy')
    need(2/radius**2<100 and J*star**2<=Q(1,1000),'s2 Taylor and energy location')
    center=3+E2*r*r+E4*r**4
    lo=center-C*r**6
    hi=center+C*r**6
    eta=r**6/64
    for sign,z in [(1,lo),(-1,hi)]:
        need(sign*(3-z+r*r*s2(z)+r**4*q4)>r**4*d4*abs(z-3)+r**6*v,'actual sign')
    need(s2(Q(3))==E2 and C*star**2<abs(E4),'resolved fourth sign')
    native={'r':r,'eta':eta,'uniform_endpoint_clearance_over_r6':C-cost}
    period=graph_bound(native)
    cutoff=plan(r,period['L0'],period['n'],eta)
    qflo=lo-16*eta
    return dict(r=r,anchor=star,return_norm_higher=a,C6=C,old_C6=3900646,
                tail_C6_ceiling=ceil(v),s4_derivative_ceiling=ceil(d4),e2=E2,e4=E4,
                s4_at3=q4,strict_surplus_over_r6=C-cost,eta=eta,
                lower_native=lo,lower_KyFan=qflo,upper=hi,width=hi-qflo,
                lower_floor_20dp=decimals(qflo,20,False),upper_ceil_20dp=decimals(hi,20,True),
                quartic_defect_interval=[E4-C*r*r,E4+C*r*r],all_periods=period,
                first_member=cutoff,signed_shift_strict=hi<3+E2*r*r)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--r',type=Q,default=END)
    params=ap.parse_args()
    print(json.dumps(certify(params.r),indent=2,default=str))
