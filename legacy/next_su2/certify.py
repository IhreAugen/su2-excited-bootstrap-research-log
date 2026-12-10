"""Certified cubic SU(2) original two-level gap intervals for rational inputs.

Select a previously verified reference coupling above the input, independent
of its denominator. Optionally request a finer width or a finite-member plan.
All printed energy endpoints and tolerances are exact rational numbers.
"""
import argparse
from fractions import Fraction as F
import json
from functools import lru_cache
from math import ceil
from pathlib import Path
import sys
from gap6 import native_rows
from independent_root import fixed_row, graph_bound

ROOT=Path(__file__).resolve().parents[1]
STAR=(F(1,10000),F(1,5000),F(1,2500))
if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)

def require(ok,message):
    if not ok:
        raise ValueError(message)

def plan(r,L,n0,eta):
    # Keep the numerical power-of-two comparisons symbolic when J is extensive.
    # These ceilings are a sufficient choice; they need not be minimal.
    edges=3*L**3
    rho=128*r/3
    require(0<rho<1,'vacuum geometric bound')
    p=16*r/(1-rho)
    eta_log=max(0,eta.denominator.bit_length()-eta.numerator.bit_length()+1)
    volume_log=max(0,(edges*p).numerator.bit_length()-(edges*p).denominator.bit_length()+1)
    h=1
    while rho**h>F(1,2):h+=1
    m=max(n0,6,h*(eta_log+volume_log))
    lo,hi=max(6,n0),m
    while lo<hi:
        mid=(lo+hi)//2
        if edges*p*rho**mid<=eta:hi=mid
        else:lo=mid+1
    m=lo
    size=ceil(edges*p)
    order=max(6*size+16,2*size+eta_log,size+2+eta_log)
    j=0;v=w=F(1)
    while True:
        j+=1;c=F(j*(j+2),4)
        v*=4*r/c
        if c>4:w=min(F(1),4*r*w/(c-4))
        if max(edges*v*v,edges*w*w)>=1:continue
        e0=2*r*edges*v/(1-edges*v*v)
        e1=(8*edges*w*w+2*r*edges*w)/(1-edges*w*w)
        if max(e0,e1)<=eta:break
    require(edges*p*rho**m<=eta and order>=2*size+eta_log and
            2*order>=2+2*size+eta_log,'dyadic total-error budget')
    return dict(L=L,m=m,J=order,N=max(j-1,m*order),N_tail=j-1,Lambda=4,
                eps0_ceiling=e0,eps1_ceiling=e1,U_expanded=False,
                mode='integer exponents only; sufficient sizes')
@lru_cache(maxsize=3)
def verify_anchor(reference):
    row=native_rows(reference,reference)
    fixed_row(row)
    return row

def narrow(r,plan_L=None):
    reference=next(s for s in STAR if r<=s)
    anchor=verify_anchor(reference)
    row=native_rows(r,reference)
    power=graph_bound(row)
    # Independent quadratic/quartic combination with signs in a different form.
    x2=-F(71,420); x4=-F(12097402853,63567504000)
    c=anchor['c6']; down=3+x2*r**2+(x4-c*r**2)*r**4
    up=3+x2*r**2+(x4+c*r**2)*r**4
    dual=down-r**6/4
    require(down==row['true_lower'] and up==row['upper'] and dual==row['kyfan_floor'],
            'independent rational reconstruction failed')
    result=dict(status='certified',method='scalar fourth coefficient with sixth-order remainder',
                r=r,reference_coupling=reference,physical_GNS_lower=down,upper=up,
                original_dual_floor=dual,certificate_width=up-dual,eta=row['eta'],
                c6=c,L0=power['L0'],min_reference_order=power['n'],
                transfer_error_ceiling=power['tail_op'],allowed_error=power['allowed_op'])
    if plan_L is not None:
        L=power['L0'] if plan_L=='first' else int(plan_L)
        require(L>=power['L0'],'plan-L lies below certified L0')
        result['finite_member_plan']=plan(r,L,power['n'],row['eta'])
    return result

def wide(r,eps,max_stage,plan_L):
    lib=ROOT/'novelty_bounds'
    sys.path.insert(0,str(lib))
    from wide48 import go
    rec=go(r,eps,max_stage,False)
    if rec['status']!='certified':
        return dict(status='incomplete',requested_width=eps,r=r,search_record=rec)
    floor=F(rec['original_dual_floor']); upper=F(rec['upper']); eta=F(rec['eta'])
    require(upper-floor<=eps and floor>0,'wide energy budget failed')
    if 'lower_record' in rec:
        n=rec['lower_record']['order']
        tau=F(rec['native_lower'])
    else:
        n=rec['min_reference_order'];tau=floor+16*r**4
    result=dict(status='certified',method='all-period connected Schur',r=r,
                physical_GNS_lower=tau,original_dual_floor=floor,upper=upper,
                certificate_width=upper-floor,L0=rec['L0'],min_reference_order=n,
                eta=eta,search_record=rec)
    if plan_L is not None:
        L=rec['L0'] if plan_L=='first' else int(plan_L)
        require(L>=rec['L0'],'plan-L lies below certified L0')
        result['finite_member_plan']=plan(r,L,n,eta)
    return result

def solve(r,epsilon=None,max_stage=None,plan_L=None):
    require(0<r<=F(1,48),'supported coupling is 0<r<=1/48')
    require(epsilon is None or epsilon>0,'epsilon must be positive')
    require(max_stage is None or max_stage>0,'max-stage must be positive')
    analytic=None
    if r<=STAR[-1]:
        analytic=narrow(r)
        if epsilon is None or analytic['certificate_width']<=epsilon:
            return analytic if plan_L is None else narrow(r,plan_L)
    # Coarsest default lets wide48 emit its rigorous fourth-order envelope.
    ans=wide(r,F(1) if epsilon is None else epsilon,max_stage,plan_L)
    if ans['status']=='incomplete' and analytic is not None:
        ans['available_enclosure']=analytic
    return ans

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--r',required=True,type=F,help='positive rational coupling at most 1/48')
    parser.add_argument('--epsilon',type=F,help='requested width, may launch expensive general search')
    parser.add_argument('--max-stage',type=int,help='cap general search, exit 2 if no certificate')
    parser.add_argument('--plan-L',help='first or a size at/above the certified L0 (size recipe only)')
    a=parser.parse_args()
    try: data=solve(a.r,a.epsilon,a.max_stage,a.plan_L)
    except ValueError as exc: parser.error(str(exc))
    print(json.dumps(data,default=str,indent=2))
    return 0 if data['status']=='certified' else 2

if __name__=='__main__':
    sys.exit(main())
