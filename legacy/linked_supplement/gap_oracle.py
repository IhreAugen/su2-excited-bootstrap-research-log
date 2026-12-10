#!/usr/bin/env python3
"""Any-precision strong-coupling Schur oracle, one process at a time.

A short exact preflight is followed by fair exhaustive dovetailing. An optional
--max-stage stops an incomplete search with a nonzero status. No finite order
or elapsed-time ceiling is present in the mathematical algorithm.
"""
import argparse
from fractions import Fraction as F
import itertools
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
from time import monotonic

ROOT = Path(__file__).resolve().parent

def pair_index(t):
    diagonal = (isqrt(8*t+1)-1)//2
    right = t - diagonal*(diagonal+1)//2
    return diagonal-right, right

def tuple_index(t,count):
    if count==1:
        return [t]
    left,right=pair_index(t)
    return [left]+tuple_index(right,count-1)

def rational_index(t):
    numerator,denominator=pair_index(t)
    return F(numerator,denominator+1)

def candidate(index,floor):
    if index%2==0:
        energy,order=tuple_index(index//2,2)
        u=floor+rational_index(energy)
        if floor<u<=F(33,10):
            return 'lower',u,['--lower-u',str(u)],order
    else:
        i,j,h,a,b,c,w,order=tuple_index(index//2,8)
        lo=floor+rational_index(i);hi=lo+rational_index(j);height=rational_index(h)
        ks=[rational_index(x) for x in (a,b,c)];kr=rational_index(w)
        if floor<lo<hi<F(33,10) and height>0 and kr>0 and max(ks)<1:
            return 'upper',hi,['--lo',str(lo),'--hi',str(hi),'--height',str(height),
                                '--kx',*map(str,ks),'--kr',str(kr)],order
    return None

def child(r,n,branch,opts,stage):
    # Numeric system limits are explicit resource limits, and skipped attempts
    # retain no claim. Polling in monotonic 0.5-second slices avoids passing an
    # arbitrarily large timeout into a platform millisecond counter.
    # The 2-adic valuation takes every fixed value at infinitely many
    # unbounded stages. Thus a fixed adequate phase precision receives
    # unbounded runtime, independently of the cost of high-precision work.
    bits=16+(stage & -stage).bit_length()-1
    command=[sys.executable,'-O','-B','-S',str(ROOT/'finite_witness.py'),branch,
             '--n',str(n),'--r',str(r),'--bits',str(bits),
             '--cells',str(1024*stage),'--max-terms',str(50000*stage),*opts]
    proc=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True)
    start=monotonic()
    try:
        while True:
            if monotonic()-start>=stage:
                proc.kill();proc.wait();return None
            try:
                out,_=proc.communicate(timeout=.5)
                break
            except subprocess.TimeoutExpired:
                pass
    finally:
        if proc.poll() is None:
            proc.kill();proc.wait()
    return json.loads(out) if proc.returncode==0 else None

def main():
    if hasattr(sys,'set_int_max_str_digits'):
        sys.set_int_max_str_digits(0)
    p=argparse.ArgumentParser()
    p.add_argument('--r',type=F,required=True);p.add_argument('--epsilon',type=F,required=True)
    p.add_argument('--max-stage',type=int,help='stop with incomplete status after this stage')
    args=p.parse_args();r,eps=args.r,args.epsilon
    if not 0<r<=F(1,64) or eps<=0 or (args.max_stage is not None and args.max_stage<1):
        p.error('requires 0<r<=1/64, epsilon>0 and positive optional max-stage')
    floor=F(27,10) if r<=F(1,200) else F(11,5)
    lower=(floor,None);upper=(F(33,10),None);completed=set();seen_stage=0
    # Starting band limits are only quick filters; an emitted endpoint always
    # has a machine-checked lower and upper witness, even for coarse tolerance.
    def update(task,stage):
        nonlocal lower,upper
        if task is None:return
        side,bound,opts,n=task
        if ((side=='lower' and bound<=lower[0]) or (side=='upper' and bound>=upper[0])):return
        key=(side,tuple(opts),n)
        if key in completed:return
        cert=child(r,n,side,opts,stage)
        if cert:
            entry={'command_options':opts,'stage':stage,'witness':cert}
            completed.add(key)
            if side=='lower':lower=bound,entry
            else:upper=bound,entry
    def result():
        if lower[1] and upper[1]:
            if lower[0]>=upper[0]:raise ValueError('contradictory successful witnesses')
            if upper[0]-lower[0]<=eps:
                up=upper[1]['witness']; low=lower[1]['witness']
                # When all centers are integer turns, k=0 belongs to every
                # periodic mesh. Otherwise nearest mesh points lie strictly
                # inside the verified cube as soon as 1/(2L)<radius.
                if all(F(x).denominator==1 for x in up['k']):
                    momentum_L=1
                else:
                    momentum_L=int(1/(2*F(up['k_radius'])))+1
                min_L=max(6,4*max(up['order'],low['order'])+13,momentum_L)
                print(json.dumps(dict(status='certified',r=str(r),epsilon=str(eps),
                                      all_periodic_tori_minimum_sufficient_L=min_L,
                                      lower=str(lower[0]),upper=str(upper[0]),width=str(upper[0]-lower[0]),
                                      lower_record=lower[1],upper_record=upper[1],stage=seen_stage),indent=2))
                return True
        return False
    # Common analytic center only accelerates the exhaustive stage. It is never
    # assumed to bracket the true gap. An entire width is set at most epsilon.
    width=min(eps/2,F(1,10));center=3-F(71,420)*r*r
    for n in (2,0):
        for d in (2,3,4):
            outer=width/d;lo=center-outer;hi=center+outer
            opts=['--lo',str(lo),'--hi',str(hi),'--height',str(outer),'--kr','1/1000000']
            update(('lower',lo,['--lower-u',str(lo)],n),4)
            update(('upper',hi,opts,n),4)
            if result():return
    for stage in itertools.count(1):
        if args.max_stage is not None and stage>args.max_stage:
            print(json.dumps(dict(status='incomplete',max_stage=args.max_stage,lower=str(lower[0]),upper=str(upper[0]))));sys.exit(2)
        seen_stage=stage
        for idx in range(stage):
            update(candidate(idx,floor),stage)
            if result():return
if __name__=='__main__':main()
