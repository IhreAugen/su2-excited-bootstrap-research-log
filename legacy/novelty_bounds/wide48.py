"""r<=1/48 global bulk gap generation and general linked-Schur search.
The two predicates act on all momenta in the reference energy strip (energy units kappa).
Low-order fast certificates are optional; incomplete caps never emit narrow bounds.
"""
from fractions import Fraction as F
from itertools import count
from pathlib import Path
import argparse, json, sys
from bound_compare import getrow, ratio
from independent import upper as indep_ratio
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'linked_supplement'))
import finite_witness as fw
import gap_oracle as old

def need(c,msg):
    if not c:raise ArithmeticError(msg)
def source():
    rp=F(1,47);t=32*rp/3;u=F(5,16);s=F(3,8);b=F(1,32);k=F(259,1000);cap=F(13,4)
    d=1-2*cap/9
    need(0<k<F(1,2) and k*(1-k)>=t-(1-u)*t*t and k<d,'source root')
    maj=k/4+3*(k-(1-b)*t)*(k-(1-s)*t)/(d-k)
    need(maj<F(4,5),'source majorant')
    return maj
def transplant48():
    row=getrow(48,'checkerboard');r=F(1,48);a=F(71,420);cap=F(row['energy_cap']);c=row['upper_C']
    x,y=F(9,2)-cap,F(13,2)-cap
    der=4/(8-cap)**2+F(9,2)*(1/(x*y)+cap*(1/(x*x*y)+1/(x*y*y)))
    margin=min(F(row['lower_C'])-indep_ratio(r,F(3),True),F(c)-indep_ratio(r,cap,True)-der*(a+c*r*r)/9)*r**4
    need(margin>0 and cap<=F(13,4),'endpoint residue')
    n=4;j=source()
    while j*(47*r)**(n+1)>=margin:n+=1
    return n,4*n+13,margin,j*(47*r)**(n+1)
class Wide(fw.Witness):
    def __init__(self,r,n,bits=18,maxcells=20000):
        need(0<r<=F(1,48) and n>=0,'wide parameters')
        self.r,self.n,self.bits,self.maxcells=r,n,bits,maxcells;self.visited=0
        self.band_floor=F(14,5)
        self.ratio=47*r; self.majorant=F(4,5);self.frequency=2*n+4
        self.tail=self.majorant*self.ratio**(n+1)
        self.zslope=17 # Cauchy radius 1/20 at Re z <=3.20
        self.kslope=8*self.frequency*self.majorant*self.ratio
        if n<=1:
            self.zslope=1;self.kslope=0
        elif n==2:
            self.zslope=1+10*r*r;self.kslope=8*r*r
    def lower(self,hi):
        need(hi<=F(16,5),'upper edge of search strip')
        return super().lower(hi)
    def upper(self,ks,kr,lo,hi,height):
        need(hi<F(16,5),'upper edge of search strip')
        return super().upper(ks,kr,lo,hi,height)
def generic(r,eps,stop):
    # Fair diagonal over rational witness, order, phase precision and mathematical
    # operation budget. Explicit guards bound every finite attempt; a fixed
    # successful candidate returns at a finite stage. Reuse original rational
    # Haar-polynomial, contour and inverse predicates.
    lower,up=F(14,5),F(16,5); low_rec=up_rec=None
    for j in count(1):
        if stop and j>stop:
            return dict(status='incomplete',max_stage=stop)
        bits=16+(j & -j).bit_length()-1
        for idx in range(j):
            prop=old.candidate(idx,F(14,5))
            if prop is None:continue
            side,en,opts,n=prop
            if not lower<en<up:continue
            if side=='lower':argv=None
            else:
                # upper halfwidth and center slots are exactly those of gap_oracle.candidate.
                lo=F(opts[opts.index('--lo')+1]); h=F(opts[opts.index('--height')+1])
                k0=opts.index('--kx')+1
                argv=([F(t) for t in opts[k0:k0+3]],F(opts[opts.index('--kr')+1]),lo,en,h)
            fw.q.MAX_TERMS=50000*j
            sys.setrecursionlimit(max(sys.getrecursionlimit(),4*n+1000))
            w=Wide(r,n,bits,1024*j)
            try:rec=w.lower(en) if side=='lower' else w.upper(*argv)
            except (ArithmeticError,RuntimeError,ValueError):continue
            if side=='lower':lower,low_rec=en,rec
            else:up,up_rec=en,rec
            if low_rec is None or up_rec is None:continue
            eta=min(F(1,64),eps/64)
            floor=min(lower-(10+2*lower)*eta,4-8*eta)
            if up-floor>eps:continue
            L=1 if all(F(x).denominator==1 for x in up_rec['k']) else int(1/(2*F(up_rec['k_radius'])))+1
            return dict(status='certified',native_lower=lower,upper=up,original_dual_floor=floor,
                        epsilon=eps,eta=eta,L0=max(6,4*max(low_rec['order'],up_rec['order'])+13,L),
                        lower_record=low_rec,upper_record=up_rec)
def go(r,eps,stop,force):
    need(0<r<=F(1,48) and eps>0,'input')
    source()
    if not force:
        z=getrow(48,'checkerboard');n,L,_,_=transplant48()
        a=F(71,420);low=3-a*r*r-(z['lower_C']+16)*r**4;hi=3-a*r*r+z['upper_C']*r**4
        if hi-low<=eps:return dict(status='certified',method='fourth-order remainder',r=r,epsilon=eps,
             original_dual_floor=low,upper=hi,eta=r**4,L0=L,min_reference_order=n,width=hi-low)
    return generic(r,eps,stop)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--r',type=F,default=F(1,48));ap.add_argument('--epsilon',type=F,default=F(1,250))
    ap.add_argument('--max-stage',type=int);ap.add_argument('--force-generic',action='store_true')
    args=ap.parse_args();need(args.max_stage is None or args.max_stage>0,'cap')
    result=go(args.r,args.epsilon,args.max_stage,args.force_generic)
    print(json.dumps(result,default=str,indent=2))
    sys.exit(0 if result['status']=='certified' else 2)
