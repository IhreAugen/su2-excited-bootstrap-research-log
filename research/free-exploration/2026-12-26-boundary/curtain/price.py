"""Certified integration on the full quadrant for two-port components."""
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
import sys

from charge import need,COST,joint
from walks import XI,TAU,chain
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'exterior'))
from sides import SCALE,up,down,step,cubic,certify,tree,marked

DENS=128
UNTIL=32
S=SCALE
END=DENS*UNTIL
F={0:Q(2,25),Q(1,9):Q(1)}
Z=Q(3,2)
ROOT=1/(Q(1,9)-TAU)
GAP=Q(17,20)
SPLIT=8     # candidate break points every 1/8 in the child's length
LIMIT=20


@cache
def exp_seq(p,hi):
    """Integer outward enclosures of S exp(-p j/DENS), j=0,...,END."""
    lo,top=step(abs(p)/DENS)
    if p<0:
        lo,top=S*S//top,-(-S*S//lo)
    ans=[S]
    for j in range(END):
        ans.append(-(-ans[-1]*top//S) if hi else ans[-1]*lo//S)
    return ans


def decay(p,w,hi=True):
    return Q(exp_seq(p,hi)[int(w*DENS)],S)


def gauss(price,w):
    # Upper integral of v exp(tau*v) F(v)^3 from zero to w.
    cost=0
    for r,c in cubic(F).items():
        q=r-TAU
        if q<0:
            cost+=c*w*w*decay(q,w)/2
        else:
            cost+=c*(1-(1+w*q)*decay(q,w,False))/(q*q)
    return up(S*price*cost)


def laplace(b,w,extra):
    # Upper coefficients for the tail integral of
    # exp(-b*v)(u+v+extra) F(v)^3.
    x=y=0
    for p,c in cubic(F).items():
        m=b+p
        need(m>0,'v decay')
        z=c*decay(m,w)/m
        x+=z*(w+extra+1/m)
        y+=z
    return x,y


def prices(f,adjacent):
    d=3
    # Parent degree 3 dominates the other degrees at fixed child degree.
    ci,cj=COST[d],COST[f]
    overlap=ci+cj-joint(d,f)
    need(overlap>=0,'overlap')
    share=Q(1,2) if f==3 else 0
    factor=(4-f)*Z/4
    rates=TAU+(0 if adjacent else Q(1,60))
    loss=XI if adjacent else Q(1)
    m1=chain(d,f)[0]/2*(loss if adjacent else Q(1,2))
    m2=loss*factor
    value=ci-rates
    terms=((value,cj-rates,2/(GAP-2*TAU)),
           (value-share*overlap,cj-rates-(1-share)*overlap,0))
    tab=[]
    for i in range(SPLIT*LIMIT+1):
        w=Q(i,SPLIT)
        k=gauss(m1*factor,w)
        cols=[]
        for a,b,c in terms:
            x,y=laplace(b,w,c)
            cols.append((up(S*m2*x),up(S*m2*y)))
        tab.append((k,*cols))
    ea,eb=(exp_seq(a,True) for a,b,c in terms)
    growing=exp_seq(-TAU,True)
    rest=min(ci,cj,joint(d,f)/2)
    unused=exp_seq(rest,True)
    lower=exp_seq(Q(1,9),False)
    margin=S*10
    root=0
    at=0
    chosen=0
    for j in range(END):
        # Polynomials at the right edge of the cell, decays at the left.
        u=j+1
        X=growing[u]*u
        Y=ea[j]
        W=eb[j]
        t,k=min((x*X+(a*DENS+b*u)*Y+(c*DENS+v*u)*W,k)
                for k,(x,(a,b),(c,v)) in enumerate(tab))
        bound=unused[j]-(-t//(S*DENS))
        z=down(S*F[0])+lower[u]-bound
        if z<margin:
            margin,at,chosen=z,j,k
        root+=bound*growing[u]
    # All larger u: split at w=0 and use the two explicit exponential tails.
    e=decay(rest,Q(UNTIL))
    root_tail=decay(rest-TAU,Q(UNTIL))/(rest-TAU)
    for a,b,c in terms:
        x,y=laplace(b,Q(0),c)
        need((a-TAU)*UNTIL>1,'decreasing')
        e+=m2*(x+y*UNTIL)*decay(a,Q(UNTIL))
        root_tail+=m2*decay(a-TAU,Q(UNTIL))*(x+y*(UNTIL+1/(a-TAU)))/(a-TAU)
    integrated=Q(root,S*S*DENS)+root_tail
    print('child',f,'adjacent' if adjacent else 'far','min cell',Q(at,DENS),
          'split',Q(chosen,SPLIT),'margin millionths',margin*10**6//S,
          'tail millionths',down((F[0]-e)*10**6),'root thousandths',up(integrated*1000))
    need(margin>0 and e<F[0] and integrated<ROOT,(margin,e,integrated))


def main():
    need(DENS%SPLIT==0 and LIMIT<=UNTIL,'mesh')
    print('length cells',END,'width',Q(1,DENS),'candidate splits',1+SPLIT*LIMIT)
    for f in (1,2,3):
        for d in (1,2,3):
            need(COST[d]>=COST[3] and COST[d]-joint(d,f)<=COST[3]-joint(3,f),'worst parent')
        for near in (True,False):
            prices(f,near)
    eta,y=Q(3,50),Q(1,100)
    certify(*tree(F,{Q(3,4):Q(1)},Z,eta,y))
    reserve=Q(41,40)
    need((Z/reserve/XI)**64>=Q(4,3)/(y*y*eta**5),'cycles')
    marked(10**14,4*3*3**3*ROOT*Z*sum(F.values())**3,1/reserve,5)


if __name__=='__main__':
    main()
