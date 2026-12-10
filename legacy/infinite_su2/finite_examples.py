"""Produce original trace-2 restricted-dual witnesses and original trial energies."""
from fractions import Fraction as F
from math import ceil,isqrt
from itertools import product
import json

def need(v,why):
    if not v: raise ArithmeticError(why)

def trial(L,r):
    n=3*L**3; alpha=r/3
    haar=[F(1),F(0),F(n,4),F(0),F(3*n**2-n,16),F(0)]
    b=(1,alpha,alpha**2/2); db=(alpha,alpha**2)
    norm=sum(x*y*haar[i+j] for i,x in enumerate(b) for j,y in enumerate(b))
    ekin=sum(x*y*3*haar[i+j+2]/(i+j+1) for i,x in enumerate(db) for j,y in enumerate(db))
    magnetic=sum(x*y*haar[i+j+1] for i,x in enumerate(b) for j,y in enumerate(b))
    U=(ekin-r*magnetic)/norm
    tau=3-32*r; eta=r**4; S=n*alpha
    zeta=min(1,3**ceil(S)*S*alpha**2*(isqrt(3*n*n-n)+1)/12)
    nu=4*n*alpha*alpha; ell=-nu
    # Exact optimum of the two-variable LP; y=u(1-zeta)-nu-eta.
    u=tau if 1-2*zeta>=0 else F(0)
    y=u*(1-zeta)-nu-eta; s=2*y-u
    f=t=F(1); j=0
    while True:
        j+=1; c=F(j*(j+2),4);f*=4*r/c
        if c>4:t=min(1,4*r*t/(c-4))
        if j<3 or n*f*f>=1 or n*t*t>=1: continue
        e0=2*r*n*f/(1-n*f*f);e1=(8*n*t*t+2*r*n*t)/(1-n*t*t)
        if max(e0,e1)<=eta:break
    d0=U-ell+e0
    need(norm>0 and 0<=u<=tau and y<=u*(1-zeta)-nu-eta,"dual feasibility")
    return dict(L=L,r=str(r),N=j-1,Lambda=4,s_A=s,ell_A=ell,U=U,
                epsilon0=e0,epsilon1=e1,d0=d0,B_L=min(s-2*U-e0-e1,4-2*d0),
                u=u,y=y,trial_norm_squared=norm,zeta=zeta,
                low=s-2*U-e0-e1,high=4-2*d0,
                restricted_LP_status="exact optimum",primal_inequality_violation=0)

if __name__=="__main__":
    rows=[trial(L,F(1,d)) for L,d in [(6,5000),(7,2380),(6,64),(8,64)]]
    print(json.dumps(rows,default=str,indent=2))
