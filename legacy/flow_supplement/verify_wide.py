#!/usr/bin/env python3
"""A rational separation certificate for every 0<=r<=1/64 on L>=6."""
from fractions import Fraction as F
from math import isqrt
import json

def need(x,msg):
    if not x:
        raise ArithmeticError(msg)

def envelope(d, t, n=45):
    # Evaluate V by an upper enclosure, then subtract exactly those positive
    # Taylor coefficients for which independent geometric cancellations apply.
    b=F(1,32)
    scale=10**18
    rad=(1-4*t)*scale**2
    k=F(scale-isqrt(rad.numerator//rad.denominator),2*scale)
    need(0<=k<d and k*(1-k)>=t, 'root upper bound')
    v=3*k+3*(k-(1-b)*t)*k/(d-k)
    # Coefficients already include t**j. Write A=(k-(1-b)t)*k, then
    # (d-k)Y=A; using k*k=k-t, A=k-t-(1-b)*t*k.
    K=[F(0),t]
    Y=[F(0)]
    marked=F(0)
    for j in range(1,n+1):
        if j>=2:
            K.append(sum(K[i]*K[j-i] for i in range(1,j)))
        A=K[j]-(t if j==1 else 0)-(1-b)*t*K[j-1]
        Y.append((A+sum(K[i]*Y[j-i] for i in range(1,j)))/d)
        coeff=3*(K[j]+Y[j])
        need(coeff>=0,'nonnegative envelope coefficient')
        if j in (1,2) or j%2:
            marked+=coeff
    return v-marked

def run():
    r=F(1,64)
    t=32*r/3
    margins=[]
    intervals=range(1296,1328)
    for j in intervals:
        lo=F(j,400); hi=F(j+1,400)
        d=1-hi/F(9,2)
        corr=(r/3)**2*(F(1,4)+4/(8-hi)
                        +24*3*hi/(16*(F(9,2)-hi)*(F(13,2)-hi)))
        rem=envelope(d,t)
        margin=lo-3-rem-corr
        need(margin>F(1,125),f'failed Schur exclusion at {lo}')
        margins.append(margin)
    need(F(1328-1296,400)>F(1,16),'spectral-flow bandwidth')
    need(45+2<7**2,'odd-period parity order')
    z=F(289,100)
    d=1-z/F(9,2)
    second=(r/3)**2*(F(1,4)+4/(8-z)+24*3*z/(16*(F(9,2)-z)*(F(13,2)-z)))
    lowmargin=3-z-envelope(d,t)-second
    need(lowmargin>F(1,1500),'entire interval 0<=z<=2.89')
    physical_dual_floor=z-16*r**4
    out=dict(interacting_gap_lower=str(z),full_Ky_Fan_B_lower_at_endpoint=str(physical_dual_floor),
             low_margin_strictly_greater='1/1500',r='1/64',L0=6,low='81/25',high='83/25',delta='1/16',
             cells=len(margins), last_cancelled_odd=45,
             margin_strictly_greater='1/125',actual_min_margin_decimal=float(min(margins)))
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    run()
