"""Rational all-root Schur coefficient comparison, positive-axis orientation and checkerboard.
Dimensionless energies on the original compact SU(2) periodic cubic Hamiltonian.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import argparse,json
from pathlib import Path

A2=F(71,420)
# tx/r; root k_2/t^2; D_1/t; PBP/k; A_1/t.
MODE={'baseline':(F(32,3),F(1),F(1),F(3),F(1,32)),
      'signed':(F(32,3),F(5,16),F(3,8),F(1,4),F(1,32)),
      'checkerboard':(F(16,3),F(45,128),F(27,64),F(1,4),F(1,32))}
def need(c,m):
    if not c:raise ArithmeticError(m)
@lru_cache(maxsize=4096)
def ratio(r,hi,mode,degree=45):
    l,u,s,g,b=MODE[mode]
    t=l*r
    d=1-hi/F(9,2)
    q=t-(1-u)*t*t
    grid=10**24
    R=(1-4*q)*grid**2
    k=F(grid-isqrt(R.numerator//R.denominator),2*grid)
    need(t<=k<min(F(1,2),d) and k*(1-k)>=q,'small root')
    v=g*k+3*(k-(1-b)*t)*(k-(1-s)*t)/(d-k)
    # k=t+u*t**2 at second order; for j>=3 reuse k*k.
    co=[F(0),t,u*t*t]
    ret=[F(0)]
    drop=F(0)
    for j in range(1,degree+1):
        if j>=3:co.append(sum(co[i]*co[j-i] for i in range(1,j)))
        num=sum((co[i]-(1-b)*t*(i==1))*(co[j-i]-(1-s)*t*(j-i==1)) for i in range(1,j))
        ret.append((num+sum(co[i]*ret[j-i] for i in range(1,j)))/d)
        coeff=g*co[j]+3*ret[j]
        need(coeff>=0,'positive shifted coefficient')
        if j==2 or j%2:drop+=coeff
    return (v-drop)/r**4

def iceil(x):return -((-x.numerator)//x.denominator)
def floor_decimal(x,p=14):
  z=x.numerator*10**p//x.denominator
  return format(z//10**p,'.0f')+'.'+str(z%10**p).zfill(p)
def ceil_decimal(x,p=14):return floor_decimal(x+F(1,10**p),p)
def getrow(den,mode):
    r=F(1,den); down=iceil(ratio(r,F(3),mode))+1
    # Choose a convenient dyadic upper cap, then solve the explicit end-sign budget.
    caps=[F(3),F(30001,10000),F(3001,1000),F(301,100),F(303,100),F(31,10),F(323,100)]
    record=None
    for cap in caps:
        w=ratio(r,cap,mode)
        cp=F(3,16)*(1/((F(9,2)-cap)*(F(13,2)-cap))+
                    cap/((F(9,2)-cap)**2*(F(13,2)-cap))+
                    cap/((F(9,2)-cap)*(F(13,2)-cap)**2))
        slope=4/(8-cap)**2+24*cp
        c=iceil((w+slope/9*A2)/(1-slope/9*r*r))+1
        yp=3-A2*r*r+c*r**4
        if yp<=cap:
            record=(c,yp,cap)
            break
    lower=3-A2*r*r-down*r**4
    out={'den':den,'mode':mode,'lower_C':down,'lower_true':str(lower),'Ky_Fan_lower':str(lower-16*r**4),
         'lower':floor_decimal(lower-16*r**4),'upper_C':record[0] if record else None}
    if record:out.update(upper=str(record[1]),upper_ceiling=ceil_decimal(record[1]),energy_cap=str(record[2]),width=str(record[1]-lower+16*r**4))
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--modes',nargs='+',default=['signed','checkerboard'],choices=list(MODE))
    ap.add_argument('--denoms',type=int,nargs='+',default=[5000,2380,1000,800,500,200,100,64])
    a=ap.parse_args()
    print(json.dumps([getrow(den,mode) for mode in a.modes for den in a.denoms],indent=2))
