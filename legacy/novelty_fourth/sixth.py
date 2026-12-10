"""Rigorous Cauchy envelope for cubic-scalar eigenvalue using parity through order five."""
from fractions import Fraction as F
from math import isqrt
import json
def budget(r,source,rad):
    t=32*source/3;grid=10**18
    if 4*t>=1: return None
    disc=(1-4*t)*grid**2
    k=F(grid-isqrt(disc.numerator//disc.denominator),2*grid)
    d=1-(3+rad)/F(9,2);b=F(1,32)
    if k>=d:return None
    V=3*k+3*(k-(1-b)*t)*k/(d-k)
    c1=3*t;c2=(3+3*b/d)*t*t
    c3=(6+3*(1+b)/d+3*b/d**2)*t**3
    maxz=3+rad
    second=(source/3)**2*(F(1,4)+4/(8-maxz)
                 +24*3*maxz/(16*(F(9,2)-maxz)*(F(13,2)-maxz)))
    if rad <= V-c1-c2-c3+second or source<=r:return None
    return rad*(r/source)**6/(1-r/source)
def best(r):
    cands=[(cost,F(n,10000),F(d,10000)) for n in range(5,176,2) for d in [1,3,10,30,60,100,200,300,500,800,1200,1600,2000,2500,3000]
               if (cost:=budget(r,F(n,10000),F(d,10000))) is not None]
    return min(cands)
if __name__=='__main__':
    r=F(1,5000);err,s,rad=best(r);coef=F(-12097402853,63567504000)
    cen=3-F(71,420)*r*r+coef*r**4
    print(json.dumps(dict(ref_r=str(r),source_r=str(s),energy_disk_radius=str(rad),tail=str(err),
                          tail_decimal=float(err),energy_center=str(cen),upper=str(cen+err)),indent=2))
