"""All-period continuation of first-band separation and bulk computability to r=1/48."""
from fractions import Fraction as F
import json
from bound_compare import ratio,getrow

def need(c,s):
    if not c:raise ArithmeticError(s)
r=F(1,48);t=32*r/3;u=F(5,16)
kr=F(253,1000);q=t-(1-u)*t*t
need(kr*(1-kr)>=q and kr<F(1,2) and 3*(1-kr)>2,'gap from vacuum')
lo=F(25,8);hi=F(16,5);marg=[]
for j in range(1250,1280):
    a,b=F(j,400),F(j+1,400)
    second=r**2/9*(F(1,4)+4/(8-b)+F(9,2)*b/((F(9,2)-b)*(F(13,2)-b)))
    m=a-3-second-r**4*ratio(r,b,'signed')
    need(m>F(1,100),'h=3 shell elimination')
    marg.append(m)
need(hi-lo>F(1,16) and 32*3*r<=2,'spectral flow filter and LR')
need(0<128*r/3==F(8,9)<1,'extensive old Catalan compiler')
print(json.dumps(dict(r=str(r),L0=6,separation=[str(lo),str(hi)],cells=30,
                      low_vacuum_separation=">2",kernel_perturbation_k=str(kr),
                      minimum_margin_lower="1/100",minimum_margin_measured=float(min(marg)),
                      spectral_flow_frequency="1/16",rho="8/9",
                      gap_enclosure=getrow(48,'signed')),indent=2))
