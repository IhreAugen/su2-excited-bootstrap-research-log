"""An effective order and L0 for using bipartite Fourier margins on all tori."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import json
from independent import upper
def req(ok,why):
    if not ok:raise ArithmeticError(why)
def compute(z):
    req(z['mode']=='checkerboard','bipartite coefficient needed')
    r=F(1,z['den']);C=z['upper_C'];a=F(71,420);cap=F(z['energy_cap'])
    x,y=F(9,2)-cap,F(13,2)-cap
    der=4/(8-cap)**2+F(9,2)*(1/(x*y)+cap*(1/(x*x*y)+1/(x*y*y)))
    clearance=min(z['lower_C']-upper(r,F(3),True),C-upper(r,cap,True)-der*(a+C*r*r)/9)*r**4
    req(clearance>0,'strict Schur margins')
    # Entire high tail after degree n on an odd torus. Use deliberately old
    # positive-axis majorant at source radius 1/60, adequate at z<=3.01.
    rp=F(1,60);q=32*rp/3;M=10**20
    rad=(1-4*q)*M*M
    k=(M-isqrt(rad.numerator//rad.denominator))/(2*F(M))
    d=1-2*cap/9
    req(k*(1-k)>=q and k<d,'positive-axis resolvent')
    allsum=3*k+3*k*k/(d-k)
    n=2
    while allsum*(r/rp)**(n+1)>=clearance:n+=1
    return dict(r=str(r),n=n,L0=4*n+13,tail=str(allsum*(r/rp)**(n+1)),clearance=str(clearance),
                even_L0=6,source='1/60')
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('new_rows.json').read_text())
    print(json.dumps([compute(z) for z in data if z['mode']=='checkerboard'],indent=2))
