"""Independent Lagrange-inversion replay of the 1/48 all-period separation."""
from fractions import Fraction as F
from independent import upper,verify,req
from bound_compare import getrow
from wide48 import transplant48
import json
r=F(1,48); worst=1
for i in range(1250,1280):
    lo,hi=F(i,400),F(i+1,400)
    c=3*hi/(16*(F(9,2)-hi)*(F(13,2)-hi))
    s=r*r*(F(1,4)+4/(8-hi)+24*c)/9
    m=lo-3-s-upper(r,hi,False)*r**4
    req(m>F(1,100),'independent Schur tail')
    worst=min(worst,m)
for mode in ('signed','checkerboard'):
    verify(getrow(48,mode))
n,L,g,e=transplant48()
req(n==715 and L==2873 and g>e>0,'independent affine endpoints')
print(json.dumps(dict(validated_cells=30,minimum_margin=float(worst),
                      replayed_fourth_rows=2,n=n,L0=L),indent=2))
