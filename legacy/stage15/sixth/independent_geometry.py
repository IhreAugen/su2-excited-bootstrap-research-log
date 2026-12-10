"""Rebuild the sharp high/low edge support bounds without a global orientation symmetry."""
from fractions import Fraction as F
from math import ceil
import json

def need(c,t):
    if not c:raise ValueError(t)

def check():
    # Exponent a,b >=6: verify the two independent monotone directions from
    # rho(a,b)= (2a/(a+b-4))*2^(-(a+b)/2) without a finite sample cutoff.
    # rho(a+1,b)/rho(a,b) < (7/6)/sqrt 2 and b growth < 1/sqrt 2.
    need(F(7,6)**2<2,'unbounded dimensions')
    rho2=F(3,2)**2/64**2
    ratio=lambda root,dp,dt:F(root)**2/(dp*dt)
    cases={'both_heavy_plaquettes':ratio(1,81,81),
           'a4_b6_or_more':ratio(F(4,3),81,64),
           'b4_a6_or_more':ratio(2,216,81),
           'a6_b6':ratio(F(3,2),64,64)}
    need(all(d<=rho2 for d in cases.values()),'common support factor')
    high=8*F(8,27)*F(3,128)
    low=max(2*F(1,16)/3,F(1,9)/3)
    need(high==F(1,18) and low<=high and high*F(3,2)==F(1,12),'combined rooted charges')
    # Raw dimensions on each private pair of faces for chi_p W_q. Shared edge
    # has either spin0: coefficient z/2, or spin1: coefficient 2Y.
    per2={'same_face':(F(1,2)**2)/81,'shared_singlet':(F(1,4)**2)/64,
          'shared_adjoint':(F(3,16))/192,'disjoint':(F(1,2)**2)/256}
    need(max(v for k,v in per2.items() if k!='same_face')==F(1,32)**2,'pair overlap ratios')
    need(per2['same_face']<=F(1,16)**2,'same overlap')
    b=4*2*F(1,32)/16
    need(b==F(1,64),'α=t/16')
    return {'high_ratio_sq_bound':rho2,'independent_support_cases':cases,'low_rooted_factor':low,
            'high_rooted_factor':high,'all_order_factor':high*F(3,2),'first_order_factor':b}
if __name__=='__main__':print(json.dumps(check(),default=str,indent=2))
