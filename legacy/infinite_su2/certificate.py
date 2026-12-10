"""Exact rational verifier for the infinite cubic SU(2) scalar gap enclosures.

All dimensions are physical energies divided by kappa. This program checks the
finite numerical inequalities in the accompanying proofs. It never discretizes
a continuous momentum or sets the actual physical electric field to a cutoff.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path
import json

A = Q(71, 420)
B = Q(1, 32)

# (r endpoint, lower quartic budget, scalar upper budget, upper-energy cap)
CASES = (
    (5000, 955230, 955230, Q(3)),
    (2380, 955530, 955530, Q(3)),
    (200, 1013570, 1014200, Q(30007, 10000)),
    (100, 1241040, 1258380, Q(3013, 1000)),
    (64, 2179020, None, None),
)

def require(ok, what):
    if not ok:
        raise ArithmeticError(what)

def remainder_ratio(r, energy_cap, order=45):
    """Coefficient removal only at geometrically absent orders; still keep all j>45."""
    t = 32*r/3
    d = 1-2*energy_cap/9
    grid = 10**22
    rad = (1-4*t)*grid**2
    k = Q(grid-isqrt(rad.numerator//rad.denominator), 2*grid)
    require(0 < k < min(d, Q(1,2)) and k*(1-k)>=t, "positive resolvent")
    value = 3*k+3*(k-(1-B)*t)*k/(d-k)
    # power series k(t) = sum Cat_{j-1} t^j; factor (d-k)^(-1).
    cat=[Q(0)]+[Q(comb(2*j-2,j-1),j) for j in range(1,order+1)]
    inv=[1/d]
    series=[Q(0)]*(order+1)
    for j in range(1,order+1):
        inv.append(sum(cat[i]*inv[j-i] for i in range(1,j+1))/d)
    for j in range(1,order+1):
        # [k-(1-b)t]k = k-t-(1-b)t k
        v=cat[j]-int(j==1)-(1-B)*cat[j-1]
        require(v>=0,"nonnegative numerator")
        for h in range(j,order+1):
            series[h]+=v*inv[h-j]
    remove=sum(3*(cat[j]+series[j])*t**j for j in range(1,order+1) if j==2 or j%2)
    return (value-remove)/r**4

def local_trial(r):
    u=4*r/(3-4*r)
    m=(1-u*u)/4-r*u
    v=m-(u+u*u)**2
    require(v>0 and 0<m<1,"single plaquette variance")
    return (1-m)/v

def check_row(den,low,up,cap):
    r=Q(1,den)
    lower_coeff=remainder_ratio(r,Q(3))
    require(lower_coeff<low,"lower fourth order budget")
    row=dict(den=den,lower_coefficient_ceiling=str(lower_coeff),lower_budget=low)
    if up is not None:
        # Positive coefficients make the ratio largest at the endpoint.
        # 3 - a x + C x^2 convex on [0, r^2]; test endpoints.
        require(cap>=max(3,3-A*r*r+up*r**4),"invalid z cap")
        d=1-2*cap/9
        # Bound the derivative on the interval between 3 and the scalar test point.
        cprime=Q(3,16)*(1/((Q(9,2)-cap)*(Q(13,2)-cap))+
                cap/((Q(9,2)-cap)**2*(Q(13,2)-cap))+
                cap/((Q(9,2)-cap)*(Q(13,2)-cap)**2))
        slope=4/(8-cap)**2+24*cprime
        require(slope<6 and d>0,"scalar derivative guard")
        ratio=remainder_ratio(r,cap)
        require(ratio+Q(6,9)*(A+up*r**2)<up,"upper sign at test energy")
        row.update(upper_budget=up,upper_energy_cap=str(cap),upper_coefficient_ceiling=str(ratio))
    return row

def enclosure(r):
    require(0<r<=Q(1,64),"r must lie in (0, 1/64]")
    den,low,up,cap=next(row for row in CASES if r<=Q(1,row[0]))
    check_row(den,low,up,cap)
    original_dual=3-A*r*r-(low+16)*r**4
    # The real full-complement test at z=2.89 is uniform through r=1/64.
    edge=Q(289,100); end=Q(1,64)
    corr=(end/3)**2*(Q(1,4)+4/(8-edge)+
            24*3*edge/(16*(Q(9,2)-edge)*(Q(13,2)-edge)))
    require(3-edge-remainder_ratio(end,edge)*end**4-corr>Q(1,1500),
            "wide-coupling lower exclusion")
    original_dual=max(original_dual,edge-16*r**4)
    lower=max(original_dual,edge)
    upper=local_trial(r)
    source="single plaquette"
    if up is not None:
        scalar_upper=3-A*r*r+up*r**4
        if scalar_upper<upper:
            upper=scalar_upper
            source="scalar Schur root (exact finite vacuum) and GNS band transport"
    require(0<lower<=upper,"gap bracket")
    result=dict(r=r,original_dual=original_dual,lower=lower,upper=upper,width=upper-lower,upper_source=source)
    if r<=Q(1,5000):
        c=1686000
        result.update(W_lower=3-A*r*r-c*r**4,W_upper=3-A*r*r+c*r**4,W_weight=r**3/4040)
        require(result["W_upper"]<3,"sub-three local window")
    return result

def encode(obj):
    if not isinstance(obj,Q):
        raise TypeError(type(obj))
    return str(obj)

def main():
    parser=ArgumentParser()
    parser.add_argument("--r",type=Q)
    parser.add_argument("--check",type=Path,help="independently recalculate all fields and compare to stored JSON")
    args=parser.parse_args()
    if args.r is None:
        obj=dict(coefficients=[check_row(*row) for row in CASES],
                 intervals=[enclosure(Q(1,row[0])) for row in CASES])
    else:
        obj=enclosure(args.r)
    data=json.loads(json.dumps(obj,default=encode))
    if args.check:
        require(json.loads(args.check.read_text())==data,"stored certificate mismatch")
        print("OK: certified fields equal the independent recomputation")
    else:
        print(json.dumps(data,indent=2,ensure_ascii=False))

if __name__=="__main__":
    main()
