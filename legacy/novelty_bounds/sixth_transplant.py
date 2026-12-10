"""Odd/even extensive-volume Ky Fan certificate from global Hermitian Schur clearance."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json,sys
def need(test,msg):
    if not test:raise ArithmeticError(msg)
def calc(row):
    r=F(row["r_endpoint"])
    delta=F(row["uniform_endpoint_clearance_over_r6"])*r**6
    need(0<r<=F(1,2500) and delta>0,'positive native scalar clearance')
    # Both tails are measured in ordinary shell l1; source scale retained by
    # either coordinate realization using the unmodified positive-axis bound.
    rp=F(1,60); t=32*rp/3
    M=10**30; h=(1-4*t)*M**2;k=F(M-isqrt(h.numerator//h.denominator),2*M)
    d=1-F(301,100)/F(9,2)
    need(k*(1-k)>=t and k<d,'old source is admissible')
    major=3*k+3*k*k/(d-k)
    n=6
    while 4*major*(r/rp)**(n+1)>=delta:
        n+=1
    e=4*major*(r/rp)**(n+1)
    need(e<delta,'both source tails and Euclidean three-row cost')
    return dict(r_endpoint=str(r),n=n,all_L0=4*n+13,min_log_reference_order=n,
                total_matrix_error=str(e),native_margin=str(delta),error_fraction=float(e/delta),
                eta="r^6/64",uses_global_Gamma_coercivity=True,alpha_norm_conversion="sqrt(3)<2")
if __name__=="__main__":
    inputpath=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'next_su2'/'data'/'sixth.json'
    print(json.dumps([calc(z) for z in json.loads(inputpath.read_text())],indent=2))
