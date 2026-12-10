"""Full analytic propagation/complex-source budget for the extended branch."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json,sys
from wide48 import source,transplant48,need
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'flow_supplement'))
from flow_constants import ceil_log2_positive as bit,ceilq

def compute(r,eps):
    need(0<r<=Q(1,48) and 0<eps<=1,'domain')
    # e < 11/4 by summing series or 1+1+1/2 + sum_{j>=3} (1/6)*4^{3-j}.
    eupper=Q(5,2)+Q(1,6)*Q(4,3)
    need(eupper<Q(11,4) and 32*eupper*r<2,'interaction picture propagation')
    a=Q(1,640); M=Q(6,5)**40/a
    D=2*M*(factorial(38)*8**38+(1+16/a)**38+1)
    J=2**40*D*375**2*3**10
    f=2*r*J+Q(1,4)*16*r*3**10
    Hlog=1+max(20,bit(64*5**10*f)+ceilq(4*f))
    errlog=bit(384*f)+ceilq(4*f);den=bit(1/eps)
    Slog=max(0,ceilq(Q(Hlog+den+10,7)))
    Rlog=max(2,1+ceilq(Q(errlog+3*(Slog+2)+den+5,10)))
    Llog=max(6+max(Rlog,Slog),Hlog+den+16)
    need(7*Slog>=Hlog+den+10 and 10*(Rlog-1)>=errlog+3*(Slog+2)+den+5,
         'two open-to-torus errors')
    need(Llog>=Hlog+den+16 and Llog>=6+max(Rlog,Slog),'momentum and local shape')
    return Llog
if __name__=='__main__':
    n,L,margin,err=transplant48()
    tol=Q(1,10**12);r=Q(1,48);m=0
    while Q(4,5)*(47*r)**(m+1)>tol:m+=1
    print(json.dumps(dict(source='1/47',complex_cap='13/4',positive_axis_amplitude=str(source()),
                          entire_band_shell='(2.8,3.125)',L0_for_fourth_enclosure=L,
                          order_for_fourth_enclosure=n,strict_margin=str(margin),discarded=str(err),
                          QAC_target=str(tol),QAC_sufficient_L_binary_exponent=compute(r,tol),
                          to_force_operator_tail_1e_12=m,actual_high_order_coefficients_computed=False),indent=2))
