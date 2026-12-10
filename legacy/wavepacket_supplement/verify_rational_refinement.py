"""Optional independent sharpening. Reads recorded original cubic rational bounds.
No production verifier imports, third-party libraries, or removable assertions."""
from fractions import Fraction as F
from pathlib import Path
import sys,json

def req(test,why):
    if not test: raise ArithmeticError(why)

def run(filename):
    doc=json.loads(Path(filename).read_text())
    row=next(z for z in doc['intervals'] if F(z['r'])==F(1,5000))
    r=F(1,5000); t=32*r/3; d=F(149,450)
    e=F(row['coefficient_bound']); k=F(row['k_upper'])
    req(0<k and k<d and k*(1-k)>=t and e<972583,"stored high-precision anchors")
    b=F(1,32)
    cubic=3*t+(3+3*b/d)*t**2+(6+3*(1+b)/d+3*b/d**2)*t**3
    req((3*k+3*(k-(1-b)*t)*k/(d-k)-cubic)/r**4==e,"rebuild archived bound")
    C=1686000; Z=F(301,100);a=F(71,420)
    u,v=F(9,2)-Z,F(13,2)-Z
    max_c=3*Z/(16*u*v)
    cp=F(3,16)*(1/(u*v)+Z/(u*u*v)+Z/(u*v*v))
    schur_deriv=4/(8-Z)**2+24*cp
    H=F(1733,1000)*e+(a+C*r*r)*schur_deriv/9+2*max_c
    req(H<C and (H+C)*r*r<F(1,7),"Rouche frame")
    Dp=3*(1-26*k)
    dpg=F(1683,1000)
    U=48*k/(d-k)
    req(dpg*dpg<=Dp,"Haar local form")
    overlap=dpg*(dpg-U)/(F(1733,1000)*(4+U))
    w=overlap**2/(3*F(22,7)**3)
    req(w>F(1,1010),"mass constant")
    print('optional center C =',C,'; quartic perturbation ceiling',float(H))
    print('character mass /r^3 >= 1/1010; W=trace/2 >=1/4040; checked ratio',float(w))

if __name__=='__main__':
    f=sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('prior_cubic_endpoint.json')
    run(f)
