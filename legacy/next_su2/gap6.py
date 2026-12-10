"""Validated nonlinear scalar Schur bracket, all arithmetic rational.
Input prerequisite: the independently reconstructed fourth coefficient and the
proved identification of the global bottom at Gamma (r<=1/2500).
"""
from fractions import Fraction as F
from math import isqrt
import json, argparse
from pathlib import Path
HERE=Path(__file__).resolve().parent
B=F(1,32); U=F(45,128); D=F(27,64)
E2=-F(71,420); E4=-F(12097402853,63567504000)
def need(ok,msg):
    if not ok:raise ArithmeticError(msg)
def coeffs(d,n,b=B,u=U,s=D,g=F(1,4)):
    ks=[F(0),F(1),u]
    inv=[1/d]
    out=[F(0)]
    for j in range(1,n+1):
        if j>=3:ks.append(sum(ks[h]*ks[j-h] for h in range(1,j)))
        inv.append(sum(ks[h]*inv[j-h] for h in range(1,j+1))/d)
        two=sum((ks[h]-(1-b)*(h==1))*(ks[k]-(1-s)*(k==1))*inv[j-h-k]
                for h in range(1,j) for k in range(1,j+1-h))
        out.append(g*ks[j]+3*two)
    return out
def majorant_value(r,d,digits=90):
    t=16*r/3; arg=t-(1-U)*t*t
    grid=10**digits; disc=(1-4*arg)*grid**2
    root=(grid-isqrt(disc.numerator//disc.denominator))/(2*F(grid))
    need(t<=root<d and root<F(1,2) and root*(1-root)>=arg,'resolvent')
    return root/4+3*(root-(1-B)*t)*(root-(1-D)*t)/(d-root)
def s2(z):
    return (F(1,4)+4/(8-z)-24*3*z/(16*(F(9,2)-z)*(F(13,2)-z)))/9
def s2prime(z):
    x=F(9,2)-z;y=F(13,2)-z
    return (4/(8-z)**2-F(9,2)*(1/(x*y)+z/(x*x*y)+z/(x*y*y)))/9
def norm_four(cap):
    return coeffs(1-2*cap/9,4)[4]*F(16,3)**4
def six_constant(rstar,cap):
    d=1-2*cap/9;t=16*rstar/3;co=coeffs(d,45)
    tail=majorant_value(rstar,d)-sum(c*t**j for j,c in enumerate(co) if j%2 or j in (2,4))
    need(tail>0,'rounding or tail failure')
    return tail/rstar**6
def rceil(x):
    return -((-x.numerator)//x.denominator)
def global_constants(rstar):
    # On [2.999,3.001] the disk of radius 1/4 lies to the left of this cap.
    hi=F(3001,1000); radius=F(1,4)
    c4prime=norm_four(hi+radius)/radius
    c6=six_constant(rstar,hi)
    return c4prime,c6
def rel6(r,z,c4prime,c6):
    c4_0=E4-s2prime(F(3))*E2
    return (3-z)+r*r*s2(z)+r**4*c4_0, r**4*c4prime*abs(z-3)+r**6*c6
def native_rows(r,rstar=None):
    if rstar is None:rstar=r
    need(0<r<=rstar<=F(1,2500),'Gamma validated range')
    need(s2(F(3))==E2,'second-order coefficient')
    D4,V6=global_constants(rstar)
    # Uniform, not just an endpoint check: |z -3| <= (|e2|+|e4|r*²+C6 r*⁴)r².
    # Taylor remainder for s2 on |z-3|<=.001 bounded by 100*(z-3)^2:
    # circle radius .25, sup |s2|<2 (explicit rational estimate), Cauchy.
    kap=F(3001,1000)+F(1,4)
    m2=(F(1,4)+4/(8-kap)+F(9,2)*kap/((F(9,2)-kap)*(F(13,2)-kap)))/9
    need(m2<2 and 2/F(1,4)**2<=100,'s2 Taylor')
    # Forward two rational barriers for S(z)=0. They remain valid over (0,rstar].
    C=rceil(V6+D4*abs(E2)+5)
    while True:
        J=abs(E2)+abs(E4)*rstar**2+C*rstar**4
        bound=V6+D4*J+abs(s2prime(F(3)))*(abs(E4)+C*rstar*rstar)+100*J*J
        if bound<C and J*rstar**2<F(1,1000):break
        C+=rceil(max(F(1),bound-C))+1
        need(C<10**9,'barriers fail')
    center=3+E2*r*r+E4*r**4
    lo=center-C*r**6;hi=center+C*r**6
    x,err=rel6(r,lo,D4,V6);y,err2=rel6(r,hi,D4,V6)
    need(x>err and -y>err2,"endpoint signs")
    # Strict positive clearance in units r^6. Use 1/16 of a known margin
    # when exporting to both periodic orientations at arbitrary large L.
    uniform_margin=C-bound
    eta=r**6/64
    budget=lo-16*eta
    return dict(r=r,r_endpoint=rstar,E2=E2,E4=E4,S4_at_3=E4-s2prime(F(3))*E2,
                c6=C,remainder_bound=C*r**6,uniform_endpoint_clearance_over_r6=uniform_margin,
                s4_derivative_ceiling=rceil(D4),tail6_ceiling=rceil(V6),
                true_lower=lo,upper=hi,analytic_width=hi-lo,kyfan_floor=budget,
                kyfan_width=hi-budget,eta=eta,
                strict_below_quadratic=hi<3+E2*r*r,
                # exact relative mass defect (m−3−e2r²)/r⁴
                quartic_ratio_lower=E4-C*r*r,quartic_ratio_upper=E4+C*r*r)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--denom',type=int,nargs='+',default=[10000,5000,2500])
    a=p.parse_args()
    print(json.dumps([native_rows(F(1,n)) for n in a.denom],default=str,indent=2))
