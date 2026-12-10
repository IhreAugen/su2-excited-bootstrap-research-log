"""Rational all-period lower certificate and selected-physical-GNS enclosure at r=3/100.
All mathematical predicates raise explicit errors under optimized Python.
The finite plan is a symbolic witness, not a dense SDP run.
"""
from fractions import Fraction as Q
from math import ceil,isqrt
from functools import lru_cache
import json

def require(p,s):
    if not p:
        raise ValueError(s)

def norm_at(t,u,s,k,d):
    require(t<=k<min(Q(1,2),d) and k*(1-k)>=t-(1-u)*t*t,'Catalan and high-energy resolvent')
    return k/4+3*(k-Q(31,32)*t)*(k-(1-s)*t)/(d-k)

def even_quartic(r,cap):
    t=16*r/3
    x=t-Q(83,128)*t*t
    q=10**70
    disc=(1-4*x)*q*q
    k=(q-isqrt(disc.numerator//disc.denominator))/(2*Q(q))
    d=1-2*cap/9
    W=norm_at(t,Q(45,128),Q(27,64),k,d)
    a=[Q(0),t,Q(45,128)*t*t]
    ret=[Q(0)]
    for j in range(1,46):
        if j>=3: a.append(sum(a[h]*a[j-h] for h in range(1,j)))
        # (d-k) ret = (k-31t/32)(k-37t/64)
        ret.append((sum((a[h]-(Q(31,32)*t if h==1 else 0))*(a[j-h]-(Q(37,64)*t if j-h==1 else 0)) for h in range(1,j))+
                    sum(a[h]*ret[j-h] for h in range(1,j)))/d)
        if j==2 or j%2:W-=a[j]/4+3*ret[j]
    return W/r**4

def basic(r,eta,L):
    require(0<r<=Q(3,100) and 0<eta<=Q(1,64) and L>=6,'input range')
    rs=Q(601,20000); t=32*rs/3; star=Q(49,100)
    require(star*(1-star)>=t-Q(11,16)*t*t and r<rs and star<Q(1,2),'reference source')
    t0=Q(32,3)*Q(3,100); b=Q(12,25)
    require(b*(1-b)==t0-Q(11,16)*t0*t0 and t0<=b<Q(1,2),'physical barrier')
    edges=3*L**3
    tau=3*(1-b)
    residual=Q(3,2)*star**2
    ratio=r/rs
    # Find m by doubling then binary search in order, comparing exact rationals.
    m0=3
    while edges*residual*ratio**(m0+1)>eta:m0*=2
    a,c=3,m0
    while a<c:
        m=(a+c)//2
        if edges*residual*ratio**(m+1)<=eta:c=m
        else:a=m+1
    m=a
    S=ceil(edges*Q(3,2)*star)
    J=6*S+16
    while Q(2)**(2*S-J)>eta or Q(2)**(2+2*S-2*J)>eta:J+=1
    j=0;v=w=Q(1)
    while True:
        j+=1;c=Q(j*(j+2),4)
        v*=4*r/c
        if c>4:w=min(1,4*r*w/(c-4))
        if max(edges*v*v,edges*w*w)>=1:continue
        ep0=2*r*edges*v/(1-edges*v*v)
        ep1=(8*edges*w*w+2*r*edges*w)/(1-edges*w*w)
        if max(ep0,ep1)<=eta:break
    return dict(r=r,L=L,source=rs,Kstar=star,ratio=ratio,tau=tau,eta=eta,m=m,J=J,
                N_tail=j-1,N=max(m*J,j-1),eps0=ep0,eps1=ep1,
                B_all_periods=min(tau-(10+2*tau)*eta,4-8*eta),
                full_matrix_alternative_floor=tau-3*eta,U_expanded=False)
def main():
    r=Q(3,100); eta=Q(1,1000000)
    d=1-Q(2,9)*Q(13,4); cb=norm_at(16*r/3,Q(45,128),Q(27,64),Q(7,40),d)
    M=norm_at(Q(16,3*32),Q(45,128),Q(27,64),Q(23,125),d)
    require(cb<Q(1,10) and M<Q(1,8),'even band cap')
    a=Q(71,420);Cminus=13553;Cplus=14232;cap=Q(303,100)
    lo=3-a*r*r-Cminus*r**4;hi=3-a*r*r+Cplus*r**4
    x,y=Q(9,2)-cap,Q(13,2)-cap
    slope=4/(8-cap)**2+Q(9,2)*(1/(x*y)+cap/(x*x*y)+cap/(x*y*y))
    require(even_quartic(r,Q(3))<Cminus and hi<=cap and
            even_quartic(r,cap)+slope/9*(a+Cplus*r*r)<Cplus,'even fourth-order signs')
    row=basic(r,eta,6)
    print(json.dumps(dict(original_compiler=row,even_cap=cb,even_source_amplitude=M,
           even_source=Q(1,32),even_high_tail_ratio=32*r,even_L_and_selected_GNS_lower=lo,
           even_L_and_selected_GNS_upper=hi,bare_enclosure_precision_note='same tight bounds only transferred from even L',
           even_Ky_Fan_with_eta_r4=lo-16*r**4),default=str,indent=2))
if __name__=="__main__":main()
