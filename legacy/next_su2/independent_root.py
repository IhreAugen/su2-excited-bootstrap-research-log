"""Alternate coefficient-majorant verification and an all-period rank-one BTSP recipe."""
from fractions import Fraction as F
from math import comb,isqrt,ceil
from pathlib import Path
import json
from functools import lru_cache
HOME_DIR=Path(__file__).resolve().parent
def require(b,why):
    if not b:raise ValueError(why)
def multiply(a,b,n):
    return [sum(x*b[j-i] for i,x in enumerate(a[:j+1]) if j-i<len(b)) for j in range(n+1)]
@lru_cache(maxsize=12)
def powers(d,n):
    # k = sum_{l>=1} Cat_{l-1}(t-(1-u)t²)^l. No use of k*k recurrence.
    h=F(83,128);b=F(1,32);s=F(27,64)
    K=[F(0)]+[sum(F(comb(2*l-2,l-1),l)*comb(l,j-l)*(-h)**(j-l)
               for l in range((j+1)//2,j+1)) for j in range(1,n+1)]
    A=K.copy();A[1]-=1-b
    D=K.copy();D[1]-=1-s
    prod=multiply(A,D,n)
    # Neumann power of K/d rather than polynomial long division
    inv=[1/d]+[F(0)]*n
    term=inv[:]
    for j in range(n):
        term=[a/d for a in multiply(term,K,n)]
        inv=[a+b for a,b in zip(inv,term)]
    V=[k/4+3*y for k,y in zip(K,multiply(prod,inv,n))]
    require(min(V)>=0,'nonnegative powers')
    return V

def fixed_row(rec):
    r=F(rec['r']);t=r*F(16,3);zcap=F(3001,1000);d=1-2*zcap/9;up=F(45,128)
    grid=10**100; w=(1-4*(t-(1-up)*t*t))*grid**2
    k=(grid-isqrt(w.numerator//w.denominator))/(2*F(grid))
    require(k*(1-k)>=t-(1-up)*t*t and k<d,'square root')
    terms=powers(d,45)
    V=k/4+3*(k-F(31,32)*t)*(k-F(37,64)*t)/(d-k)
    R=V-sum(terms[j]*t**j for j in range(1,46) if j%2 or j in (2,4))
    cc6=F(rec['c6']);require(ceil(R/r**6)==rec['tail6_ceiling'],'sixth tail independent')
    deriv=4*powers(1-2*(zcap+F(1,4))/9,4)[4]*F(16,3)**4
    require(ceil(deriv)==rec['s4_derivative_ceiling'],'quartic derivative')
    e2=-F(71,420); e4=F(-12097402853,63567504000)
    scalar=lambda z:(F(1,4)+4/(8-z)-F(81,8)/(F(9,2)-z)+F(117,8)/(F(13,2)-z))/9
    df=(4/F(25)-F(81,8)/F(3,2)**2+F(117,8)/F(7,2)**2)/9
    q4=e4-e2*df;require(q4==F(rec['S4_at_3']) and scalar(F(3))==e2,'Kato-to-Schur')
    h=3+e2*r*r+e4*r**4
    lo=h-cc6*r**6;hi=h+cc6*r**6
    for z,sg in [(lo,1),(hi,-1)]:
        val=(3-z)+r*r*scalar(z)+r**4*q4
        require(sg*val>R+r**4*deriv*abs(z-3),'sign')
    require(F(rec['true_lower'])==lo and F(rec['upper'])==hi and lo<hi,'endpoints')
    require(F(rec['kyfan_floor'])==lo-16*F(rec['eta']) and F(rec['eta'])==r**6/64,'Ky-Fan')
    return lo,hi

def graph_bound(l):
    # Finite-k approximation errors in the continuous coefficient/finite-torus comparison.
    r=F(l['r']);c=F(l['uniform_endpoint_clearance_over_r6'])
    C=F(1,10)*min(c,F(1,64)) # deliberately leave a strict margin
    # Fixed r'=1/60, cap 3.01, k' < .232, U_d < 3.
    rp=F(1,60);q=32*rp/3;bar=F(29,125);d=1-F(2,9)*F(301,100)
    require(bar*(1-bar)>=q and bar<d and 3*bar+3*bar**2/(d-bar)<3,'axis high bound')
    n=6
    while 6*F(1733,1000)*(r/rp)**(n+1)>=C*r**6:n+=1
    # Derivative lower -dg_s/dz > 1-10^-6. Up to either sign test
    # residual clearance comes from the infinite scalar and the uniform accretivity.
    eta=F(l['eta']);return dict(r=str(r),n=n,L0=4*n+13,
          source=str(rp),tail_op=str(6*F(1733,1000)*(r/rp)**(n+1)),allowed_op=str(C*r**6),
          eta=str(eta),extra_roundoff=0,reference_min_order=n)
def finite_plan(r,L,n0,eta):
    n=3*L**3;rho=128*r/3;p=16*r/(1-rho);m=max(n0,6)
    while n*p*rho**m>eta:m+=1
    a=ceil(n*p);J=6*a+16
    while F(2)**(2*a-J)>eta or F(2)**(2+2*a-2*J)>eta:J+=1
    j=0;vac=low=F(1)
    while True:
        j+=1;s=F(j*(j+2),4)
        vac*=4*r/s
        if s>4:low=min(1,4*r*low/(s-4))
        if max(n*vac*vac,n*low*low)>=1:continue
        eps0=2*r*n*vac/(1-n*vac*vac)
        eps1=(8*n*low*low+2*r*n*low)/(1-n*low*low)
        if max(eps0,eps1)<=eta:break
    return dict(L=L,m=m,J=J,N=max(j-1,m*J),N_tail=j-1,Lambda=4,
                eps0_ceiling=str(eps0),eps1_ceiling=str(eps1),U_expanded=False)
def main():
    doc=json.loads((HOME_DIR/'data/sixth.json').read_text())
    result=[]
    for z in doc:
        lo,hi=fixed_row(z)
        y=graph_bound(z)
        y["first_member"]=finite_plan(F(y['r']),y['L0'],y['n'],F(y['eta']))
        y["lower_Ky_Fan"]=z["kyfan_floor"];y["upper"]=z["upper"];result.append(y)
    for key in ['upper','c6','tail6_ceiling','S4_at_3','kyfan_floor']:
        try:fixed_row(dict(doc[0],**{key:'0'}))
        except ValueError:continue
        raise ArithmeticError(('tamper accepted',key))
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
