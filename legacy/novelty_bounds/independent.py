"""Independent coefficient calculation (Lagrange inversion), endpoint and tamper tests."""
from fractions import Fraction as Q
from math import comb,isqrt
from pathlib import Path
import copy,json
def req(expr,reason):
    if not expr:raise ValueError(reason)
def upper(r,energy,cb):
    t=(Q(16 if cb else 32,3))*r
    u=Q(45,128) if cb else Q(5,16)
    s=Q(27,64) if cb else Q(3,8)
    b=Q(1,32); d=1-2*energy/9
    z=t+(u-1)*t*t
    # A different rational upper bound for the smaller root k.
    M=10**26; rad=(1-4*z)*M*M
    k=(M-isqrt(rad.numerator//rad.denominator))/(2*Q(M))
    req(k*(1-k)>=z and k<min(Q(1,2),d),"root check")
    W=k/4+3*(k-(1-s)*t)*(k-(1-b)*t)/(d-k)
    # k(w)=Catalan(w-(1-u)w²). Expand via the binomial theorem.
    deg=45; K=[Q(0)]
    for j in range(1,deg+1):
        K.append(sum(Q(comb(2*i-2,i-1),i)*comb(i,j-i)*(u-1)**(j-i)
                     for i in range((j+1)//2,j+1)))
        req(K[j]>=0,"nonnegative vacuum coefficient")
    # Compute (d-k)^(-1) directly then multiply two distinct return, emission series.
    inv=[1/d]
    for j in range(1,deg+1):
        inv.append(sum(K[i]*inv[j-i] for i in range(1,j+1))/d)
    A=K.copy();A[1]=b;D=K.copy();D[1]=s
    AD=[sum(A[i]*D[j-i] for i in range(j+1)) for j in range(deg+1)]
    removed=Q(0)
    for j in [2,*range(1,deg+1,2)]:
        w=K[j]/4+3*sum(AD[i]*inv[j-i] for i in range(j+1))
        req(w>=0,"negative bound")
        removed+=w*t**j
    return (W-removed)/r**4
def verify(z):
    cb=z['mode']=='checkerboard'
    req(cb or z['mode']=='signed','orientation')
    r=Q(1,z['den']);a=Q(71,420)
    dn,up=z['lower_C'],z['upper_C']
    cap=Q(z['energy_cap']);floor=3-a*r*r-dn*r**4
    req(dn>upper(r,Q(3),cb),'inadequate lower C')
    req(floor==Q(z['lower_true']) and floor-16*r**4==Q(z['Ky_Fan_lower']),'lower')
    E=3-a*r*r+up*r**4
    req(max(3,E)<=cap and E==Q(z['upper']),'upper')
    x,y=Q(9,2)-cap,Q(13,2)-cap
    deriv=4/(8-cap)**2+Q(9,2)*(1/(x*y)+cap*(1/(x*x*y)+1/(x*y*y)))
    req(upper(r,cap,cb)+deriv*(a+up*r*r)/9<up,'inadequate upper C')
    req(Q(z['width'])==E-floor+16*r**4,'width')
    req(Q(z['upper_ceiling'])>=E and Q(z['lower'])<=floor-16*r**4,'rounded outward')
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('new_rows.json').read_text())
    for row in data:verify(row)
    for key,bad in [('lower_C',1),('mode','invalid'),('upper_C',1),('lower_true','3'),('width','0')]:
        row=copy.deepcopy(data[0]);row[key]=bad
        try:verify(row)
        except ValueError:continue
        raise RuntimeError('accepted tamper '+key)
    print('independent Lagrange-inversion rational verification:',len(data),'rows and five tamper rejections')
