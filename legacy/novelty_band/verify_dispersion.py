"""Exact cubic scalar dispersion checks. No imported project verifier or removable assertions.
Momenta are radians, eigenenergies are in units of kappa.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
import json

def need(val,label):
    if not val: raise ValueError(label)

def shifted_tail(r):
    """Rebuild checkerboard Fourier norm envelope by formal-series division at z cap 3.01."""
    t=16*r/3; d=F(149,450); u=F(45,128);s=F(27,64);b=F(1,32);g=F(1,4)
    x=t-(1-u)*t*t; scale=10**24
    rad=(1-4*x)*scale**2
    k=F(scale-isqrt(rad.numerator//rad.denominator),2*scale)
    need(0<t<=k<d and k*(1-k)>=x,'small root positive barrier')
    maj=g*k+3*(k-(1-b)*t)*(k-(1-s)*t)/(d-k)
    K=[F(0),F(1),u]
    inv=[1/d]
    for j in range(1,46):
        if j>=3:K.append(sum(K[i]*K[j-i] for i in range(1,j)))
        inv.append(sum(K[i]*inv[j-i] for i in range(1,j+1))/d)
    drop=F(0)
    for j in range(1,46):
        val=g*K[j]+3*sum((K[i]-(1-b)*(i==1))*(K[h]-(1-s)*(h==1))*inv[j-i-h]
                          for i in range(1,j) for h in range(1,j-i+1))
        need(val>=0,'coefficient majorant')
        if j%2 or j==2: drop+=val*t**j
    return (maj-drop)/r**4

def neighbors():
    axes=list(combinations(range(3),2))
    def edges(x,o):
        return {(tuple(x[i]+(i==other)*h for i in range(3)),d)
                for d,other in (o,tuple(reversed(o))) for h in (0,1)}
    moments=[0]*3
    for o in axes:
        p=edges((0,0,0),o)
        for v in axes:
            ds=[]
            for x in product(range(-1,2),repeat=3):
                q=edges(x,v)
                if q==p or p.isdisjoint(q):continue
                ds.append(tuple(F(2*x[i]+int(i in v)-int(i in o),2) for i in range(3)))
            need(len(ds)==4 and set(ds)=={tuple(-y for y in w) for w in ds},'center inversion')
            need(all(sum(a*a for a in z)<=1 for z in ds),'consecutive face-center displacement')
            if v==o:
                need(all(sum(x!=0 for x in z)==1 and all(not z[i] for i in set(range(3))-set(o)) for z in ds),'coplanar')
            else:
                need(all(all(abs(z[i])==(F(1,2) if i in set(o)^set(v) else 0) for i in range(3)) for z in ds),'fold')
            for i in range(3):moments[i]+=sum(z[i]*z[i] for z in ds)
    need(moments==[8]*3,'directional curvature sum')
    return moments

def check(den):
    R=F(1,250);r=F(1,den); cap=F(8126);need(shifted_tail(R)<cap,'independent shifted Fourier ceiling')
    need(7**2*(r/R)**2<=4 and F(64,49)*r/R<1,'n>=6 weighted geometric envelope')
    rt3=F(1733,1000); need(rt3**2>3 and F(22,7)**2<10,'sqrt3 and pi')
    hi=F(301,100);lo=F(299,100);aa=F(9,2)-hi;bb=F(13,2)-hi;a=F(71,420)
    c=lambda z: 3*z/(16*(F(9,2)-z)*(F(13,2)-z))
    cabs=c(hi);cp=F(3,16)*(1/(aa*bb)+hi/(aa**2*bb)+hi/(aa*bb**2))
    der=4/(8-hi)**2+24*cp
    need(c(lo)>F(21,200) and c(hi)<F(1,8) and der<6 and c(3)==F(3,28),'scalar derivative')
    Ez=rt3*200*cap*r**4+der*r**2/9
    need(Ez<F(1,10**6),'z slope')
    DK=rt3*4*cap*r*r
    delta=2*rt3*cap*r**2
    kin=F(1,20000)
    local_shape=F(21,200)/9*F(23,24)**2 - DK/2
    far_shape=F(21,200)/9*F(4)/(F(22,7)**2)-delta
    need(F(21,200)*12*F(7,8)**2/9>delta,'doublet compensation')
    need(min(local_shape,far_shape)>(1+Ez)*kin,'global coercivity')
    rcap=F(8300)
    merr=(a+rcap*r**2)*r*r
    need(merr<F(1,1000),'mass neighborhood')
    need(6+cap+1<rcap,'scalar sign radius')
    k0=32*r/3;need(F(1,220)*(1-F(1,220))>=k0,'all physical first band in coarse strip')
    # All first-band roots are within .001 of 3 by normality of the second-order pencil
    # or by applying a Neumann inverse for .001<|z-3|, then homotopy rank 3.
    need((F(1,4)+4/(8-hi)+24*cabs)/9*r**2+rt3*cap*r**4<F(1,1000),'first band bracket')
    h0=F(2,63);herr=DK+F(8,27)*cp*merr
    hlow=(h0-herr)/(1+Ez);hupp=(h0+herr)/(1-Ez)
    floor=F(22,1000) if den==2500 else F(29,1000)
    ceiling=F(41,1000) if den==2500 else F(35,1000)
    need(hlow>floor and hupp<ceiling,'kinetic curvature')
    rad=F(1,32);q=F(1,10); split=F(1,7)
    H=rt3*cap*r*r+6*cabs*3*q*q/9+der*(a+split+rad)*r*r/9
    need(H<rad and 2*rad<split,'two Riesz disks')
    theta=H/(split-rad);need(theta<F(1,22),'scalar polarization')
    pol=F(3,2)*theta
    # Use sharper Dirichlet seed inequalities at the actual maximum r, independent of k.
    s=F(1,220) if den==2500 else F(1,450)
    need(s*(1-s)>=32*r/3,'Dirichlet drift barrier')
    pf=F(8,5) if den==2500 else F(42,25)
    Dmin=3*(1-26*s);need(pf**2<=Dmin,'conditional form floor')
    qgrad=48*s/(F(149,450)-s);lam_sqrt=F(1736,1000)
    need(lam_sqrt**2>=hi,'square-root energy')
    single=pf*(pf-qgrad)/(lam_sqrt*(4+qgrad))
    need(F(17,10)**2<lo,'sqrt lower')
    # The physical fixed cubic source is chi/2; ||wavevector error|| paid using Dirichlet form.
    halfamp=(single-4*(pol+q*q/4)/F(17,10))/2
    floorZ=F(1,3000) if den==2500 else F(1,100)
    need(halfamp>0 and halfamp**2>floorZ,'actual fixed probe pole residue')
    return dict(max_r=str(r),global_dispersion_floor=str(kin),hessian_normalized_lower=str(floor),
                hessian_normalized_upper=str(ceiling),hessian_leading='2/63',
                cube_half_width_rad=str(q),scalar_disk_radius_over_r_squared=str(rad),
                lower_fiber_separation_over_r_squared=str(split-2*rad),probe_residue_lower=str(floorZ),
                bound_polarization_l2=float(theta),computed_probe_amplitude_lower=float(halfamp),
                near_coercivity_r2=float(local_shape),far_coercivity_r2=float(far_shape),
                hessian_enclosure_r2=[float(hlow),float(hupp)])

if __name__=='__main__':
    print(json.dumps(dict(rows=[check(2500),check(5000)],directional_neighbor_squared=list(map(str,neighbors()))),indent=2))
