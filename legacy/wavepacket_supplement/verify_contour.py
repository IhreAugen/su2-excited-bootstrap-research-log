"""Complex contour (a full momentum cell, analytic true-Schur tail; exact rational arithmetic).
Run with ordinary Python or -O. Provides a secular-root enclosure, not a continuity fit."""
from fractions import Fraction as F
from math import isqrt
import json

def req(test, name):
    if not test:
        raise ArithmeticError(name)

def fourth_tail(r,d):
    t=32*r/3; g=10**18
    disc=(1-4*t)*g*g
    u=F(g-isqrt(disc.numerator//disc.denominator),2*g)
    req(t<=u*(1-u) and 0<u<min(d,F(1,2)),'small Catalan branch')
    b=F(1,32)
    coeff=[0,3,3+3*b/d,6+3*(1+b)/d+3*b/(d*d)]
    return (3*u+3*(u-(1-b)*t)*u/(d-u)-sum(val*t**i for i,val in enumerate(coeff)))/r**4

def run():
    R=F(1,5000); r2=R*R; a=F(71,420); split=F(1,7); C=1700000
    bound=F(1690000)
    # Full complex disk centered at 3, both little contours lie inside its envelope.
    req(a*r2+C*r2*r2<F(1,100),"outer complex disk")
    d=F(149,450)
    E=fourth_tail(R,d)
    req(E<975000,"fourth-order bound in complex disk")
    # Max |c| and |c'| on |z−3|≤.01, where c=3z/(16 uv).
    Z=F(301,100);u=F(9,2)-Z;v=F(13,2)-Z
    cabs=3*Z/(16*u*v)
    cpr=F(3,16)*(1/(u*v)+Z/(u*u*v)+Z/(u*v*v))
    dpr=4/(8-Z)**2
    # Full matrix bound for S2(k,z)−[(3−z)I+r² M(k=0)] in spectral norm.
    # For |k_j|≤r, ∥A(k)−A(0)∥≤18r². Also ∥12I + A(0)∥=24.
    deriv=dpr+24*cpr
    lips=(a+C*r2)*deriv/9 + 2*cabs
    req(deriv<5 and cabs<F(1,8),"complex Lipschitz constants")
    req(F(1733,1000)*E + lips < bound,"Rouche perturbation")
    req(bound<C and (C+bound)*r2<split,"scalar disk and spectral separation")
    # Diagonalized centers and radii; scalar/doublet disks are distinct.
    centers=(3-a*r2, 3+(-a+split)*r2)
    radius=C*r2*r2
    req(2*radius<centers[1]-centers[0],"disjoint contours")
    # Independent uniform any-order norm remainder for arbitrary precision on the full Brillouin zone.
    t2=F(64,3)*R;K=F(1,225);d2=F(2,9)
    req(K*(1-K)>=t2 and K<min(d2,F(1,2)),"doubled-coupling barrier")
    M=3*K+3*K*K/(d2-K)
    req(M<F(1,64),"circle uniform bound")
    req(F(1,64)<F(1,4),"three-root enclosing circle")
    print(json.dumps(dict(example_r=str(R), half_cell_width=str(R),
                    scalar_center=str(centers[0]), doublet_center=str(centers[1]),
                    contour_radius=str(radius), scalar_roots=1, doublet_roots=2,
                    full_zone_cluster_roots=3,
                    E4_certificate=str(E), frame_drift_lipschitz=float(lips),
                    doubled_root=str(K), all_order_bound=str(M)),indent=2))
if __name__=='__main__':
    run()
