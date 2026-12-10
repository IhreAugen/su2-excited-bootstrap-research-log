from fractions import Fraction as F
from itertools import product
import quaternion as q
from schur_compile import fast_second, generic_column, low_coeffs, reference, grow, ORIGIN, ORIENTATIONS
def need(ok,msg):
    if not ok:raise ValueError(msg)
p=(ORIGIN,0,1);x=q.plaquette(p)
need(len(x)==64 and q.haar(x)==0,"fundamental trace")
need(q.electric(x)==q.scale(x,3),"electric energy")
need(low_coeffs(q.scale(x,2))=={p:1},"Haar-normalized character")
need(low_coeffs(q.translate(x,(1,2,3)))=={((1,2,3),0,1):F(1,2)},"translated character")
need(q.inverse_h(x)==reference((p,)),"one-face inverse")
# Single-link nontrivial spectral interpolation on mixture of j=0,1.
site=(0,0,0,0);w=q.coordinate(site,0);square=q.times(w,w)
j1=q.add(square,q.scale(q.ONE,-F(1,4)))
need(q.inverse_h(square)==q.scale(j1,F(1,2)),"Casimir interpolation")
z=q.Gaussian(3,F(1,2))
# Character U4 on one test link is a pure energy-6 vector. The physical-Q
# interpolation zeroes every energy below 9/2, which includes 0 and 2 in the test mixture.
j2=q.add(q.scale(q.times(square,square),16),q.scale(square,-12),q.ONE)
result=q.inverse_Q(q.add(j2,square),z)
need(q.add(q.electric(result),q.scale(result,-z))==j2,"complex z resolvent")
need(q.inverse_Q(x,F(11,4))=={},"spurious unphysical interpolation nodes excluded")
neighbours=grow({e for e,_ in q.edges(p)},1)
need(len(neighbours)==13,"folded+cospatial local graph")
cols=fast_second(F(3));c=cols[0][2]
need(len(c)==13 and c[p]==F(-11,420) and min(c.values())==F(-11,420)
     and sum(c.values())==-F(71,420),"full quadratic shell")
for ori in ORIENTATIONS:
 need(generic_column(1,F(3),ori)[1]=={},"odd center")
print("PASS: exact Haar, shifted plaquette, link harmonic inverse, complex resolvent, adjacent supports, full known quadratic, generic odd case")
