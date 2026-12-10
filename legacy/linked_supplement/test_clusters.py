"""Actual second-order linked reference calculation on one ordinary and one folded pair."""
import time,resource
from fractions import Fraction as F
from schur_compile import *
p=(ORIGIN,0,1);x=q.plaquette(p)
start=time.perf_counter()
ref2=reference((p,p))
s=q.scale(q.add(q.times(x,x),q.scale(q.ONE,-F(1,4))),-F(1,72))
if s!=ref2:raise ValueError("same face")
print("same-face repeated reference: exact match",len(s),"monomials")
for v in [((1,0,0),0,1),(ORIGIN,0,2)]:
 y=q.plaquette(v);xy=q.times(x,y)
 z=q.add(q.scale(xy,13),q.scale(q.electric(xy),-2)) # h xy=13/2 xy - z/2, z=outer loop
 expected=q.add(q.scale(xy,-F(1,117)),q.scale(z,F(4,351)))
 s=reference(tuple(sorted((p,v))))
 if s!=expected:raise ValueError('adjacent cluster '+str(v))
 print(v,"two orientations/ordered splits: exact F2 match",len(s),"monomials")
print("CPU wall seconds",time.perf_counter()-start,"process peak KiB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
