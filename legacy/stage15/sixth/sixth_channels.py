"""Complete one-plaquette and all-even two-edge-sharing-plaquette subgraphs.
Finite scalar-channel Rayleigh–Schrödinger recurrence; tree-gauge Casimir.
"""
import sys
from fractions import Fraction as F
from pathlib import Path
import json
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE/'novelty_fourth'))
from cluster import Cluster,plus,reduce,mult,inner
def check(ok,msg):
    if not ok:raise ValueError(msg)
def scalar_series(c,b,e,order):
    # For an isolated dimer its face-exchange symmetry leaves just one excited
    # face combination in the trivial representation of the reflection group.
    # We use it as an unnormalised vector to keep all entries rational.
    den=inner(b,b); v=[b]; en=[F(e)]
    for l in range(1,order+1):
        rhs=reduce(mult(c.W,v[-1]))
        en.append(inner(b,rhs)/den)
        if l==order:break
        for i in range(1,l+1):plus(rhs,v[l-i],-en[i])
        # The test is the energy derivative at the next order. Work here
        # needs no spanning-tree gauge projection bounds outside this cluster.
        v.append(c.resolve(rhs,e))
    check(all(q==0 for q in en[1::2]),'odd cluster energy')
    return en

def local(ps,order):
    c=Cluster(ps)
    one={():F(1)}
    scalar={}
    for f in c.face:plus(scalar,f,2)
    vac=scalar_series(c,one,0,order)
    excited=scalar_series(c,scalar,3,order)
    return {k:{'vac':vac[k],'symmetric_excited':excited[k],
               'scalar_sum':len(ps)*(excited[k]-vac[k])} for k in (2,4,6)}
def one_face_standalone():
    # χ_nχ_1=χ_(n+1)+χ_(n−1). c_n=n(n+2) includes four links.
    records=[]
    for b in (0,1):
        n=9
        v=[tuple(F(int(i==b)) for i in range(n))]
        en=[F(b*(b+2))]
        for j in range(1,7):
            a=[((v[-1][i-1] if i else 0)+(v[-1][i+1] if i+1<n else 0))/F(2) for i in range(n)]
            en.append(a[b]);w=[F(0)]*n
            for i in range(n):
                if i!=b:w[i]=(a[i]-sum(en[l]*v[j-l][i] for l in range(1,j+1)))/(en[0]-i*(i+2))
            v.append(tuple(w))
        records.append(en)
    return {j:records[1][j]-records[0][j] for j in (2,4,6)}
def main():
    face=((0,0,0),0,1)
    records=[]
    for i,ps in enumerate([[face],[face,((1,0,0),0,1)],[face,((0,0,0),0,2)]]):
        a=local(ps,6)
        if i==0:
            check(all(a[j]['scalar_sum']==val for j,val in one_face_standalone().items()),'single-face Clebsh-Gordan')
        elif i==2:check(a==records[1],'isomorphism fold and plane')
        records.append(a)
    # Rooted single contribution + 12/2 unlabelled incident face pairs
    pieces={n:records[0][n]['scalar_sum']+6*(records[1][n]['scalar_sum']-2*records[0][n]['scalar_sum']) for n in (2,4,6)}
    check(pieces[2]==-F(71,420),'recovers full quadratic coefficient')
    print(json.dumps({'absolute_one_face':records[0],'absolute_dimer':records[1],
                      'one_plus_dimer_contribution':pieces,'full_sixth_coefficient':None},default=str,indent=2))
if __name__=='__main__':main()
