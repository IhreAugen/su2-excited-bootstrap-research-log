"""Complete one-plaquette and all-even two-edge-sharing-plaquette subgraphs.
Exact Hermitian Kato contour formula; angular-momentum gauge Casimir independent.
"""
import sys
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import json
BASE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(BASE/'novelty_fourth'))
from cluster import Cluster,plus,reduce,mult,inner
def check(ok,msg):
    if not ok:raise ValueError(msg)
def zero(n):return tuple(tuple(F(0) for _ in range(n)) for _ in range(n))
def eye(n):return tuple(tuple(F(int(i==j)) for j in range(n)) for i in range(n))
def tr(a):return tuple(zip(*a))
def prodmat(a,b):
    return tuple(tuple(sum(v*w for v,w in zip(row,col)) for col in tr(b)) for row in a)
def sumat(a,b,c=1):return tuple(tuple(v+c*w for v,w in zip(x,y)) for x,y in zip(a,b))
def herm(a):return a==tr(a)

def connected_band(c,ring,e,order=6):
    n=len(ring)
    @lru_cache(None)
    def tables(vsig):
        v=dict(vsig)
        dot=[inner(b,v) for b in ring]
        w={}
        for d,b in zip(dot,ring):plus(w,b,d)
        return w,c.resolve(v,e)
    def key(v):return tuple(sorted(v.items()))
    # H(r)=h+rW, all even coefficients independent of that sign.
    # (e+δ-h)^−1 P=δ^−1 P; on Q the Taylor coefficients are (−1)^j R_e^(j+1).
    def resolvent(vec):
        dest=defaultdict(dict)
        for deg,w in vec.items():
            p,a=tables(key(w));plus(dest[deg-1],p)
            for j in range(order+1-deg):
                if not a:break
                plus(dest[deg+j],a,(-1)**j)
                _,a=tables(key(a))
        return {k:v for k,v in dest.items() if v}
    xs=[zero(n) for _ in range(order+1)];ys=list(xs);xs[0]=eye(n)
    for b,w0 in enumerate(ring):
        # w0 is an exact shell state. First resolvent w0/δ; after n insertions,
        # strip δ^−1 from the last P⟨external| on the left and take its residues.
        z={-1:w0}
        for l in range(1,order+1):
            z={k:reduce(mult(c.W,v)) for k,v in z.items()}
            for seq,k in ((xs,0),(ys,-1)):
                mat=[list(row) for row in seq[l]]
                for a,x in enumerate(ring):mat[a][b]=inner(x,z.get(k,{}))
                seq[l]=tuple(tuple(row) for row in mat)
            if l==order:break
            # For future residues, no branch can reduce δ-exponent by more than
            # one per remaining internal resolvent.
            z={k:v for k,v in resolvent(z).items() if k<=order-l and v}
    check(all(herm(a) for a in xs+ys),'Hermitian finite resolvent')
    xx=[zero(n),*xs[1:]];powers=[eye(n)]+[zero(n)]*order
    inv=powers[:];fac=F(1)
    def conv(a,b):
        ss=[]
        for i in range(order+1):
            mat=zero(n)
            for j in range(i+1):mat=sumat(mat,prodmat(a[j],b[i-j]))
            ss.append(mat)
        return ss
    for l in range(1,order+1):
        powers=conv(powers,xx);fac*=F(-2*l+1,2*l)
        inv=[sumat(a,b,fac) for a,b in zip(inv,powers)]
    full=conv(conv(inv,ys),inv)
    check(all(herm(a) for a in full),'Hermitian Kato final')
    check(all(x==zero(n) for x in full[1::2]),'odd scalar graph')
    return full
def local(ps,order):
    c=Cluster(ps);one=[{():F(1)}];ring=[{k:2*v for k,v in b.items()} for b in c.face]
    ground=connected_band(c,one,0,order)
    shell=connected_band(c,ring,3,order)
    out={}
    for n in (2,4,6):
        en=ground[n][0][0]
        shift=sumat(shell[n],eye(len(ps)),-en)
        out[n]={'vac':en,'shell':shell[n],'vacuum_relative_matrix':shift,
                'scalar_sum':sum(map(sum,shift))}
    return out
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
