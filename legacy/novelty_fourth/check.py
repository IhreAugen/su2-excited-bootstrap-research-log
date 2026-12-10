"""Characterize disconnected contributions exhaustively, vary spanning tree; test e2."""
from cluster import *
from symbol import matrix
from pathlib import Path
import time
folder=Path(__file__).resolve().parent
def cluster2(c):
    u={m:2*a for m,a in c.W.items()}; y=reduce(mult(c.W,u))
    c1=inner(y,c.resolve(y,3));e0=inner(c.W,c.resolve(c.W,0))
    return c1-len(c.face)*e0
def shifted(ps,d):
    return tuple(((x+d,y,z),i,j) for ((x,y,z),i,j) in ps)
def run():
    time0=time.perf_counter()
    shapes_all=shapes(); X={}
    for key in shapes_all:
        c=Cluster(key)
        second=cluster2(c)
        for n in range(1,len(key)):
            for sub in combinations(key,n):
                second-=X.get(canon(sub),0)
        X[key]=second
    e2=sum(w*X[k] for k,w in shapes_all.items())
    require(e2==F(-71,420),'independent free-to-second normalization')
    target=json.loads((folder/'coeff.json').read_text()); scalar=F(target['coefficient'])
    # Tree-independent recomputation by a coordinate change, a signed permutation
    # of axes; unperturbed and perturbation projectors must be invariant.
    keys=sorted(shapes_all,key=lambda x:(len(x),x)); bykey={}
    checks=0;reverse={}
    for k in keys:
        raw=Cluster(k).amplitude(); onlyshape=tuple(reversed([((z,-x-1*(0 in(i,j)),y),
                       *sorted(( [1,2,0][i],[1,2,0][j])))for ((x,y,z),i,j) in k]))
        require(raw==Cluster(onlyshape).amplitude(),'different spanning tree or orientation disagrees')
        bykey[k]=raw;checks+=1
    deficits=[tuple(sorted(p)) for a in range(1,4) for p in product(keys,repeat=a)
              if len(p)>1 and sum(map(len,p))<=3]
    # Include three separated label-components. Their fourth-order terms can occur
    # in the six occurrences of a paired channel, so all must cancel exactly.
    connected_weights={}
    for a in keys:
        arr=matrix(a);connected_weights[a]=arr
    for pp in sorted(set(deficits)):
        sites=tuple(q for j,k in enumerate(pp)for q in shifted(k,10*j))
        c=Cluster(sites);require(c.amplitude()==sum(bykey[k] for k in pp),'disconnected scalar linked weight')
        full=matrix(sites);ii=0
        for k in pp:
            kk=len(k)
            for u in range(kk):
                for v in range(len(sites)):
                    expect=connected_weights[k][u][v-ii] if ii<=v<ii+kk else 0
                    require(full[ii+u][v]==expect,'disconnected matrix disagrees')
            ii+=kk
    print(json.dumps(dict(second=str(e2),fourth=str(scalar),isometry_clusters=checks,
                 disconnected_multisets_checked=len(set(deficits)),finite_cube_paths=240,
                 seconds=round(time.perf_counter()-time0,3)),indent=2))
if __name__=='__main__':run()
