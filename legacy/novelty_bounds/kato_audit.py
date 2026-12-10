"""Independent finite checks for fourth-order connected support and cube multiplicity."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from collections import defaultdict
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'novelty_fourth'))
from symbol import matrix
from geometry import face
def require(t,m):
    if not t:raise ArithmeticError(m)
def touch(p):
    # Generate each possible face touching each edge, without using cluster adjacency.
    for v,i in face(p):
        for j in range(3):
            if i==j:continue
            for shift in (0,-1):
                w=tuple(x+shift*(a==j) for a,x in enumerate(v))
                yield (w,*sorted((i,j)))
def closed_six():
    p=((0,0,0),0,1); res=set();seen=set()
    def grow(cluster,boundary):
        tag=frozenset(cluster)
        if tag in seen:return
        seen.add(tag)
        if not boundary:
            res.add(tag);return
        if len(cluster)==6 or len(boundary)>4*(6-len(cluster)):return
        v,i=min(boundary)
        for j in range(3):
            if i==j:continue
            for shift in (0,-1):
                w=tuple(x+shift*(a==j) for a,x in enumerate(v));q=(w,*sorted((i,j)))
                if q not in cluster:grow(cluster|{q},boundary^face(q))
    grow({p},face(p))
    require(len(res)==2 and all(len(c)==6 for c in res),'closed shell enumeration')
    weights=defaultdict(Q);nd=0
    for cube in res:
        for seq in permutations(cube-{p}):
            pref=set(face(p));den=1
            for q in seq[:3]:
                pref^=face(q);den*=3-Q(3*len(pref),4)
            require(den!=0,'low-shell fold in 6 distinct faces')
            weights[seq[-1]]+=Q(1,256)/den;nd+=1
    return nd,sum(weights.values()),len(seen)

def disjoint():
    a=((0,0,0),0,1);b=((0,0,0),0,2)
    cases=[(a,b,((3,0,0),0,1)),
           (a,b,((-1,-1,0),0,1)),
           (a,((3,0,0),0,1),((0,3,0),1,2))]
    for c in cases:
        m=matrix(c)
        require(not(face(c[-1]) & (face(c[0])|face(c[1]))),'edge overlap')
        for i in range(2):
            for j in range(2):require(m[i][j]==matrix(c[:2])[i][j],'bad disconnected additive reduction')
            require(m[i][2]==m[2][i]==0,'spurious disconnected exchange')
        require(m[2][2]==matrix(c[2:])[0][0],'spurious diagonal term')
    return len(cases)
if __name__=='__main__':
    nn,x,v=closed_six()
    require(x<0 and nn==240,'cube geometry')
    print(json.dumps(dict(cube_orders=nn,coefficient=str(x),enumerated_connected_partial_sets=v,
                          disconnected_or_vertex_touching_tests=disjoint()),indent=2))
