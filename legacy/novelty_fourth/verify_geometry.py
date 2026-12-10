"""Exhaustive six-face closed surface classification and cube path overlaps."""
from fractions import Fraction as F
from itertools import combinations,permutations,product
from collections import Counter
from pathlib import Path
from cube import val
from cluster import adj,edges,coords
import json

def verify():
    # Any nontrivial closed subset containing a root has, for each of its four edges,
    # a distinct second face, from three choices apiece. A sixth face if needed
    # must be incident on a remaining odd boundary edge.
    p=((0,0,0),0,1)
    ns=adj(p)
    edge_choices=[[f for f in ns if e in edges(f)] for e in edges(p)]
    candidates=set()
    for picks in product(*edge_choices):
        a=frozenset((p,*picks))
        if len(a)!=5:raise ArithmeticError('four distinct neighbours')
        b=Counter(e for z in a for e in edges(z));odd=[e for e,n in b.items() if n%2]
        if not odd:raise ArithmeticError('unexpected five-face surface')
        if len(odd)==4:
            close=[f for f in set().union(*(adj(z) for z in a))-a if set(edges(f))==set(odd)]
            candidates.update(a|{f} for f in close)
    if len(candidates)!=2:raise ArithmeticError('unexpected number of cubes')
    rootedges=edges(p)
    # Compute double-sided Haar via index loop counting: integrate each link
    # in opposite orientations using ∫U_ab U*_{cd}=δac δbd/2.
    from math import prod
    reports=[]
    for surface in candidates:
        top=sorted(surface)
        fsign={top[0]:1}
        ori=(1,1,-1,-1)
        while len(fsign)<6:
            for f in tuple(fsign):
                for g in set(top)-set(fsign):
                    common=set(edges(f))&set(edges(g))
                    if common:
                        e=next(iter(common))
                        fsign[g]=-fsign[f]*ori[edges(f).index(e)]*ori[edges(g).index(e)]
        directed=[]
        for face in top:
            z=edges(face);cyc=[(z[i],ori[i])for i in [0,1,2,3]]
            if fsign[face]<0:cyc=[(e,-s) for e,s in reversed(cyc)]
            directed.append(cyc)
        gj=Counter(e for loop in directed for e,s in loop)
        parent=list(range(24))
        def root(x):
            while parent[x]!=x:x=parent[x]
            return x
        def join(a,b):parent[root(a)]=root(b)
        for e,n in gj.items():
            pts=[(i,j,s) for i,loop in enumerate(directed)for j,(a,s) in enumerate(loop) if a==e]
            if len(pts)!=2 or pts[0][2]+pts[1][2]:raise ArithmeticError('cube orientation')
            (i,a,_),(j,b,_)=pts
            join(4*i+a,4*j+(b+1)%4)
            join(4*i+(a+1)%4,4*j+b)
        dim=len({root(a)for a in range(24)})
        bare=F(2**dim,2**len(gj))
        if bare/F(2)**4!=F(1,256):raise ArithmeticError('six-character Haar integral')
        counts=Counter()
        for perm in permutations(set(top)-{p}):
            chain=(p,)+perm
            def denom(j):
                singles=sum(n%2 for n in Counter(e for f in chain[:j] for e in edges(f)).values())
                return 3-F(3*singles,4)
            counts[tuple(map(denom,(2,3,4)))]+=1
        result=sum(n*bare/16/prod(ds) for ds,n in counts.items());reports.append(result)
    if str(sum(reports))!=val()['scalar_coefficient_two_cubes']:raise ArithmeticError('cube weight')
    return dict(connected_closed_shells=len(reports),rank_factors=8,allordered_paths=2*120,
                coefficient=str(sum(reports)))
if __name__=='__main__':print(json.dumps(verify(),indent=2))
