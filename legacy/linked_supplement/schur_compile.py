#!/usr/bin/env python3
"""Finite connected Schur coefficients, in r (not t). Python standard library.
Try --order 2 for analytic low orders, --generic for the unsimplified algebra.
Never emits an unverified coefficient when an optional resource limit is hit.
"""
import argparse,json,sys
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import quaternion as q
ORIENTATIONS=((0,1),(0,2),(1,2))
ORIGIN=(0,0,0)

@lru_cache(maxsize=8192)
def cluster_edges(cluster):
    return frozenset(e for p in cluster for e,_ in q.edges(p))

def grow(first_edges,n):
    one={p for edge in first_edges for p in q.faces_on_edge(edge)}
    layer={(p,) for p in one}
    for k in range(1,n):
        nxt=set()
        for c in layer:
            for e in cluster_edges(c):
                for p in q.faces_on_edge(e): nxt.add(tuple(sorted(c+(p,))))
        layer=nxt
    return sorted(layer)

@lru_cache(maxsize=4096)
def reference(cluster):
    if len(cluster)==1:return q.scale(q.plaquette(cluster[0]),F(1,3))
    items=sorted(Counter(cluster).items())
    s={}
    for counts in product(*(range(m+1) for key,m in items)):
        if not 0<sum(counts)<len(cluster):continue
        a=tuple(x for (x,m),i in zip(items,counts) for _ in range(i))
        b=tuple(x for (x,m),i in zip(items,counts) for _ in range(m-i))
        if cluster_edges(a).isdisjoint(cluster_edges(b)):continue
        fa,fb=reference(a),reference(b)
        if fa and fb: s=q.add(s,q.gamma(fa,fb))
    return q.inverse_h(s)

def drift(j,w):
    if not w:return {}
    s={}
    for c in grow(q.support(w),j):
        fc=reference(c)
        if not fc:continue
        s=q.add(s,q.scale(q.gamma(fc,w),2))
    return s

@lru_cache(maxsize=8192)
def char_terms(face):
    return [(dict((site,e.index(1)) for site,e in m),2*v) for m,v in q.plaquette(face).items()]

def low_coeffs(w):
    # Each monomial can overlap a plaquette character only if the set of its odd links
    # is the boundary of that face. Thus most Haar products need never be formed.
    out={}
    for mon,value in w.items():
        odd={site for site,e in mon if sum(e)%2}
        if len(odd)!=4:continue
        fs=[p for p in q.faces_on_edge(min(odd)) if {e for e,_ in q.edges(p)}==odd]
        for p in fs:
            for idx,coeff in char_terms(p):
                weight=coeff
                for site,h in mon:
                    ee=tuple(v+int(i==idx.get(site,-1)) for i,v in enumerate(h))
                    weight*=q.haar_monomial(ee)
                    if not weight:break
                if weight:
                    out[p]=out.get(p,0)+weight*value
    return {p:v for p,v in out.items() if v}

def generic_column(order,z,orientation):
    """Solve f=f_P+(h_Q-z)^-1 Q B f order by order; S=(3-z)I-PB f."""
    face=(ORIGIN,*orientation)
    source=q.scale(q.plaquette(face),2)
    layers=[source]
    blocks=[{face:3-z}]
    for n in range(1,order+1):
        # On infinite Z^3 the Z2 edge cochain with curl=1 excludes all odd returns.
        if n==order and n%2:
            blocks.append({});break
        rhs={}
        for j in range(1,n+1):
            rhs=q.add(rhs,drift(j,layers[n-j]))
        blocks.append({p:-v for p,v in low_coeffs(rhs).items()} if n%2==0 else {})
        if n<order:layers.append(q.inverse_Q(rhs,z))
    return blocks

def fast_second(z):
    c=3*z/(16*(F(9,2)-z)*(F(13,2)-z))
    diagonal=(F(1,4)+4/(8-z)-12*c)/9
    near=-c/9
    vals=[]
    for ori in ORIENTATIONS:
        p=(ORIGIN,*ori)
        neighbours={face for e,_ in q.edges(p) for face in q.faces_on_edge(e)}-{p}
        vals.append([{p:3-z},{},{**{face:near for face in neighbours},p:diagonal}])
    return vals

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--order',type=int,default=2)
    ap.add_argument('--re',type=F,default=F(3))
    ap.add_argument('--im',type=F,default=F(0))
    ap.add_argument('--generic',action='store_true',help='run unsimplified connected polynomial recursion even for orders 0 to 2')
    ap.add_argument('--max-terms',type=int,default=250000,help='raise to relax resource cap; a capped failure is not a computed coefficient')
    ap.add_argument('--orientation',type=int,choices=range(3),help='return one input column')
    args=ap.parse_args()
    if args.order<0 or args.max_terms<1:ap.error("nonnegative order and positive resource cap required")
    if not F(21,10)<args.re<F(17,5):ap.error("real spectral parameter outside certified strip")
    q.MAX_TERMS=args.max_terms
    sys.setrecursionlimit(max(sys.getrecursionlimit(),4*args.order+1000))
    z=(q.Gaussian(args.re,args.im) if args.im else args.re)
    ids=range(3) if args.orientation is None else [args.orientation]
    if args.order<=2 and not args.generic:
        cols=fast_second(z); ans=[cols[i][:args.order+1] for i in ids];mode="analytic through degree 2"
    else:
        ans=[generic_column(args.order,z,ORIENTATIONS[i]) for i in ids]; mode="full linked polynomial recursion"
    def encode(v):
        return [str(v.re),str(v.im)] if isinstance(v,q.Gaussian) else [str(v),'0']
    def rows(bl):return [dict(lower_vertex=list(p[0]),axes=list(p[1:]),coefficient=encode(v)) for p,v in sorted(bl.items())]
    print(json.dumps(dict(mode=mode,z=encode(z),columns=[dict(input_axes=list(ORIENTATIONS[i]),orders=[rows(bl) for bl in col]) for i,col in zip(ids,ans)]),indent=2))
if __name__=='__main__':main()
