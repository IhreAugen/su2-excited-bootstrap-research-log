"""Candidate generation in monomials for an isolated rotor triangle.

There is no guarantee from the nonorthogonal finite section used here.
The full calculation including discarded rows is made in triangle_check.py.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import numpy as np
from scipy.sparse import dok_matrix, eye
from scipy.sparse.linalg import eigs, spsolve

EDGES = ((0,1),(0,2),(1,2))


def indices(order,vector):
    return [(i,a,b,n-a-b) for n in range(order+1) for a in range(n+1)
            for b in range(n-a+1) for i in (range(3) if vector else [-1])]


def generate(order,vector):
    lab = indices(order,vector)
    pos = {k:j for j,k in enumerate(lab)}
    h = dok_matrix((len(lab),len(lab)),dtype=float)
    for col,(i,*x) in enumerate(lab):
        for j in range(3):
            legs = [q for q,e in enumerate(EDGES) if j in e for _ in range(x[q])]
            if i==j:
                legs.append(-1)
            d = len(legs)
            h[col,col] += .25*d*(d+2)
            for a,b in combinations(legs,2):
                y = list(x)
                y[a] -= 1
                u = sum(EDGES[a])-j
                k = i
                if b==-1:
                    k = u
                else:
                    y[b] -= 1
                    v = sum(EDGES[b])-j
                    if u!=v:
                        y[EDGES.index(tuple(sorted((u,v))))] += 1
                h[pos[k,*y],col] -= .5
        if sum(x)<order:
            for q in range(3):
                y = list(x)
                y[q] += 1
                h[pos[i,*y],col] -= 1.
    return h.tocsc(),lab


def propose(order,degree,scale):
    h,lab = generate(order,False)
    vals,vec = eigs(h,k=1,sigma=-.7,v0=np.ones(len(lab)),tol=1e-13)
    energy=vals[0].real
    v=vec[:,0].real/vec[0,0].real
    base = {idx[1:]:v[j] for j,idx in enumerate(lab)}
    k,ind = generate(degree,True)
    k -= energy*eye(k.shape[0],format='csc')
    data = dict(order=order,degree=degree,unit=scale,z=round(energy*scale),
                v=[round(t*scale) for t in v])
    for name,x in [('symmetric',[1,1,1]),('contrast',[1,-1,0])]:
        f = np.array([x[i]*base.get(tuple(key),0.) for i,*key in ind])
        cols = [f]+[spsolve(k+d*eye(k.shape[0],format='csc'),f) for d in (.3,1.,3.)]
        data[name] = [[round(t*scale) for t in col] for col in cols]
    return data


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--order',type=int,default=13)
    ap.add_argument('--degree',type=int,default=7)
    ap.add_argument('--out',type=Path,default=Path('triangle.json'))
    a=ap.parse_args()
    trial=propose(a.order,a.degree,10**12)
    a.out.write_text(json.dumps(trial,separators=(',',':'))+'\n')
    print('candidate',a.order,a.degree,trial['z']/trial['unit'])
