"""Rebuild four directional electric tests by explicit high harmonics."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'membrane'))
from star_check import E, ADJ, group, top, witness, verify
from audit import moment, magnetic


def column(a,ids):
    C=defaultdict(Q)
    for f in ADJ:
        w=tuple(sorted(a+(f,)))
        if len(w)<=4:
            C[ids[w]]+=1
        else:
            v=top(w)
            verify(v.pop(w)==1,'highest degree')
            for key,x in v.items():
                C[ids[key]]-=x
    return [(i,x) for i,x in C.items() if x]


def intrinsic(a,b):
    # Gradient pair integrals for the two normal sites and the other four.
    z=moment(tuple(sorted(a+b)))
    out=[Q(),Q()]
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            for s in set(u)&set(v):
                x,y=sum(u)-s,sum(v)-s
                w=a[:i]+a[i+1:]+b[:j]+b[j+1:]
                if x!=y:
                    w+=((min(x,y),max(x,y)),)
                out[int(s>=2)]+=moment(tuple(sorted(w)))-z
    return out


def inputs():
    B=[w for n in range(5) for w in combinations_with_replacement(E,n) if w==group(w)[0]]
    ids={m:i for i,a in enumerate(B) for m in group(a)}
    n=len(B)
    cols=[column(a,ids) for a in B]
    matrices=[[[Q()]*n for i in range(n)] for _ in range(5)]
    for i,a in enumerate(B):
        for j,b in enumerate(B[:i+1]):
            p,q=(a,b) if len(group(a))>=len(group(b)) else (b,a)
            terms=group(q)
            deriv=[intrinsic(p,t) for t in terms]
            cells=[sum(v) for v in zip(*deriv)]
            cells+=[sum(magnetic(tuple(sorted(p+t)),k) for t in terms) for k in range(3)]
            for A,x in zip(matrices,cells):
                A[i][j]=A[j][i]=x/len(terms)
    U,V,G,W,R=matrices
    for i in range(n):
        for j,col in enumerate(cols):
            verify(sum(G[i][l]*x for l,x in col)==W[i][j], 'projection')
            R[i][j]-=sum(W[i][l]*x for l,x in col)
    print('projection entries',sum(map(len,cols)),'equations',n*n,flush=True)
    return matrices


def degrees(total,legs):
    if legs==1:
        yield (total,)
    else:
        for k in range(total+1):
            for d in degrees(total-k,legs-1):
                yield (k,)+d


def matrix(m,u,b,q):
    free=min(sum((b if i<2*u else 1)*h*(h+2) for i,h in enumerate(d))/4
             for d in degrees(10,6))
    den=free-6+6*q
    verify(den>0,'complement')
    h=[[(x*(1 if u==2 else b)+y*(1 if u==1 else b)-r/den)/4+6*q*g-w/2
        for x,y,g,w,r in zip(*block)] for block in zip(*m)]
    verify(all(h[i][j]==h[j][i] for i in range(len(h)) for j in range(i)), 'symmetric')
    return h


if __name__=='__main__':
    data=inputs()
    tests=[(1,Q('0.4'),Q('0.17557'))]+[
        (i+1,Q('0.525'),Q(q)) for i,q in enumerate(('0.15976','0.21266','0.30737'))]
    matrices=[]
    for args in tests:
        h=matrix(data,*args)
        witness(h)
        matrices.append(h)
    del data
    from tilted import build,form,remainder
    X,Y,G,W,S=build()
    R=remainder(G,W,S)
    for args,h in zip(tests,matrices):
        _,M=form(X,Y,G,W,R,*args)
        verify(h==M,'final comparison')
    print('matched entries',sum(len(h)**2 for h in matrices))
