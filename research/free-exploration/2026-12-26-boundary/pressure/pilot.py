"""Construct the octahedral moment comparison, float proposal only."""
from itertools import combinations,combinations_with_replacement,permutations,product
from collections import Counter
import numpy as np
from scipy.sparse import csr_matrix
from fractions import Fraction as Q
import sys
from time import monotonic


def action():
    # Opposite pairs are (0,1), (2,3), (4,5).
    E=list(combinations(range(6),2))
    A=[k for k,(i,j) in enumerate(E) if i//2!=j//2]
    P=[]
    for g,b in product(permutations(range(3)),product(range(2),repeat=3)):
        p=[2*g[i//2]+(b[i//2]^(i%2)) for i in range(6)]
        P.append(tuple(E.index(tuple(sorted((p[i],p[j])))) for i,j in E))
    return E,A,P


def construct(n):
    edges,active,perms=action()
    pos={}
    reps=[]
    for d in range(n+1):
        for s in combinations_with_replacement(range(15),d):
            if s not in pos:
                i=len(reps)
                reps.append(s)
                for p in perms:
                    pos[tuple(sorted(p[k] for k in s))]=i
        print('level',d,len(reps),len(pos),flush=True)
    pairs={e:i for i,e in enumerate(edges)}
    lower=[]
    upper=[]
    freq=[]
    N=len(reps)
    for j,s in enumerate(reps):
        deg=Counter(i for e in s for i in edges[e])
        freq.append(sum(k*(k+2) for k in deg.values()))
        for a,b in combinations(range(len(s)),2):
            p=edges[s[a]]
            q=edges[s[b]]
            w=2*len(set(p)&set(q))
            if not w: continue
            h=s[:a]+s[a+1:b]+s[b+1:]
            if p!=q:
                h=tuple(sorted((*h,pairs[tuple(sorted(set(p)^set(q)))])))
            lower.append((j,pos[h],w))
        for a in active:
            k=N if len(s)==n else pos[tuple(sorted((*s,a)))]
            upper.append((j,k,2))
    def matrix(L):
        i,j,v=zip(*L)
        return csr_matrix((np.array(v,dtype=float),(i,j)),shape=(N,N+1))
    return reps,np.array(freq),matrix(lower),matrix(upper)


def search(n,values):
    tick=monotonic()
    reps,energy,lower,upper=construct(n)
    print('setup',round(monotonic()-tick,2),flush=True)
    p=next(i for i,k in enumerate(reps) if k==(1,))
    for r in values:
        U=upper*r+lower
        # Lower boundary from untouched moments, upper from h_n<=1.
        lo=0
        hi=6*r
        def start():
            v=np.ones(len(reps)+1)
            return v
        x=start()
        for _ in range(22):
            m=(lo+hi)/2
            for j in range(10000):
                z=U@x/(4*m+energy)
                err=np.maximum(abs(z[1:]-x[1:-1]),0.).max()
                x[1:-1]=z[1:]
                if z[0]>10 or err<1.e-10:break
            if z[0]>1:lo=m
            else:hi=m
        print('r',r,'bound',hi/6,'w estimate',(hi/6-.081825)/(r-1) if r>1 else 0,
              'seconds',round(monotonic()-tick,1),flush=True)


if __name__=='__main__':
    search(int(sys.argv[1]),list(map(float,sys.argv[2:])))
