"""Finite SU(2) electric window, full Gauss tensors, exact arithmetic (Python stdlib)."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb, prod


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def nullspace(rows, n):
    a = [[Q(x) for x in row] for row in rows if any(row)]
    pivots = []
    for j in range(n):
        k = len(pivots)
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        d = a[k][j]
        a[k] = [x/d for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][j]:
                c = a[i][j]
                a[i] = [x-c*y for x, y in zip(a[i], a[k])]
        pivots.append(j)
    out = []
    for f in sorted(set(range(n))-set(pivots)):
        v = [Q(0)]*n
        v[f] = Q(1)
        for i, j in enumerate(pivots):
            v[j] = -a[i][f]
        out.append(v)
    return out


@lru_cache(None)
def vertex_basis(signature):
    ns = [n for n, src in signature]
    if ns and (sum(ns) % 2 or 2*max(ns) > sum(ns)):
        return []
    zero = [v for v in product(*(range(n+1) for n in ns))
            if sum((1 if src else -1)*(n-2*i) for i,(n,src) in zip(v,signature))==0]
    rows = {}
    for col, v in enumerate(zero):
        for k, (n, src) in enumerate(signature):
            i = v[k]
            for gen, step, coeff in ((0,1,i+1),(1,-1,n-i+1)) if src else ((0,-1,-i),(1,1,-(n-i))):
                if 0 <= i+step <= n:
                    tgt = v[:k]+(i+step,)+v[k+1:]
                    rows.setdefault((gen,tgt),[0]*len(zero))[col] += coeff
    return [{i:c for i,c in zip(zero,v) if c} for v in nullspace(rows.values(),len(zero))]


def square():
    return [(0,1),(1,2),(3,2),(0,3)], [[(0,1),(1,1),(2,-1),(3,-1)]]


def torus(L, d=3):
    require(d >= 2 and L >= 2, 'periodic square faces require d,L >= 2')
    vs = list(product(range(L),repeat=d))
    def step(v, axis):
        return v[:axis]+((v[axis]+1)%L,)+v[axis+1:]
    keys = [(v,axis) for v in vs for axis in range(d)]
    ids = {key:i for i,key in enumerate(keys)}
    edges = [(v,step(v,a)) for v,a in keys]
    faces = [[(ids[v,a],1),(ids[step(v,a),b],1),(ids[step(v,b),a],-1),(ids[v,b],-1)]
             for v in vs for a in range(d) for b in range(a+1,d)]
    return edges, faces


def validate(edges, faces):
    for face in faces:
        require(bool(face) and len({e for e,sgn in face})==len(face),'face repeats an edge')
        require(all(s in (-1,1) and 0 <= e < len(edges) for e,s in face),'invalid oriented edge')
        p = [edges[e] if s==1 else edges[e][::-1] for e,s in face]
        require(all(p[i][1]==p[(i+1)%len(p)][0] for i in range(len(p))),'Wilson path is open')


def physical_basis(edges, N, max_labels=100000, max_coefficients=2000000):
    require(N>=0,'negative cutoff')
    assignments = (N+1)**len(edges)
    require(assignments<=max_labels,f'{len(edges)} edges, {(N+1)} labels/edge exceed the explicit label-enumeration budget')
    vertices = defaultdict(list)
    for e,(s,t) in enumerate(edges):
        vertices[s].append((e,2*e,True)); vertices[t].append((e,2*e+1,False))
    sites = list(vertices.values())
    basis = []
    used = 0
    for ns in product(range(N+1),repeat=len(edges)):
        spaces = []
        for site in sites:
            local = vertex_basis(tuple((ns[e],src) for e,_,src in site))
            if not local:
                break
            spaces.append(local)
        else:
            for tens in product(*spaces):
                used += prod(len(v) for v in tens)
                require(used<=max_coefficients,'global tensor coefficient budget exceeded')
                out = {}
                for terms in product(*(t.items() for t in tens)):
                    slot = [0]*(2*len(edges)); val=Q(1)
                    for site,(inds,c) in zip(sites,terms):
                        for (_,p,_),i in zip(site,inds):
                            slot[p] = i
                        val *= c
                    out[tuple(slot)] = val
                basis.append((ns,out))
    return basis


@lru_cache(None)
def haar(ns,key):
    return prod(Q(comb(n,i), (n+1)*comb(n,j)) for n,i,j in zip(ns,key[::2],key[1::2]))


@lru_cache(None)
def multiply_entry(n,i,j,a,b,N):
    m=i+a; l=j+b
    ans=[]
    if n+1<=N:
        val=Q(m if a else n+1-m,n+1)
        if val:
            ans.append((n+1,m,l,val))
    if 1<=m<=n and 1<=l<=n:
        val=(1 if a else -1)*Q(n+1-l if b else -l,n+1)
        if val:
            ans.append((n-1,m-1,l-1,val))
    return ans


def wilson(ns,state,face,N):
    res=defaultdict(lambda:defaultdict(Q))
    for bits in product((0,1),repeat=len(face)):
        fundamentals=[]; c=Q(1,2)
        for z,(e,sgn) in enumerate(face):
            a,b=bits[z],bits[(z+1)%len(face)]
            if sgn<0:
                if a==b:
                    a,b=1-a,1-b
                else:
                    c=-c
            fundamentals.append((e,a,b))
        for key,coef in state.items():
            choices=[multiply_entry(ns[e],key[2*e],key[2*e+1],a,b,N) for e,a,b in fundamentals]
            for terms in product(*choices):
                labels=list(ns); inds=list(key); w=c*coef
                for (e,_,_),(n,i,j,u) in zip(fundamentals,terms):
                    labels[e]=n; inds[2*e]=i; inds[2*e+1]=j; w*=u
                res[tuple(labels)][tuple(inds)]+=w
    return res


def assemble(edges,faces,N,r,max_labels=100000,max_coefficients=2000000):
    validate(edges,faces)
    basis=physical_basis(edges,N,max_labels,max_coefficients)
    n=len(basis); G=[[Q(0)]*n for _ in range(n)]; H=[[Q(0)]*n for _ in range(n)]
    # Dual coefficient lookup implements exact Haar integration of matrix elements.
    dual=defaultdict(lambda:defaultdict(list))
    for i,(ns,v) in enumerate(basis):
        for k,c in v.items():
            dual[ns][k].append((i,c*haar(ns,k)))
    for j,(ns,v) in enumerate(basis):
        energy=sum(Q(k*(k+2),4) for k in ns)
        for k,c in v.items():
            for i,w in dual[ns][k]:
                G[i][j]+=c*w
                H[i][j]+=energy*c*w
        for face in faces:
            for labels,entries in wilson(ns,v,face,N).items():
                for k,c in entries.items():
                    if c:
                        for i,w in dual[labels][k]:
                            H[i][j]-=r*c*w
    require(all(G[i][j]==G[j][i] and H[i][j]==H[j][i] for i in range(n) for j in range(i)), 'non-Hermitian output')
    require(inertia(G)==(0,0,n),'Gram not definite')
    return G,H,basis


def inertia(a):
    """Exact rational symmetric congruence including the 2x2 off-diagonal pivot."""
    a=[list(row) for row in a]; neg=zero=pos=0
    while a:
        n=len(a)
        k=next((i for i in range(n) if a[i][i]),None)
        if k is not None:
            d=a[k][k]; neg+=int(d<0); pos+=int(d>0)
            ix=[i for i in range(n) if i!=k]
            a=[[a[i][j]-a[i][k]*a[k][j]/d for j in ix] for i in ix]
        else:
            pair=next(((i,j) for i in range(n) for j in range(i) if a[i][j]),None)
            if pair is None:
                zero+=n; break
            k,l=pair; h=a[k][l]; neg+=1; pos+=1
            ix=[i for i in range(n) if i not in pair]
            a=[[a[i][j]-(a[i][k]*a[l][j]+a[i][l]*a[k][j])/h for j in ix] for i in ix]
    return neg,zero,pos


def shifted(G,H,t):
    return [[a-t*b for a,b in zip(ha,ga)] for ha,ga in zip(H,G)]


def bracket(G,H,index,lo,hi,num_steps=36):
    require(0<=index<len(G),'eigenvalue index unavailable')
    require(inertia(shifted(G,H,lo))[0]<=index,'lower endpoint invalid')
    neg,zero,_=inertia(shifted(G,H,hi)); require(neg+zero>index,'upper endpoint invalid')
    for _ in range(num_steps):
        t=(lo+hi)/2; neg,zero,pos=inertia(shifted(G,H,t))
        if neg>index:
            hi=t
        elif neg+zero<=index:
            lo=t
        else:
            return t,t
    return lo,hi


def kyfan(G,H,edges,faces,N,r,steps=36):
    lo=-len(faces)*r; hi=Q(len(edges)*N*(N+2),4)+len(faces)*r
    intervals=[bracket(G,H,j,lo,hi,steps) for j in (0,1)]
    ell=intervals[0][0]; s=ell+intervals[1][0]
    return intervals,ell,s
