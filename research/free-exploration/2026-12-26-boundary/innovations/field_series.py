"""Static fourth-order test of the instantaneous hidden Dirichlet form.

All electric degrees are exact. Form the full and the X-pinned log
vacuum on the same five-plane box; private insertions of i,j encode
ordinary tangent vectors. No fit to a Monte Carlo estimate enters here.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent.parent/'2026-12-26-gap'))
sys.path.insert(0,str(HERE.parent/'paths'))
from trace_algebra import add, contractions, key, trace
from shape import box,shift,check

I=10**6
J=I+1


@lru_cache(150000)
def degrees(m):
    return tuple(sorted(Counter(abs(i) for word in m for i in word if abs(i)<I).items()))


@lru_cache(150000)
def edges(m):
    return frozenset(i for i,n in degrees(m))


@lru_cache(150000)
def signature(m):
    return frozenset(i for i,n in degrees(m) if n%2)


@lru_cache(150000)
def lam(m):
    return sum(n*(n+2) for i,n in degrees(m))


def pinned(seq):
    # Sign and basis index in Q8, with i^2=j^2=-1, ij=k.
    sign=1
    a=0
    for e in seq:
        b=abs(e)-I+1
        check(b in (1,2),'quaternion pin')
        if e<0:
            sign*=-1
        if a==b or (a,b) in [(2,1),(3,2),(1,3)]:
            sign*=-1
        a^=b
    return sign if a==0 else 0


@lru_cache(200000)
def canonical(words):
    result=[]
    sign=1
    for w in words:
        if any(abs(e)<I for e in w):
            result.append(w)
        else:
            sign*=pinned(w)
    return tuple(result),sign


@lru_cache(100000)
def spectral(m):
    # Ordinary trace to the sum of highest-spin projections.
    out={m:Q(1)}
    for e,d in degrees(m):
        if d<2:
            continue
        for v,t in contractions(m,e).items():
            k,c=canonical(v)
            if not c:
                continue
            for n,a in spectral(k).items():
                check(lam(m)>lam(n),'triangular')
                add(out,{n:4*c*t*a/(lam(n)-lam(m))})
    return out


@lru_cache(100000)
def ordinary(m):
    out={m:Q(1)}
    for p,c in spectral(m).items():
        if p!=m:
            add(out,ordinary(p),-c)
    return out


@lru_cache(80000)
def tensor(a,b):
    out={}
    for x,c in ordinary(a).items():
        for y,d in ordinary(b).items():
            add(out,spectral(tuple(sorted(x+y))),c*d)
    return out


def pairs(a,b):
    """Generate all pairs of input supports that can contract."""
    index=defaultdict(list)
    for n in b:
        for e in edges(n):
            index[e].append(n)
    for m in a:
        for n in sorted({n for e in edges(m) for n in index[e]}):
            yield m,n


def bilinear(a,b,weight,keep=None,connected=True):
    out={}
    for m,n in (pairs(a,b) if connected else product(a,b)):
        if keep is not None and (signature(m)^signature(n)) not in keep:
            continue
        x=a[m]*b[n]
        for k,u in tensor(*sorted((m,n))).items():
            c=weight(lam(m),lam(n),lam(k))
            if c:
                add(out,{k:u*x*c})
    return out


def gradient(a,b,keep=None):
    return bilinear(a,b,lambda i,j,k:Q(i+j-k,2),keep)


def prod(a,b,keep=None):
    return bilinear(a,b,lambda i,j,k:1,keep,False)


def potential_step(a,b,keep=None):
    # h^{-1} Pi Gamma with h=-Delta/4.
    return bilinear(a,b,lambda i,j,k:Q(i+j-k,2*k) if k else Q(),keep)


def scaled(a,coeff):
    return {m:v*coeff for m,v in a.items() if v and coeff}


def plus(*arrays):
    out={}
    for x in arrays:
        add(out,x)
    return out


@lru_cache(80000)
def Haar(m):
    # Recursion on ordinary words. Choose a low-degree common link.
    if not degrees(m):
        return canonical(m)[1]
    d,e=min((n,i) for i,n in degrees(m))
    if d%2:
        return Q()
    return -sum((4*c*Haar(k) for k,c in contractions(m,e).items()),Q())/(d*(d+2))


@lru_cache(80000)
def pairing(a,b):
    # Within a common spin block the second factor need not be expanded.
    return sum((c*Haar(tuple(sorted(k+b))) for k,c in ordinary(a).items()),Q())


def inner(a,b):
    by_degree=defaultdict(list)
    for m in b:
        by_degree[degrees(m)].append(m)
    return sum((x*b[n]*pairing(*sorted((m,n))) for m,x in a.items()
                for n in by_degree[degrees(m)]),Q())


def op(a,func):
    return {m:x*func(lam(m)) for m,x in a.items() if x and func(lam(m))}


def remove_constant(a):
    return {m:x for m,x in a.items() if lam(m)}


class Layer:
    def __init__(self,w,signs='alternating',boundary='flat',depth=2,length=5):
        # Interior plane of the length by w by w box.
        n,faces,_,_=box(w,boundary,length)
        vertices=set(product(range(length),range(w),range(w)))
        active=sorted({(y,i) for x in vertices for i in range(3)
                       for y in (x,shift(x,i,-1))})
        check(len(active)==n and 1<=depth<length-1,'shape')
        check(signs in ('alternating','flat'),'plane field profile')
        self.X={e for e,(x,i) in enumerate(active,1) if x[0]==depth and i!=0}
        self.tips={}
        for e in sorted(self.X):
            x,i=active[e-1]
            if x not in vertices or shift(x,i) not in vertices:
                self.tips[e]=1 if x in vertices else -1
        # Walk the boundary by the X-only faces.
        adj=defaultdict(dict)
        self.full={}
        for sign,wires in faces:
            m=key(wires)
            add(self.full,{m:Q(sign,1)})
            if edges(m)<=self.X:
                out=sorted(edges(m) & self.tips.keys())
                if out:
                    a,b=out
                    adj[a][b]=adj[b][a]=len(wires)
        cycle_ok=all(len(adj[e])==2 for e in self.tips)
        check(cycle_ok,'tip cycle')
        start=min(e for e in self.tips if 2 in adj[e].values())
        order=[start,next(e for e,j in adj[start].items() if j==2)]
        while len(order)<len(self.tips):
            order.append(next(e for e in adj[order[-1]] if e!=order[-2]))
        check(len(set(order))==4*w and order[0] in adj[order[-1]],'perimeter count')
        self.order=order
        self.sign={e:1 for e in self.X}
        for n,e in enumerate(order):
            self.sign[e]=(-1)**n if signs=='alternating' else 1
        self.pinned=remove_constant(self.restrict(self.full))

    def restrict(self,f,v=None,pin=I):
        """Evaluate X or differentiate it on the product of unit spheres first."""
        out={}
        support=set(v) if v is not None else None
        for p,c in f.items():
            if support is not None and not (edges(p) & support):
                continue
            for m,d in ordinary(p).items():
                val=c*d
                hits=[]
                for k,w in enumerate(m):
                    for j,e in enumerate(w):
                        if abs(e) in self.X:
                            val*=self.sign[abs(e)]
                            if support is not None and abs(e) in support:
                                hits.append((k,j,e))
                if support is None:
                    hits=[(-1,-1,0)]
                for u,t,e in hits:
                    g=val
                    if support is not None:
                        g*=v[abs(e)]*self.sign[abs(e)]
                    words=[]
                    for k,w in enumerate(m):
                        seq=[]
                        for j,s in enumerate(w):
                            if (k,j)==(u,t):
                                seq.append(pin if s>0 else -pin)
                            elif abs(s) not in self.X:
                                seq.append(s)
                        words.append(seq)
                    y,a=canonical(key(*words))
                    if a:
                        add(out,spectral(y),a*g)
        return out


def signatures(p):
    return {signature(k) for k in p}


def make_source(L,direction):
    if direction=='one':
        weights=[1]+[0]*(len(L.order)-1)
    elif direction=='pair':
        weights=[1,1]+[0]*(len(L.order)-2)
    elif direction=='all':
        weights=[1]*len(L.order)
    elif direction=='corner':
        step=len(L.order)//4
        weights=[int(j%step in (0,1)) for j in range(len(L.order))]
    elif direction=='cycle3':
        check(len(L.order)==12,'cycle')
        weights=[10,10,3]*4
    else:
        raise ValueError(direction)
    v={e:x*L.tips[e] for e,x in zip(L.order,weights) if x}
    return v,sum(x*x for x in weights)


def directed_response(L,v,norm,detail=False,record=None,alpha=Q(3,2)):
    check(isinstance(alpha,Q) and 0<alpha<3,'energy weight')
    F1=op(L.full,lambda x:Q(4,x))
    G1=L.restrict(F1,v)
    phi1=remove_constant(L.restrict(F1))
    H1=op(L.pinned,lambda x:Q(4,x))
    q1=plus(phi1,H1)
    check(all(lam(m)==6 for m in G1),'leading support')
    f=scaled(G1,1/(6-2*alpha))
    sig=signatures(f)
    action={x^y for x,y in product(sig,repeat=2)}
    fa={signature(m)-L.X for m in F1}
    keep={a^b for a,b in product(fa,sig)}
    F2=potential_step(F1,F1)
    G2=L.restrict(F2,v)
    phi2=remove_constant(L.restrict(F2))
    H2=potential_step(H1,H1,action)
    q2=remove_constant(plus(phi2,H2,scaled(prod(q1,q1,action),Q(1,2))))
    # In the third-order derivative only a final signature of f can pair.
    column={k:x for k,x in F2.items() if signature(k)-L.X in keep}
    F3={}
    for m,n in pairs(F1,column):
        if (signature(m)^signature(n))-L.X not in sig:
            continue
        if not ((edges(m)|edges(n)) & v.keys()):
            continue
        add(F3,potential_step({m:F1[m]},{n:F2[n]}),2)
    G3=L.restrict(F3,v)
    f2=prod(f,f)
    # D=(lambda_f+lambda_f-lambda_w). For lambda_f=6:
    # grad G_1 = (6-2 alpha) grad f. The density weight is D(24-4 alpha-D)/8.
    weight=op(f2,lambda w:(12-w)*(12-4*alpha+w)/8)
    s2=6*(3-alpha)*inner(f,f)
    s3={'mixed':6*inner(G2,f),'density':inner(q1,weight),
        'potential':inner(phi1,op(f2,lambda w:Q(w*w,4)))}
    h=gradient(f,f)
    a=gradient(phi1,f)
    mixed=gradient(f,a,signatures(q1))
    hessian=plus(mixed,scaled(gradient(phi1,h,signatures(q1)),Q(-1,2)))
    r=op(G2,lambda d:Q(d,2))
    add(r,bilinear(q1,f,lambda w,k,d:Q((6+d-w)*(6-d+w),8)))
    add(r,bilinear(phi1,f,lambda w,k,d:Q(w*w-(d-6)**2,4)))
    check(all(lam(m)>=6 for m in r),'zero mode in response')
    y=op(r,lambda d:2/(d*(d-2*alpha)))
    s4={'mixed':6*inner(G3,f),'mixed_density':inner(q1,gradient(G2,f)),
        'density':inner(q2,weight),'potential':inner(phi2,op(f2,lambda w:Q(w*w,4))),
        'potential_density':inner(q1,hessian),'new_hidden':inner(r,y)}
    av=Q()
    for e in sorted(L.X):
        for factor,pin in [(1,I),(2,J)]:
            V=L.restrict(F1,{e:1},pin)
            j=remove_constant(scaled(gradient(V,f),Q(1,2)))
            if j:
                av+=factor*inner(j,op(j,lambda d:Q(2,d)))
    s4['new_observed']=av
    if record is not None:
        record.update(f=f,y=y,G1=G1,G2=G2,G3=G3,F1=F1,phi1=phi1,phi2=phi2,
                      H1=H1,H2=H2,q1=q1,q2=q2,av=av,keep=action,sig=sig,r=r)
    if detail:
        print('columns',*(len(u) for u in (F1,F2,F3,f,q1,q2,r)))
        for label,form in [('third',s3),('fourth',s4)]:
            print(label,*(f'{k}={v/norm}' for k,v in form.items()))
    return s2/norm,sum(s3.values())/norm,sum(s4.values())/norm


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--width',type=int,default=3)
    ap.add_argument('--fields',default='alternating')
    ap.add_argument('--direction',default='pair')
    ap.add_argument('--bc',default='flat')
    ap.add_argument('--depth',type=int,default=2)
    ap.add_argument('--alpha',type=Q,default=Q(3,2))
    opt=ap.parse_args()
    layer=Layer(opt.width,opt.fields,opt.bc,opt.depth)
    vals=directed_response(layer,*make_source(layer,opt.direction),detail=True,alpha=opt.alpha)
    print(vals,*[float(x) for x in vals])
