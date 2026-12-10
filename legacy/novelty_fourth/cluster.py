"""Rational, tree-gauge-fixed electric resolvent on up to three square faces."""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from functools import lru_cache
from math import factorial
from collections import defaultdict,Counter
from cube import val as cubeval
import json,sys

def require(b,msg):
    if not b:raise ArithmeticError(msg)

def coords(x,j,step=1):return tuple(b+step*(i==j) for i,b in enumerate(x))
def edges(p):
    x,i,j=p
    return ((x,coords(x,i)),(coords(x,i),coords(coords(x,i),j)),(coords(x,j),coords(coords(x,j),i)),(x,coords(x,j)))
def adj(p):
    return { (x,*sorted((a,b))) for u,v in edges(p) for a in [next(i for i in range(3) if u[i]!=v[i])]
            for b in range(3) if b!=a for x in (u,coords(u,b,-1))} - {p}
def canon(ps):
    opts=[]
    for perm in permutations(range(3)):
      for signs in product((-1,1),repeat=3):
        listed=[]
        for x,i,j in ps:
            a,b=sorted((perm.index(i),perm.index(j)))
            p=[x[h]*s-int(s==-1 and h in (i,j)) for h,s in zip(perm,signs)]
            listed.append((p,a,b))
        corner=[min(p[h] for p,i,j in listed) for h in range(3)]
        opts.append(tuple(sorted((tuple(a-b for a,b in zip(p,corner)),i,j) for p,i,j in listed)))
    return min(opts)
def shapes():
    p=((0,0,0),0,1); layer={frozenset([p])}; out={}
    for n in range(1,4):
        out.update({k:F(c,n) for k,c in Counter(map(canon,layer)).items()})
        layer={w|{z} for w in layer for a in w for z in adj(a)-w}
    return out

# quaternion basis multiplication i^2=j^2=k^2=ijk=-1; directional derivative on u at t=0
def unit(i,j):
    if i==0 or j==0:return 1,i+j
    if i==j:return -1,0
    return (1 if (i,j) in ((1,2),(2,3),(3,1)) else -1), 6-i-j

def plus(u,v,c=1):
    for x,a in v.items():
        b=u.get(x,0)+c*a
        if b:u[x]=b
        elif x in u:del u[x]
    return u
def dot0(u,v):
    return sum(a*v.get(x,0) for x,a in u.items())
def qs(n):
    if n%2:return F(0)
    return F(factorial(n),2**(n//2)*factorial(n//2))
@lru_cache(None)
def moment_pow(key):
    return F(1,2**(sum(key)//2)*factorial(sum(key)//2+1))*qs(key[0])*qs(key[1])*qs(key[2])*qs(key[3])
@lru_cache(None)
def gram_m(m,n):
    d=dict(Counter(m+n)); tot=F(1)
    for v in {k//4 for k in d}:
        t=tuple(d.get(4*v+i,0) for i in range(4));tot*=moment_pow(t)
        if not tot:break
    return tot
def inner(u,v):
    return sum(a*b*gram_m(m,n) for m,a in u.items() for n,b in v.items())
def mult(u,v):
    out={}
    for m,a in u.items():
        for n,b in v.items():
            k=tuple(sorted(m+n));out[k]=out.get(k,0)+a*b
    return {m:a for m,a in out.items() if a}
# canonical representatives need the sphere relation
@lru_cache(None)
def red(m):
    for a,b in zip(m,m[1:]):
        if a==b and a%4==0:
            l=list(m);l.remove(a);l.remove(a);out=red(tuple(l)).copy()
            for j in (1,2,3):plus(out,red(tuple(sorted(l+[a+j,a+j]))),-1)
            return out
    return {m:1}
def reduce(p):
    y={}
    for m,a in p.items():plus(y,red(m),a)
    return y

class Cluster:
    def __init__(self,ps):
        self.ps=ps; edgelist=[edges(p) for p in ps];E=sorted(set().union(*edgelist))
        count=Counter(e for es in edgelist for e in es)
        # Find an independent private chord per plaquette; any further chord is allowed.
        private={next(e for e in es if count[e]==1) for es in edgelist}
        vertices=set(sum(([u,v] for u,v in E),[])); part={x:{x} for x in vertices}; tree=[]
        for u,v in E:
            if (u,v) not in private and v not in part[u]:
                tree.append((u,v)); p=part[u]|part[v]
                for w in p:part[w]=p
        chords=[e for e in E if e not in tree]
        # Build an oriented spanning forest; at identity tree, electric generators act by L/R.
        deriv=[]
        for j,(u,v) in enumerate(chords):
            deriv.append([(j,1,0)])
        for er in tree:
            u,v=er; branch={v}
            while True:
                nx=branch|{y for x,y in tree if (x,y)!=er and x in branch}|{x for x,y in tree if (x,y)!=er and y in branch}
                if nx==branch:break
                branch=nx
            deriv.append([(j,int(a in branch),-int(b in branch)) for j,(a,b) in enumerate(chords) if a in branch or b in branch])
        self.deriv=deriv
        self.face=[]
        for es in edgelist:
            es=[(chords.index(e),s) for e,s in zip(es,(1,1,-1,-1)) if e in chords]
            q=[{():1},{},{},{}]
            for j,s in es:
                nq=[{} for _ in range(4)]
                for a in range(4):
                    for b in range(4):
                        k,c=unit(a,b)
                        plus(nq[c],mult(q[a],{(4*j+b,):1}),k*(s if b else 1))
                q=nq
            self.face.append(q[0])
        self.W={}
        for f in self.face:plus(self.W,f)
        self.E=E
        self.hmono=lru_cache(None)(self.hmono)
    def diff(self,p,ds,axis):
        result={}
        for j,al,ar in ds:
            for b in range(4):
                kl,c=unit(axis,b);kr,c2=unit(b,axis);require(c==c2,'quaternion')
                coeff=kl*al+kr*ar
                if not coeff:continue
                for m,y in p.items():
                    i=4*j+c;num=m.count(i)
                    if num:
                        l=list(m);l.remove(i);l.append(4*j+b);k=tuple(sorted(l))
                        result[k]=result.get(k,0)+y*num*coeff
        return {m:a for m,a in result.items() if a}
    def hmono(self,m):
        out={}
        for ds in self.deriv:
            for ax in (1,2,3):
                plus(out,self.diff(self.diff({m:1},ds,ax),ds,ax),-1)
        return reduce({v:F(c,4) for v,c in out.items()})
    def h(self,p):
        out={}
        for m,a in p.items():plus(out,self.hmono(m),a)
        return out
    def resolve(self,v,e):
        # Exact minimal Krylov dependence: solve R_e=(e-h)^(-1) on complement.
        if not v:return {}
        rows={}; kry=[]; cur=reduce(v);piv={}
        while True:
            d=cur.copy();lin={len(kry):F(1)}
            for k,(u,expr) in rows.items():
                c=d.get(k,0)
                if c:plus(d,u,-c);plus(lin,expr,-c)
            if not d:break
            k=min(d);a=d[k]
            rows[k]=({m:F(x,a) for m,x in d.items()},{i:F(x,a) for i,x in lin.items()})
            kry.append(cur);cur=self.h(cur)
        # P(h)v=0. If e is a root, remove (x-e) and project it out. 
        def divlin(cs,e):
            n=len(cs)-1; quo=[F(0)]*n
            h=cs[-1]
            for j in range(n-1,-1,-1):quo[j]=h;h=cs[j]+e*h
            return quo,h
        def evaluate(vec):
            o={}
            for c,k in zip(vec,kry):plus(o,k,c)
            return o
        pol=[lin.get(i,0) for i in range(len(kry)+1)]
        quo,rem=divlin(pol,e)
        if rem:
            out=evaluate([x/rem for x in quo])
            residual=plus(plus({},out,e),self.h(out),-1)
            require(residual==reduce(v),"inverse resolvent residual")
            return out
        qq,f=divlin(quo,e);require(f!=0,'repeated eigenvalue in minimal polynomial')
        naive=[x/f for x in qq]+[0]
        value=sum(x*e**i for i,x in enumerate(naive))
        out=evaluate([x-value*y/f for x,y in zip(naive,quo)])
        proj=evaluate([y/f for y in quo])
        rhs=plus(reduce(v),proj,-1)
        residual=plus(plus({},out,e),self.h(out),-1)
        require(residual==rhs and inner(out,proj)==0,"reduced-resolvent residual or gauge")
        return out
    def acts(self,v,e):
        v1=self.resolve(reduce(mult(self.W,v)),e)
        w1=reduce(mult(self.W,v1))
        unf=inner(w1,self.resolve(w1,e))
        return unf,w1,v1
    def amplitude(self):
        u={m:2*a for m,a in self.W.items()}
        require(self.h(u)=={m:3*a for m,a in u.items()},'one-face shell')
        cl=len(self.face)
        un,w,v=self.acts(u,3)
        # Folded anticommutator contracted with u. P=sum |2W_i><2W_i|.
        folded=F(0)
        for x in self.face:
            vi=self.resolve(reduce(mult(self.W,x)),3)
            folded+=4*inner(x,w)*inner(vi,v)
        z,w0,v0=self.acts({():1},0)
        vac=z-inner({():1},w0)*inner(v0,v0)
        return un-folded-cl*vac
if __name__=='__main__':
    imports=shapes();weights={};res=[]
    for key,multipl in sorted(imports.items(),key=lambda kv:(len(kv[0]),kv[0])):
        c=Cluster(key); amp=c.amplitude();weight=amp
        for cnt in range(1,len(key)):
            for xs in combinations(key,cnt):weight-=weights.get(canon(xs),0)
        weights[key]=weight;res.append([key,str(multipl),str(amp),str(weight)])
        print(len(key),key,'multiplicity',multipl,'weight',weight,flush=True,file=sys.stderr)
    coef=sum(m*weights[k] for k,m in imports.items())+F(cubeval()['scalar_coefficient_two_cubes'])
    print(json.dumps(dict(coefficient=str(coef),clusters=res),indent=2))
