"""Check the static coefficients by the wave-function equation and weighted Laplacian.

The geometry, pinned trace conventions and Haar contraction library are shared.
This verifier does not generate log coefficients from the nonlinear equation.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from functools import lru_cache
from math import prod as multiply
from field_series import (Layer, directed_response, make_source, edges, signature,
                          gradient, lam, Haar, inner, add, check, contractions,
                          spectral, scaled, plus, prod, remove_constant, op)
from plane import perimeter


def times(a,b):
    z={}
    for m,u in a.items():
        for n,v in b.items():
            add(z,{tuple(sorted(m+n)):u*v})
    return z


@lru_cache(40000)
def invert(m):
    # h^{-1} Pi m in ordinary monomials, including the mean subtraction.
    if not m:
        return {}
    z={m:Q(1)}
    add(z,{():-Haar(m)})
    for n,c in contractions(m).items():
        add(z,invert(n),-c)
    return scaled(z,Q(4,lam(m)))


def inverse(a):
    z={}
    for m,c in a.items():
        add(z,invert(m),c)
    return z


def as_spectral(a):
    out={}
    for p,x in a.items():
        add(out,spectral(p),x)
    return remove_constant(out)


@lru_cache(50000)
def wave(pair):
    if len(pair)==1:
        return invert(pair[0])
    rhs={}
    for k,m in enumerate(pair):
        if k and pair[k-1]==m:
            continue
        rest=pair[:k]+pair[k+1:]
        add(rhs,times({m:Q(1)},wave(rest)))
        if len(pair)==3:
            a,b=rest
            e=-sum((x*Haar(t) for t,x in times({a:Q(1)},wave((b,))).items()),Q())
            if a!=b:
                e-=sum((x*Haar(t) for t,x in times({b:Q(1)},wave((a,))).items()),Q())
            add(rhs,wave((m,)),e)
    return inverse(rhs)


def logarithm(seq):
    out=wave(seq).copy()
    for k,m in enumerate(seq):
        if k and seq[k-1]==m:
            continue
        other=seq[:k]+seq[k+1:]
        add(out,times(wave((m,)),wave(other)),-Q(1,2) if len(seq)==2 else -1)
        if len(seq)==3:
            a,b=other
            mult=1 if a==b else 2
            add(out,times(wave((m,)),times(wave((a,)),wave((b,)))),Q(mult,3))
    return out


def orders(faces,level,keep=None,X=frozenset(),pin=None):
    out={}
    adj=defaultdict(set)
    for p in faces:
        for e in edges(p):
            adj[e].add(p)
    used=set()
    for p in faces:
        nbr={q for e in edges(p) for q in adj[e]}
        seqs=((p,q) for q in nbr) if level==2 else ((p,q,r) for q,r in combinations_with_replacement(nbr,2))
        for seq in seqs:
            if pin is not None and not any(edges(m)&pin for m in seq):
                continue
            seq=tuple(sorted(seq))
            if seq in used:
                continue
            used.add(seq)
            if keep is not None:
                s=frozenset()
                for m in seq:
                    s=s^signature(m)
                if s-X not in keep:
                    continue
            add(out,logarithm(seq),multiply(faces[t] for t in seq))
    return as_spectral(out)


def equal(a,b,label):
    z=plus(a,scaled(b,-1))
    check(inner(z,z)==0,label)


def direct(L,v,norm,record,values,alpha):
    f,y,phi1,H1=(record[j] for j in ('f','y','phi1','H1'))
    G1=record['G1']
    F2=orders(L.full,2)
    phi2=remove_constant(L.restrict(F2))
    H2=orders(L.pinned,2,keep=record['keep'])
    equal(phi2,record['phi2'],'backward second')
    equal(H2,record['H2'],'forward second')
    G2=L.restrict(F2,v)
    equal(G2,record['G2'],'source second')
    # Check only the pairing actually used, at the third order.
    G3=L.restrict(orders(L.full,3,record['sig'],L.X,v.keys()),v)
    equal(G3,record['G3'],'source third')
    p1=plus(phi1,H1)
    p2=plus(phi2,H2)
    d1=plus(H1,scaled(phi1,-1))
    d2=plus(H2,scaled(phi2,-1))
    lap=lambda x:op(x,lambda t:-t)
    # Work with unnormalized q; subtract the second-order denominator at the end.
    q2=plus(p2,scaled(prod(p1,p1,record['keep']),Q(1,2)))
    A1=lap(f)
    A2=plus(lap(y),gradient(p1,f))
    A3=plus(gradient(p1,y,record['sig']),gradient(p2,f,record['sig']))
    def component(g,t,extra):
        return plus(scaled(g,-1),op(t,lambda z:Q(z,2)-alpha),scaled(extra,-1))
    B1=component(G1,f,{})
    B2=component(G2,y,gradient(phi1,f))
    B3=component(G3,{},plus(gradient(phi1,y,record['sig']),gradient(phi2,f,record['sig'])))
    gg=gradient(f,f)
    hh=gradient(f,y)
    dd1=lap(d1)
    dd2=plus(lap(d2),gradient(p1,d1,record['keep']))
    p1A1=prod(p1,A1)
    p1B1=prod(p1,B1)
    p1dd1=prod(p1,dd1,record['keep'])
    j2=inner(A1,B1)
    j3=inner(A1,B2)+inner(A2,B1)+inner(p1A1,B1)-inner(gg,dd1)/4
    j4=inner(A3,B1)+inner(A2,B2)+inner(A1,B3)+inner(A2,p1B1)+inner(p1A1,B2)
    j4+=inner(q2,prod(A1,B1))-q2.get((),Q())*j2
    j4-=(inner(gg,dd2)+inner(gg,p1dd1)+2*inner(hh,dd1))/4
    check((j2/norm,j3/norm,(j4+record['av'])/norm)==values,'weighted Laplacian')


def compare(n,signs,probe,bc,depth,alpha=Q(3,2)):
    L=Layer(n,signs,bc,depth)
    v,norm=make_source(L,probe)
    record={}
    ans=directed_response(L,v,norm,record=record,alpha=alpha)
    direct(L,v,norm,record,ans,alpha)
    if alpha==Q(3,2) and signs=='alternating' and bc=='flat':
        diag,e=perimeter(n,n)
        a=[v.get(t,0)*L.tips[t] for t in L.order]
        s=sum(diag[k]*x*x+2*e[k]*x*a[(k+1)%len(a)] for k,x in enumerate(a))
        check(s/norm==ans[1],'perimeter sum')
    print(n,signs,probe,bc,depth,alpha,*ans,'OK',flush=True)


CASES=[(3,'alternating',p,'flat',2) for p in ['one','pair','corner','all','cycle3']]+[
       (3,'flat','pair','flat',2),(3,'flat','cycle3','flat',2),(3,'alternating','all','flux',2),
       (3,'alternating','one','flat',1),(4,'alternating','corner','flat',2),
       (3,'alternating','cycle3','flat',2,Q(1)),(3,'flat','all','flat',2,Q(2))]


if __name__=='__main__':
    for args in CASES:
        compare(*args)
