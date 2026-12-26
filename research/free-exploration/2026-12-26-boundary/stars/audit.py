"""Separate checks of the frame witness, geometry and covariance formula.

The Haar moments here use conditional Gram integration, and the numerical
eigenproblem uses an orthogonalized variational section, with no coefficients
from triangle.json, triangle.py or a Markov-chain run in the assembly.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb

from triangle_check import check, moment


@cache
def haar(n):
    return Q(0) if n%2 else Q(comb(n,n//2),2**n*(n//2+1))


@cache
def factor(a,b):
    return sum((-1)**j * comb(b,j)*haar(a+2*j) for j in range(b+1))


@cache
def gram(a,b,c):
    # Given x.y, x.z the third dot is a shifted, rescaled uniform.
    return sum(Q(comb(c,2*j),2*j+1)*factor(a+c-2*j,j)*factor(b+c-2*j,j)
               for j in range(c//2+1))


def geometry():
    zero=(0,0,0)
    def plus(a,b):
        return tuple(x+y for x,y in zip(a,b))
    dirs=[tuple(sign*int(x==i) for x in range(3)) for i in range(3) for sign in (1,-1)]
    def faces(v):
        for a,b in combinations(dirs,2):
            w=plus(plus(v,a),b)
            if w!=v:
                yield w,(plus(v,a),plus(v,b))
    adj=dict(faces(zero))
    check(len(adj)==12,'one neighbor per face')
    for nbr in adj:
        targets=defaultdict(list)
        for v in (zero,nbr):
            for u,e in faces(v):
                if u not in (zero,nbr):
                    targets[u].append(frozenset(e))
        sizes=[len(t) for t in targets.values()]
        check(max(sizes)==2 and sizes.count(2)==4 and sum(sizes)==22,'common stars')
        check(all(len(t)==len(set(t)) for t in targets.values()),'no duplicate relation')
        check(adj[nbr] in (dict(faces(nbr))[zero],dict(faces(nbr))[zero][::-1]),'contraction')
    print('black-vertex geometry: 12 neighbors, pair has 22 fields from 18 stars, no cycle')


def frame():
    ed=[(i,j) for i in range(3) for j in range(3) if i!=j]
    for p in ed:
        row=[sum(x==y for x,y in zip(p,q)) for q in ed]
        check([row.count(x) for x in range(3)]==[3,2,1],'six-channel Gram')
    check((1+Q(3,10))*(Q(1,2)+Q(3,10))>1,'Schur lower')
    for n,goal in enumerate([1,0,Q(3,4),Q(3,8),Q(3,2)]):
        v=sum(comb(n,a)*comb(n-a,b)*gram(a,b,n-a-b)
              for a in range(n+1) for b in range(n-a+1))
        check(v==goal,'triangle scalar block')


def variational(order):
    import numpy as np
    from scipy.linalg import eigh
    # Dot variables ordered by omitted index. Basis t^x and q_i t^x.
    keys=[t for t in product(range(order+1),repeat=3) if sum(t)<=order]
    # For vector columns use a flattened set of 3*len(keys) equivariants.
    def integral(t):
        return float(gram(*sorted(t,reverse=True)))
    def up(t,i,k):
        return tuple(x+(k if a==i else 0) for a,x in enumerate(t))
    @cache
    def form(t,i,j):
        return integral(t if i==j else up(t,3-i-j,1))
    @cache
    def potential(t,i,j):
        return -sum(form(up(t,k,1),i,j) for k in range(3))
    def matrix(vector):
        basis=[(x,i) for x in keys for i in (range(3) if vector else [-1])]
        n=len(basis)
        m,h=np.zeros((n,n)),np.zeros((n,n))
        for a,(x,i) in enumerate(basis):
            for b,(y,j) in enumerate(basis[:a+1]):
                t=tuple(u+v for u,v in zip(x,y))
                g=form(t,i,j)
                # Dirichlet integral, contractions of one gradient on each factor.
                z=potential(t,i,j)+.75*(i==j and i>=0)*g
                for s in range(3):
                    for k in range(3):
                        if x[s] and y[k]:
                            w=up(up(t,s,-1),k,-1)
                            corr=2*(form(w,i,j)-g) if s==k else form(up(w,3-s-k,1),i,j)-g
                            z+=.25*x[s]*y[k]*corr
                    if i>=0 and x[s] and j!=s:
                        z+=.25*x[s]*(form(up(t,s,-1),i,3-j-s)-g)
                    if j>=0 and y[s] and i!=s:
                        z+=.25*y[s]*(form(up(t,s,-1),3-i-s,j)-g)
                h[a,b]=h[b,a]=z
                m[a,b]=m[b,a]=g
        return m,h
    g,h=matrix(False)
    e,u=eigh(h,g)
    G,H=matrix(True)
    z,o=eigh(H,G)
    w=[(o.T@G@np.kron(u[:,0],s))**2/np.dot(s,s) for s in ([1,1,1],[1,-1,0])]
    d=z[:,None]+z[None,:]-2*e[0]
    st,sa,aa=w[0]@(1/d)@w[0],w[0]@(1/d)@w[1],w[1]@(1/d)@w[1]
    quotient=(6*st+3*aa)/(st+4*sa+4*aa)
    print('Ritz',order,'ground %.11f'%e[0],'integrals %.10f %.10f %.10f'%(st,sa,aa),
          'ratio %.10f'%quotient)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--numerical',action='store_true')
    args=ap.parse_args()
    geometry()
    n=0
    for a in range(29):
        for b in range(29-a):
            for c in range(29-a-b):
                check(gram(a,b,c)==moment(a,b,c),'Haar')
                n+=1
    print('conditional Gram integration vs SU(2) characters',n,'through degree 28')
    frame()
    if args.numerical:
        for d in (3,4,5,6,7):
            variational(d)
