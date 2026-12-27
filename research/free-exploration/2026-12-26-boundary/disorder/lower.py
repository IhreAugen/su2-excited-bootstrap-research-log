"""Uniform deletion cost by oriented six-link stars. Exact Schur complement."""
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'membrane'))
import star

# x weights the eight bonds meeting the first pair, y the other four.
CASES=[(1,0,Q('0.060626')),(0,1,Q('0.02835'))]


def forms(degree=3):
    basis=star.basis(degree)
    pos={v:i for i,w in enumerate(basis) for v in star.orbit(w)}
    n=len(basis)
    moments=[[[Q()]*n for _ in range(n)] for k in range(6)]
    for i,u in enumerate(basis):
        for j,v in enumerate(basis[:i+1]):
            a,b=(u,v) if len(star.orbit(u))>=len(star.orbit(v)) else (v,u)
            cols=[star.moments(star.joined(a,p)) for p in star.orbit(b)]
            for M,col in zip(moments,zip(*cols)):
                M[i][j]=M[j][i]=sum(col)/len(col)
    G=moments[0]
    K=[]
    for v in basis:
        terms=star.laplacian(v)
        K.append([sum(d*G[pos[w]][j] for w,d in terms.items()) for j in range(n)])
    star.check(K==list(map(list,zip(*K))),'kinetic')
    return (K,*moments)


def matrix(data,x,y,q):
    K,G,U,V,A,B,C=data
    n=len(K)
    d=7+6*q-4*x-2*y
    star.check(d>0 and n==103,'tail')
    J=[[x*v+y*u for u,v in zip(*r)] for r in zip(U,V)]
    S=[[y*y*a+x*y*b+x*x*c for a,b,c in zip(*r)] for r in zip(A,B,C)]
    # Gram form of [basis, J*basis]. Only its lower-right Schur complement
    # S-J inv(G) J is subtracted, with coefficient 1/(4d).
    ext=[g+j for g,j in zip(G,J)]+[j+s for j,s in zip(J,S)]
    for i in range(n):
        star.check(ext[i][i]>0,'Gram pivot')
        support=[j for j in range(i+1,2*n) if ext[i][j]]
        for j in support:
            slope=ext[i][j]/ext[i][i]
            for k in support:
                if k>=j:ext[j][k]-=slope*ext[i][k]
    R=[[ext[n+min(i,j)][n+max(i,j)] for j in range(n)] for i in range(n)]
    star.check(not any(any(row) for row in R[:len(star.basis(2))]),'interior residual')
    return [[k/4+6*q*g-w/2-r/(4*d) for k,g,w,r in zip(*line)]
            for line in zip(K,G,J,R)]


if __name__=='__main__':
    data=forms()
    p=Q('0.08185266')
    print('column counts',*[len(star.basis(i)) for i in range(4)])
    for x,y,q in CASES:
        H=matrix(data,x,y,q)
        lower=star.positive(H)
        cost=3*(p-q)/(3-2*x-y)
        star.check(cost>Q('0.06367'),'pressure')
        print('weights',x,y,'q',q,'tail',7+6*q-4*x-2*y,
              'pivot floor x 10^10',int(lower*10**10),'loss',cost,'=',float(cost))
    star.check(p-6*Q(1,100000)>Q('0.08179'),'thermodynamic loss')
    print('all removed',p,'large torus loss',p-6*Q(1,100000))
