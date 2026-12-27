"""Six-site star with one, two, or three distinguished kinetic directions."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'membrane'))
from star import basis,orbit,assemble
from gram import EDGES,degrees,reduced,check
from verify import positive


def free_floor(num,b):
    # Successive costs for adding one degree on each leg.
    increments = [(b if i//2<num else 1)*Q(2*n+3,4)
                  for i in range(6) for n in range(10)]
    return sum(sorted(increments)[:10])


def x_part(w):
    # 4 times the kinetic Casimir, on just the first pair of legs.
    shift = Counter({w:sum(z*(z+2) for z in degrees(w)[:2])})
    for i,j in combinations(range(len(w)),2):
        for v in EDGES[w[i]]:
            if v<2 and v in EDGES[w[j]]:
                shift[reduced(w,i,j,v)]-=2
    return shift


def build():
    K,G,U,V,A,B,C=assemble()
    basis4=basis(4)
    index={mon:i for i,w in enumerate(basis4) for mon in orbit(w)}
    Kx=[]
    for i,w in enumerate(basis4):
        p=x_part(w)
        row=[sum((c*G[index[t]][j] for t,c in p.items()),Q()) for j in range(len(G))]
        check(all(row[j]==Kx[j][i] for j in range(i)),'directional kinetic')
        Kx.append(row)
    def rows(*mats):
        return [[sum(v) for v in zip(*z)] for z in zip(*mats)]
    Ky=[[x-y for x,y in zip(*r)] for r in zip(K,Kx)]
    return Kx,Ky,G,rows(U,V),rows(A,B,C)


def remainder(G,V,S):
    # Projection of V on the degree-eight space. Do not use the
    # isotropic cut index 44: here the penultimate shell ends at 103.
    n=len(G)
    m=len(basis(3))
    H=[g+v[m:] for g,v in zip(G,V)]+[v+s[m:] for v,s in zip(V[m:],S[m:])]
    for i in range(n):
        check(H[i][i]>0,'rank')
        nz=[j for j in range(i+1,len(H)) if H[i][j]]
        for j in nz:
            a=H[i][j]/H[i][i]
            for k in nz:
                if k>=j:
                    H[j][k]-=a*H[i][k]
    return [[H[n+min(i,j)-m][n+max(i,j)-m] if min(i,j)>=m else Q()
             for j in range(n)] for i in range(n)]


def form(X,Y,G,V,R,u,b,q):
    d=free_floor(u,b)+6*q-6
    check(d>0,'high shell')
    sx=1 if u==2 else b
    sy=1 if u==1 else b
    M=[[(sx*x+sy*y-r/d)/4+6*q*g-v/2
        for x,y,g,v,r in zip(*row)] for row in zip(X,Y,G,V,R)]
    return d,M


PARAMETERS = [(1,Q(2,5),Q('0.17557')),
              (1,Q(21,40),Q('0.15976')),
              (2,Q(21,40),Q('0.21266')),
              (3,Q(21,40),Q('0.30737'))]


if __name__=='__main__':
    X,Y,G,V,S=build()
    R=remainder(G,V,S)
    print('basis low and next to top',len(G),len(basis(3)))
    for u,b,q in PARAMETERS:
        d,H=form(X,Y,G,V,R,u,b,q)
        p=positive(H)
        c=3*(q-Q('0.08185266'))/u
        print('axes',u,'rate',b,'pressure',q,'free',free_floor(u,b),'tail',
              d,'pivot floor * 10^12',int(10**12*p),'cost/edge',c,flush=True)
