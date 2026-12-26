"""Certified pressure bounds from a finite comparison plus an infinite tail."""
from math import lcm
from fractions import Fraction as Q
from gram import build,check,bases


def complement(G,V,S,degree=1):
    """Compute S - V G^(-1) V by rational elimination, using the top shells."""
    check(degree in (1,2),'polynomial raising degree')
    m=len(bases(4-degree))
    n=len(G)
    A=[g+v[m:] for g,v in zip(G,V)]+[v+s[m:] for v,s in zip(V[m:],S[m:])]
    for j in range(n):
        a=A[j][j]
        check(a>0,'independence')
        nonzero=[i for i in range(j+1,len(A)) if A[j][i]]
        for i in nonzero:
            t=A[j][i]/a
            for k in nonzero:
                if k>=i:
                    A[i][k]-=t*A[j][k]
    # Columns m..n-1 of V correspond to appended indices n..2*n-m-1.
    tail=[row[n:] for row in A[n:]]
    check(len(tail)==n-m,'Schur extraction')
    return [[tail[min(i,j)-m][max(i,j)-m] if i>=m and j>=m else Q()
             for j in range(n)] for i in range(n)]


def positive(A):
    """Lower-bound elimination. Round downward on the diagonal, then
    deduct one unit per off-diagonal entry in each row before proceeding.
    The discarded matrix is symmetric diagonally dominant nonnegative."""
    n=len(A)
    den=lcm(*(x.denominator for row in A for x in row))
    scale=den*(1<<50)
    B=[[int(x*scale) for x in row] for row in A]
    lo=B[0][0]
    for j in range(n):
        p=B[j][j]
        check(p>0,'nonpositive pivot at '+str(j))
        lo=min(lo,p)
        for i in range(j+1,n):
            v=B[j][i]
            for k in range(i,n):
                B[i][k]+=(-v*B[j][k])//p
            B[i][i]-=n-j-2
    return Q(lo,scale)


def up(v):
    return Q((v*10**8).__ceil__(),10**8)


def trial(beta):
    # One Haar variable tilted by exp(beta W), derivative/partition.
    term=Q(1)
    z=Q()
    y=Q()
    for j in range(12):
        z+=term
        y+=2*j*term/beta
        term*=beta**2/(4*(j+1)*(j+2))
    check(0<beta<=1,'exp tail')
    return (1-3*beta/4)*y/(z+2*term)


def main():
    print('orbit basis dimensions',*[len(bases(n)) for n in range(5)])
    G,K,V,S=build(4)
    R=complement(G,V,S)
    # Coupling and upper pressure -E(G_c) / (3L^3).
    rows=[('0.5','0.02538'),('0.75','0.06376'),('1','0.12444'),
          ('1.3','0.22570'),('1.45','0.28704'),('1.5','0.30931')]
    for cr,cu in rows:
        lam,q=Q(cr),Q(cu)
        delta=6*q
        t=Q(19,2)+delta-6*lam
        check(t>0,'tail kinetic gap')
        c=lam*lam/(4*t)
        A=[[k/4+delta*g-lam*v/2-c*r for g,k,v,r in zip(*block)]
           for block in zip(G,K,V,R)]
        p=positive(A)
        print('r',cr,'pressure <=',cu,'tail >=',t,'pivot >=',-up(-p))
    l=trial(Q(33,50))
    w=2*(Q('0.30931')-l)
    fisher=16*(w-l)
    print('at r=1: pressure >=',-up(-l),' <W> <=',up(w),'I <=',up(fisher))
    check(l>Q('.0818') and w<Q('.45502') and fisher<6,'reading')


if __name__=='__main__':
    main()
