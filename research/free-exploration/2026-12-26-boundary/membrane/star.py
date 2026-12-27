"""Oriented pressure on the 6-leg star. Reuse Haar pair contractions only."""
from functools import cache
from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'pressure'))
from gram import (EDGES, OCT, BONDS, BOND_MASK, haar_even, joined, parity,
                  laplacian, check, combinations_with_replacement)
from verify import positive


# Two normal legs are 0 and 1, which have pair index 0.
GROUP = tuple(p for p in OCT if p[0]==0)
X = frozenset(k for k in BONDS if EDGES[k][0] < 2)
check(len(GROUP)==16 and len(X)==8, 'oriented stabilizer')


@cache
def orbit(m):
    return sorted({tuple(sorted(p[k] for k in m)) for p in GROUP})


def basis(degree):
    out = []
    for i in range(degree+1):
        seen = set()
        for m in combinations_with_replacement(range(15), i):
            if m not in seen:
                seen.update(orbit(m))
                out.append(m)
    return out


def moments(m):
    # Integral of m, m*(x Vx + Vy), and m*(x Vx + Vy)^2,
    # each in increasing powers of x. For the last insertion its parity
    # is already determined by every preceding factor.
    p = parity(m)
    z = [Q()]*6
    if not p:
        z[0] = haar_even(m)
    if p in BOND_MASK:
        e = BOND_MASK[p]
        z[1+(e in X)] = haar_even(joined(m, (e,)))
    for e in BONDS:
        f = BOND_MASK.get(p ^ parity((e,)))
        if f is not None and f>=e:
            z[3+(e in X)+(f in X)] += (1+(e<f))*haar_even(joined(m, (e,f)))
    return z


def assemble():
    B = basis(4)
    ids = {m:i for i,w in enumerate(B) for m in orbit(w)}
    n = len(B)
    zeromat = lambda:[[Q()]*n for _ in range(n)]
    M = [zeromat() for _ in range(6)]
    for i,a in enumerate(B):
        for j,b in enumerate(B[:i+1]):
            x,y = (a,b) if len(orbit(a))>=len(orbit(b)) else (b,a)
            block = [moments(joined(x,z)) for z in orbit(y)]
            for A,row in zip(M,zip(*block)):
                A[i][j] = A[j][i] = sum(row)/len(row)
    G = M[0]
    K = zeromat()
    for i,a in enumerate(B):
        t = laplacian(a)
        for j in range(n):
            K[i][j] = sum(c*G[ids[m]][j] for m,c in t.items())
            if j<i:
                check(K[i][j]==K[j][i], 'self-adjoint kinetic form')
    check([a[0][0] for a in M]==[1,0,0,1,0,2], 'constant modes')
    return (K,*M)


def pencil(mats, a, q):
    # The pressure entry is q per link, hence the star shift is 6q.
    K,G,U,V,A,B,C = mats
    t = Q(19,2)+6*q-4*a-2
    check(t>0, 'tail')
    J = [[u+a*v for u,v in zip(x,y)] for x,y in zip(U,V)]
    S = [[x+a*(y+a*z) for x,y,z in zip(*r)] for r in zip(A,B,C)]
    # Direct Schur elimination of the Gram form in this basis.  Only
    # the last shell contributes to the residual.
    m,n = len(basis(3)), len(G)
    H = [g+v[m:] for g,v in zip(G,J)]+[v+s[m:] for v,s in zip(J[m:],S[m:])]
    for i in range(n):
        check(H[i][i]>0,'rank')
        nz = [j for j in range(i+1,len(H)) if H[i][j]]
        for j in nz:
            ratio=H[i][j]/H[i][i]
            for k in nz:
                if k>=j:
                    H[j][k] -= ratio*H[i][k]
    out = [[k/4+6*q*g-v/2 for k,g,v in zip(*z)] for z in zip(K,G,J)]
    for i in range(m,n):
        for j in range(i,n):
            out[i][j] -= H[n+i-m][n+j-m]/(4*t)
            out[j][i] = out[i][j]
    return t,out


if __name__=='__main__':
    a, q = Q(7,4), Q(31276,100000)
    print('oriented orbit dimensions', *[len(basis(i)) for i in range(5)])
    t,H = pencil(assemble(), a, q)
    p = positive(H)
    print('coefficient', a, 'star pressure per link <=', q, 'tail >=', t)
    print('rounded elimination: positive pivot floor times 10^10', int(p*10**10))
    w = 3*(q-Q(8185266,10**8))/(2*(a-1))
    print('magnetic ceiling before excitation', w)
