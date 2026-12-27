"""Second proof for the oriented star. Use all-vertex integration by
parts, intrinsic gradients, explicit harmonic traces and a Gram witness.
The production computation is loaded only for the final comparison."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import factorial, isqrt, lcm
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'pressure'))
from audit import E, ADJ, MAPS, moment, energy


def verify(ok, where):
    if not ok:
        raise ArithmeticError(where)


# Preserve the ordered direction class of the first two legs as a set.
PERM = [p for p in MAPS if set(p[:2])=={0,1}]
J4 = {e:(7 if len({0,1}&set(e)) else 4) for e in ADJ}


@cache
def group(w):
    return sorted({tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in w)) for p in PERM})


def lap(w, i):
    # Into dot products of the other ends. No restriction to the sphere:
    # diagonals (j,j) represent |x_j|^2 until ALL six projections are done.
    stubs = [(a,k,b) for k,(a,b) in enumerate(w) if a==i]
    stubs += [(b,k,a) for k,(a,b) in enumerate(w) if b==i]
    for (_,p,a),(_,q,b) in combinations(stubs,2):
        if p==q:
            yield 8, w[:p]+w[p+1:]
        else:
            edges = [e for k,e in enumerate(w) if k!=p and k!=q]
            yield 2,tuple(sorted(edges+[tuple(sorted((a,b)))]))


def top(w):
    term = {w:Q(1)}
    for i in range(6):
        d = sum(i in p for p in w)
        acc = term.copy()
        for k in range(1,d//2+1):
            delta = defaultdict(Q)
            for m,x in term.items():
                for c,l in lap(m,i):
                    delta[l] += c*x
            term = delta
            u = Q((-1)**k*factorial(d-k), 4**k*factorial(k)*factorial(d))
            for m,x in term.items():
                acc[m] = acc.get(m,0)+u*x
        term = acc
    out = defaultdict(Q)
    for w,x in term.items():
        a = tuple(e for e in w if e[0]!=e[1])
        out[a] += x
    return out


def projection(a,ids):
    col = defaultdict(Q)
    for edge,c in J4.items():
        w = tuple(sorted(a+(edge,)))
        if len(w)<5:
            col[ids[w]] += Q(c,4)
        else:
            poly = top(w)
            verify(poly.pop(w)==1,'top monomial')
            for m,x in poly.items():
                col[ids[m]] -= Q(c,4)*x
    return [(i,x) for i,x in col.items() if x]


@cache
def potential(w):
    legs = tuple(i for i in range(6) if sum(i in p for p in w)%2)
    if legs not in J4:
        return Q()
    return moment(tuple(sorted(w+(legs,))))*J4[legs]/4


def square(w):
    return sum(c*potential(tuple(sorted(w+(e,)))) for e,c in J4.items())/4


def assemble():
    basis = [w for n in range(5) for w in combinations_with_replacement(E,n)
             if w==group(w)[0]]
    ids = {m:i for i,w in enumerate(basis) for m in group(w)}
    n = len(basis)
    cols = [projection(w,ids) for w in basis]
    print('group',len(PERM),'dimension',n,'projection entries',sum(map(len,cols)),flush=True)
    matrices = [[[Q()]*n for _ in range(n)] for _ in range(4)]
    for i,a in enumerate(basis):
        for j,b in enumerate(basis[:i+1]):
            p,q = (a,b) if len(group(a))>=len(group(b)) else (b,a)
            terms = group(q)
            words = [tuple(sorted(p+h)) for h in terms]
            values = [sum(func(w) for w in words) for func in (moment,potential,square)]
            values.append(sum(energy(p,h) for h in terms))
            for M,x in zip(matrices,values):
                M[i][j]=M[j][i]=x/len(terms)
    G,J,S,K=matrices
    q=Q('0.31276')
    d=Q(19,2)+6*q-Q(8*7+4*4,8)
    H=[[Q()]*n for _ in range(n)]
    for i in range(n):
        for j,col in enumerate(cols):
            verify(sum(G[i][l]*x for l,x in col)==J[i][j],'low projection')
            r=S[i][j]-sum(J[i][l]*x for l,x in col)
            H[i][j]=(K[i][j]-r/d)/4+6*q*G[i][j]-J[i][j]/2
            if j<i:
                verify(H[i][j]==H[j][i],'symmetry')
    print('normal equations',n*n,'tail',d,flush=True)
    return H


def witness(H):
    # Construct a lower triangular factor for a small downward shift. The
    # test uses only the integer residual of the ORIGINAL unshifted form.
    n=len(H)
    den=lcm(*(x.denominator for r in H for x in r))
    scale=den*(1<<64)
    W=[[int(scale**2*x) for x in r[::-1]] for r in H[::-1]]
    rows=[]
    for j in range(n):
        v=[]
        for k,row in enumerate(rows):
            z=W[j][k]-sum(a*b for a,b in zip(v,row))
            v.append(z//row[k])
        t=W[j][j]-sum(x*x for x in v)-scale**2//10**13
        verify(t>0,'factor pivot')
        rows.append(v+[isqrt(t)])
    residual=[W[j][j]-sum(x*x for x in r) for j,r in enumerate(rows)]
    for j,r in enumerate(rows):
        for i,s in enumerate(rows[:j]):
            off=abs(W[j][i]-sum(a*b for a,b in zip(r,s)))
            residual[i]-=off
            residual[j]-=off
    verify(min(residual)>0,'strict diagonal dominance')
    print('Gram residual minimum diagonal surplus times 10^15, floor',
          min(residual)*10**15//scale**2,flush=True)


if __name__=='__main__':
    H=assemble()
    witness(H)
    from star import assemble as production, pencil
    _,M=pencil(production(),Q(7,4),Q('0.31276'))
    verify(H==M, 'last comparison')
    print('matched oriented Schur entries',len(H)**2)
