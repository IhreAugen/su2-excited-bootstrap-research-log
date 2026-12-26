"""Second assembly by all-site integration by parts and the intrinsic form.

The comparison with the production matrices happens only after assembly.
"""
import itertools as it
from functools import cache
from math import lcm
from fractions import Fraction as Q


def pairs(n):
    return list(it.combinations(range(n),2))


SITES=list(range(6))
E=pairs(6)
ADJ=[e for e in E if e[0]//2!=e[1]//2]
MAPS=[g for g in it.permutations(SITES) if all((g[i]^g[i+1])==1 for i in range(0,6,2))]


@cache
def group(w):
    return sorted({tuple(sorted(tuple(sorted((p[i],p[j]))) for i,j in w)) for p in MAPS})


def basis():
    out=[]
    for i in range(5):
        for w in it.combinations_with_replacement(E,i):
            if group(w)[0]==w:
                out.append(w)
    return out


def reduce_two(u,v):
    # Cartesian vectors on the two other ends; their contraction on S^3.
    if u==v:
        return 2,()
    x,y=u
    i,j=v
    if x==i or x==j or y==i or y==j:
        return 1,(tuple(sorted(set(u)^set(v))),)
    return 0,()


@cache
def moment(w):
    if not w:return Q(1)
    d=[sum(i in p for p in w) for i in SITES]
    if any(x%2 for x in d):
        return Q()
    n=sum(x*(x+2) for x in d)
    value=Q()
    for i,j in pairs(len(w)):
        k,other=reduce_two(w[i],w[j])
        if k:
            rest=w[:i]+w[i+1:j]+w[j+1:]
            value+=2*k*moment(tuple(sorted(other+rest)))
    return value/n


@cache
def magnetic(w,n):
    if not n:return moment(w)
    odd=tuple(i for i in SITES if sum(i in e for e in w)%2)
    if n==1:
        if odd in ADJ:
            return moment(tuple(sorted(w+(odd,))))
        return Q()
    if len(odd)>2*n:
        return Q()
    return sum(magnetic(tuple(sorted(w+(p,))),n-1) for p in ADJ)


def energy(a,b):
    # Integral of the scalar product of two intrinsic gradients.
    r=Q()
    w=tuple(sorted(a+b))
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            k,x=reduce_two(u,v)
            if k:
                r+=k*(moment(tuple(sorted(a[:i]+a[i+1:]+b[:j]+b[j+1:]+x)))-moment(w))
    return r


def independent():
    B=basis()
    cells={}
    for i,a in enumerate(B):
        for j,b in enumerate(B[:i+1]):
            p,q=(a,b) if len(group(a))>=len(group(b)) else (b,a)
            D=group(q)
            words=[tuple(sorted(p+h)) for h in D]
            z=[sum(magnetic(w,n) for w in words)/len(D) for n in range(3)]
            h=sum(energy(p,t) for t in D)/len(D)
            cells[i,j]=(z[0],h,z[1],z[2])
    return B,cells


def exact_ldl(A):
    """Bareiss on a single integer scale, with no rounding."""
    m=len(A)
    d=lcm(*(x.denominator for row in A for x in row))
    B=[[int(d*x) for x in row] for row in A]
    prev=1
    for j in range(m):
        p=B[j][j]
        if p<=0:
            raise ArithmeticError(('nonpositive minor',j))
        for i in range(j+1,m):
            u=B[j][i]
            for k in range(i,m):
                x,r=divmod(p*B[i][k]-u*B[j][k],prev)
                if r:
                    raise ArithmeticError('Bareiss remainder')
                B[i][k]=x
        prev=p
    print('positive exact minors',m,'scaled determinant bits',prev.bit_length())


def check():
    basis1,cells=independent()
    from gram import build,bases
    from verify import complement
    if [tuple(E[i] for i in m) for m in bases(4)]!=basis1:
        raise ArithmeticError('basis')
    G,K,V,S=build(4)
    for (i,j),x in cells.items():
        if tuple(A[i][j] for A in (G,K,V,S))!=x:
            raise ArithmeticError('matrix element')
    print('orbit actions',len(MAPS),'matched lower triangles',len(cells)*4)
    # Solve the full normal equations before comparison with the small Schur extraction.
    from quadratic_audit import independent_residual
    R=independent_residual(G,V,S)
    if R!=complement(G,V,S):
        raise ArithmeticError('residual extraction')
    print('full rational Schur comparison',len(G)**2,'entries')
    # Cross-check the two principal parameters by exact Bareiss elimination.
    for lam,q in [(Q(1),Q('0.12444')),(Q(3,2),Q('0.30931'))]:
        den=38+24*(q-lam)
        exact_ldl([[t/4+6*q*h-lam*u/2-lam*lam*r/den
                   for h,t,u,r in zip(*row)] for row in zip(G,K,V,R)])


if __name__=='__main__':
    check()
