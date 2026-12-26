"""Local star comparison with an additional positive quadratic face coupling."""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from gram import build,bases,orbit,parity,joined,with_V,haar_even,BONDS,BOND_MASK,check
from verify import positive,up,trial,complement


@cache
def squared(m):
    return sum(haar_even(joined(m,(k,k))) for k in BONDS)


@cache
def fourth(m):
    return sum((1 if i==j else 2)*haar_even(joined(m,(i,i,j,j)))
               for i,j in combinations_with_replacement(BONDS,2))


def extra_moments(n=4):
    """Matrices of Q=sum(x_i.x_j)^2, V Q and Q^2."""
    basis=bases(n)
    empty=lambda:[[Q() for _ in basis] for _ in basis]
    S,T,U=empty(),empty(),empty()
    for i,m in enumerate(basis):
        for j,k in enumerate(basis[:i+1]):
            x,y=(m,k) if len(orbit(m))>len(orbit(k)) else (k,m)
            cases=Counter()
            for r in orbit(y):
                a=joined(x,r)
                p=parity(a)
                if p==0:
                    cases[0,orbit(a)[0]]+=1
                elif p in BOND_MASK:
                    cases[1,orbit(joined(a,(BOND_MASK[p],)))[0]]+=1
            for (tag,z),count in cases.items():
                t=Q(count,len(orbit(y)))
                if tag:
                    T[i][j]+=squared(z)*t
                else:
                    S[i][j]+=squared(z)*t
                    U[i][j]+=fourth(z)*t
            S[j][i],T[j][i],U[j][i]=S[i][j],T[i][j],U[i][j]
    check(S[0][0]==3 and T[0][0]==0 and U[0][0]==Q(39,4),'constant mode')
    return S,T,U


def combine(A,B,r,s):
    return [[r*a+s*b for a,b in zip(x,y)] for x,y in zip(A,B)]


def block(mats,r,s,q):
    G,K,V,R,W,T,U=mats
    J=combine(V,W,r,s)
    J2=combine(combine(R,T,r*r,2*r*s),U,1,s*s)
    t=Q(19,2)+6*q-6*(r+s)
    check(t>0 and min(r,s)>=0,'tail and sign')
    rem=complement(G,J,J2,degree=2)
    A=combine(combine(K,G,Q(1,4),6*q),combine(J,rem,Q(1,2),1/(4*t)),1,-1)
    return A,t


def search(mats):
    import numpy as np
    import scipy.linalg as la
    G,K,V,R,W,T,U=[np.array(a,float) for a in mats]
    c=la.cholesky(G,lower=True)
    def norm(a):
        b=la.solve_triangular(c,a,lower=True)
        b=la.solve_triangular(c,b.T,lower=True)
        return (b+b.T)/2
    K,V,R,W,T,U=map(norm,(K,V,R,W,T,U))
    def trial_bound(r,s):
        lam=V*r+W*s
        sigma=R*r*r+T*2*s*r+U*s*s-lam@lam
        m=K/4-lam/2
        q0,q1=max(0,r+s-19/12),4
        for _ in range(30):
            q=(q0+q1)/2
            gap=9.5+6*(q-r-s)
            lo=la.eigvalsh(m-sigma/(4*gap),subset_by_index=(0,0))[0]
            if lo>-6*q:
                q1=q
            else:
                q0=q
        return q1
    from scipy.optimize import minimize
    for weight in (0.,.5,1.):
        def objective(x):
            s,w=x
            q=trial_bound(1+s*weight*(1-2*w),s)
            return (q-.08185266)/s+weight*w*w
        result=minimize(objective,[.55,.40],method='Nelder-Mead',bounds=((.2,.85),(.15,.55)))
        print('opt for z +',weight,'* (w-w^2)',result.x,result.fun,flush=True)
    for s in (.2,.3,.4,.5,.55,.6,.65,.7,.75,.8,.85,.9,1.):
        q=trial_bound(1.,s)
        print(s,q,(q-.08185266)/s,flush=True)


def main():
    import sys
    mats=(*build(4),*extra_moments())
    if '--search' in sys.argv:
        search(mats)
        return
    lower=trial(Q(33,50))
    for ca,cb,cq in [('1','.66','.32802'),('1.07','.57','.32491')]:
        r,s,q=map(Q,(ca,cb,cq))
        print('r s q',r,s,q,flush=True)
        A,t=block(mats,r,s,q)
        p=positive(A)
        check(p>0,'Schur certificate')
        y=(1-(r-1)/s)/2
        print('tail',t,'pivot >=',-up(-p),'z + ((r-1)/s)*w <=',up((q-lower)/s),
              'z + w - w^2 <=',up((q-lower)/s+y*y))


if __name__=='__main__':
    main()
