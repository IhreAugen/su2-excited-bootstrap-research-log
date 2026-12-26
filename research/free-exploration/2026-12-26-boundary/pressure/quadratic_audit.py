"""Second integration of Q, VQ, Q^2. Exact positivity using a full rational solve."""
from collections import Counter
from functools import cache
from fractions import Fraction as F
from itertools import combinations_with_replacement
from audit import E,ADJ,group,basis,moment,exact_ldl


@cache
def fourth(p):
    def q(r):
        return moment(tuple(sorted(p+r)))
    return sum(q((a,a)) for a in ADJ),sum(
               (1 if a==b else 2)*q((a,a,b,b)) for a,b in combinations_with_replacement(ADJ,2))


@cache
def second(p):
    return sum(moment(tuple(sorted(p+(a,a)))) for a in ADJ)


def alternate():
    B=basis()
    out={}
    for i,p in enumerate(B):
        for j,q in enumerate(B[:i+1]):
            r,s=(p,q) if len(group(p))>=len(group(q)) else (q,p)
            acc=Counter()
            for t in group(s):
                m=tuple(sorted(r+t))
                remain=tuple(j for j in range(6) if sum(j in e for e in m)%2)
                if not remain:
                    acc[0,group(m)[0]]+=1
                elif remain in ADJ:
                    acc[1,group(m+(remain,))[0]]+=1
            a,b,c=F(),F(),F()
            for (power,m),n in acc.items():
                if power:
                    b+=second(m)*n
                else:
                    u,v=fourth(m)
                    a+=u*n
                    c+=v*n
            out[i,j]=tuple(x/len(group(s)) for x in (a,b,c))
    return out


def independent_residual(G,A,T):
    # Solve G X = A using full row operations on the augmented matrix.
    n=len(G)
    M=[x+y for x,y in zip(G,A)]
    for k in range(n):
        if M[k][k]<=0:
            raise ArithmeticError('Gram pivot')
        M[k]=[v/M[k][k] for v in M[k]]
        for i in range(n):
            if i!=k and M[i][k]:
                v=M[i][k]
                M[i]=[a-v*b for a,b in zip(M[i],M[k])]
    from numbers import Rational
    R=[[T[i][j]-sum(x*p[n+j] for x,p in zip(A[i],M) if x) for j in range(n)] for i in range(n)]
    if any(not isinstance(v,Rational) for row in R for v in row):
        raise ArithmeticError('rational complement')
    return R


def main():
    cells=alternate()
    from quadratic import extra_moments,build,block,combine
    W,T,U=extra_moments()
    for (i,j),values in cells.items():
        if values!=(W[i][j],T[i][j],U[i][j]):
            raise ArithmeticError('extra moments')
    print('alternative moments',3*len(cells),flush=True)
    G,K,V,S=build(4)
    for a,b,c in [('1','.66','.32802'),('1.07','.57','.32491')]:
        r,s,q=map(F,(a,b,c))
        A,t=block((G,K,V,S,W,T,U),r,s,q)
        L=combine(V,W,r,s)
        M=combine(combine(S,T,r*r,2*r*s),U,1,s*s)
        R=independent_residual(G,L,M)
        if t!=F(19,2)+6*(q-r-s):
            raise ArithmeticError('parameter')
        for rows in zip(G,K,L,R,A):
            if any(k/4+6*q*g-x/2-y/(4*t)!=p for g,k,x,y,p in zip(*rows)):
                raise ArithmeticError('Schur complement')
        print('full rational solve',a,b,c,'checked',len(A)**2,'entries',flush=True)
        exact_ldl(A)


if __name__=='__main__':
    main()
