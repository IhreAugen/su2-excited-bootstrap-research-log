"""Exact Schur proof on S^3 for every hidden past and every terminal duration."""
from fractions import Fraction as Q
from functools import cache
from math import factorial
from radial import U,G,ABS,ERR,VERTICES,check

N=4
DEG=3


def weights(a,b):
    h={}
    g={}
    for i,(u,v,d) in enumerate(zip(U,G,ABS,strict=True)):
        h[i,0]=h.get((i,0),Q())+(1-ERR)*u/2
        h[i+1,0]=a*u/2
        h[i,1]=b*u/2
        g[i,0]=g.get((i,0),Q())+v-ERR*d
        g[i+1,0]=a*v
        g[i,1]=b*v
    return h,g


def add(p,q,scale=1):
    r=p.copy()
    for i,a in q.items():
        if a:
            r[i]=r.get(i,Q())+a*scale
    return {i:a for i,a in r.items() if a}


def apply(p,c):
    # (Delta + c) p for a polynomial in the first two sphere coordinates.
    out={}
    for (i,j),a in p.items():
        out=add(out,{(i,j):(c-(i+j)*(i+j+2))*a,
                     (i-2,j):i*(i-1)*a,(i,j-2):j*(j-1)*a})
    return out


@cache
def moment(k,i,j):
    if i%2 or j%2:
        return Q()
    m,n=i//2,j//2
    return Q(factorial(i)*factorial(j)*factorial(k),
             4**(m+n)*factorial(m)*factorial(n)*factorial(m+n+k+1))


def inner(k,p,q):
    return sum((a*b*moment(k,i+l,j+m) for (i,j),a in p.items() for (l,m),b in q.items()),Q())


@cache
def basis(k):
    # Overall factor (y_2+i*y_3)^k. Degrees 0..7. Haar Gram-Schmidt.
    out=[]
    for n in range(k,N+DEG+1):
        for i in range(n-k+1):
            p={(i,n-k-i):Q(1)}
            for j,d,q in out:
                p=add(p,q,-inner(k,p,q)/d)
            d=inner(k,p,p)
            check(d>0,'Haar basis')
            out.append((n,d,p))
    return [t for t in out if t[0]>0]


@cache
def product_moments(k,i,j):
    p=basis(k)[i][2]
    q=basis(k)[j][2]
    return {(r,s):sum((a*b*moment(k,r+t+l,s+v+m)
                        for (t,v),a in p.items() for (l,m),b in q.items()),Q())
            for r in range(DEG+1) for s in range(DEG+1-r)}


def eigen(n):
    return n*(n+2)


def entry_polynomial(z,h,g):
    # Integral of H_f.H_g and grad f.grad g via the polarized Bochner formula.
    return add({k:v/4 for k,v in apply(apply(h,z),z-4).items()},apply(g,z),Q(1,2))


def form(k,a,b):
    labels=basis(k)
    h,g=weights(a,b)
    by_sum={}
    num=sum(n<=N for n,d,p in labels)
    mat=[]
    for i,(n,_,_) in enumerate(labels):
        row=[]
        for j,(m,_,_) in enumerate(labels[:num]):
            z=eigen(n)+eigen(m)
            if z not in by_sum:
                by_sum[z]=entry_polynomial(z,h,g)
            moments=product_moments(k,max(i,j),min(i,j))
            row.append(sum((val*moments[t] for t,val in by_sum[z].items()),Q()))
        mat.append(row)
    return mat


def solve(A,B):
    # LDL in trailing order is not needed. All pivots are tested.
    n=len(A)
    m=[a+b for a,b in zip(A,B,strict=True)]
    for i in range(n):
        check(m[i][i]>0,'fourth harmonic pivot')
        for j in range(i+1,n):
            m[j]=[u-m[j][i]*v/m[i][i] for u,v in zip(m[j],m[i],strict=True)]
    for i in range(n-1,-1,-1):
        m[i]=[x/m[i][i] for x in m[i]]
        for j in range(i):
            m[j]=[u-m[j][i]*v for u,v in zip(m[j],m[i],strict=True)]
    return [row[n:] for row in m]


def tail(n,d):
    return d*eigen(n)*(Q(3,50)*(eigen(n)-2)-Q(21,20))


def certificate(k,a,b,mat):
    labels=basis(k)
    l=sum(n<N for n,d,p in labels)
    m=len(mat[0])
    check(all(mat[i][j]==mat[j][i] for i in range(m) for j in range(m)),'symmetric form')
    Z=solve([r[l:] for r in mat[l:m]],[r[:l] for r in mat[l:m]])
    B=[[row[j]-sum(x*y[j] for x,y in zip(row[l:],Z,strict=True)) for j in range(l)]
       for row in mat]
    check(not any(any(row) for row in B[l:m]),'fourth residual')
    S=[row.copy() for row in B[:l]]
    for row,(n,d,p) in zip(B[m:],labels[m:],strict=True):
        t=tail(n,d)
        check(t>0,'tail')
        for i in range(l):
            for j in range(l):
                S[i][j]-=row[i]*row[j]/t
    check(all(S[i][j]==S[j][i] for i in range(l) for j in range(l)),'Schur symmetry')
    # Small additional margin relative to the low Dirichlet form.
    margin=Q(1,200)
    for i,(n,d,p) in enumerate(labels[:l]):
        S[i][i]-=margin*d*eigen(n)
    pivots=[]
    for i in range(l):
        check(S[i][i]>0,('finite Schur pivot',a,b,k,i))
        n,d,_=labels[i]
        pivots.append(S[i][i]/(d*eigen(n)))
        for j in range(i+1,l):
            S[j]=[u-S[j][i]*v/S[i][i] for u,v in zip(S[j],S[i],strict=True)]
    return pivots


if __name__=='__main__':
    count=0
    for a,b in VERTICES:
        for k in range(4):
            mat=form(k,a,b)
            pivots=certificate(k,a,b,mat)
            count+=len(pivots)
            floor=int(min(pivots)*10**8)
            print(a,b,'mode',k,'shape',len(mat),len(mat[0]),'low',len(pivots),
                  'min scaled pivot >=',str(floor)+'e-8')
    print('strict pivots',count,'low margin 1/200 after full tail, all sectors pass')
