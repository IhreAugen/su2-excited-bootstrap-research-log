"""Finite direct traces, no eigen-decomposition or inputs from transfer.py."""
from fractions import Fraction as F


def check(b,reason):
    if not b:raise ArithmeticError(reason)


def mul(A,B):
    return [[sum(v*w for v,w in zip(row,col)) for col in zip(*B)] for row in A]


def power(A,p):
    B=[[int(i==j) for j in range(len(A))] for i in range(len(A))]
    for _ in range(p):B=mul(B,A)
    return B


def psd(A):
    for i in range(len(A)):
        check(all(A[i][j]==A[j][i] for j in range(len(A))),'symmetry')
    while A:
        r=A[0]
        check(r[0]>=0 and (r[0] or not any(r)),'PSD pivot')
        A=[[A[i][j]-(r[i]*r[j]/r[0] if r[0] else 0)
            for j in range(1,len(A))] for i in range(1,len(A))]


def example(L,A):
    # T=AA^t, possibly singular, strictly positive entries
    T=mul(A,list(zip(*A)))
    n=len(T)
    Q=[power(T,k) for k in range(L+1)]
    Z=sum(Q[L][i][i] for i in range(n))
    w=[F(Q[L][i][i],Z) for i in range(n)]
    def cov(k):
        return [[F(Q[k][i][j]*Q[L-k][j][i],Z)-w[i]*w[j] for j in range(n)] for i in range(n)]
    off=[[sum(cov(k)[i][j] for k in range(1,L)) for j in range(n)] for i in range(n)]
    for d in range(1,1+L//2):
        C=cov(d)
        psd(C)
        p=F(1,2 if d==1 else max(5,2*d-1))
        q=F(1,max(5,2*d-1))
        psd([[p*off[i][j]-C[i][j] for j in range(n)] for i in range(n)])
        psd([[q*off[i][j]-sum(C[i][k]*C[k][j]/w[k] for k in range(n))
              for j in range(n)] for i in range(n)])
    return L//2


def main():
    count=0
    for n in (2,3,5):
        for L in (6,7,8,11,16):
            for k in (0,1,2):
                A=[[1+((i+1)*(j+2)+i*k*j*j)%5+(i==j)*k**4 for j in range(n)]
                   for i in range(n)]
                if k==0:A[0]=A[1][:]
                count+=example(L,A)
    print('exact pairs of trace matrix tests, including singular T',count)


if __name__=='__main__':
    main()
