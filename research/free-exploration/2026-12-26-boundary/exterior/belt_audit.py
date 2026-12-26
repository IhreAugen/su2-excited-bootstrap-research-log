"""Check the charged Jacobi action by multiplying ordinary quaternion polynomials."""
import sys
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from itertools import product

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'islands'))
from one import moment,gram,electric
import belt


def check(ok,key):
    if not ok:
        raise ArithmeticError(key)


def character(n):
    # U_n = 2 s U_{n-1} - U_{n-2}
    prev,now=[],[1]
    for _ in range(n):
        now,prev=[2*y-z for y,z in zip([0]+now,prev+[0,0])],now
    return now


def basis(n,j):
    ans=Counter()
    for i,c in enumerate(character(n)):
        if not c:
            continue
        if j and i:
            ans[i-1,1]+=c*i
            ans[i,0]-=c*i
        if not j:
            ans[i,0]+=c
    return ans


def raw_h(x):
    # Apply C_X + 3 C_Y - x dot y to a coordinate polynomial.
    out=Counter()
    for (i,j),c in x.items():
        out[i,j]+=c*(Q(3+6*j,4)+i*(i+Q(5,2)+j))
        if i:
            out[i-1,1-j]-=c*i*(j+Q(1,2))
        if i>=2:
            out[i-2,j]-=c*i*(i-1)
        out[i+1,j]-=c
    return out


def trace_inner(x,y):
    return sum(a*b*gram(i,j) for i,a in x.items() for j,b in y.items())


def main():
    d=belt.basis(belt.N+1)
    modes={k:basis(*k) for k in d}
    for r,q in product(d,repeat=2):
        want=(r[0]*(r[0]+2) if r[1] else 1) if r==q else 0
        check(trace_inner(modes[r],modes[q])==want,(r,q,'gram'))
    print('coordinate Gram entries',len(d)**2)
    for k in belt.basis(belt.N):
        calc=Counter()
        for h,c in belt.act(*k):
            for m,x in modes[h].items():
                calc[m]+=x*c
        check(raw_h(modes[k])==calc,('charge',k))
    print('charged columns including first omitted coefficient',len(d)-2)
    for n in range(belt.N+1):
        f=character(n)
        # Scalar kinetic on x^i is i(i+2)x^i-i(i-1)x^(i-2).
        for j,c in enumerate(f):
            got=c*j*(j+2)-((j+2)*(j+1)*f[j+2] if j+2<len(f) else 0)
            check(got==n*(n+2)*c,('scalar',n,j))
    print('scalar columns',belt.N+1)


if __name__=='__main__':
    main()
