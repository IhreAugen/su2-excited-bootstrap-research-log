"""Independent integral checks in Laplace/Fourier variables and Haar coordinates."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

import odd
import sides

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycles'))
from tensor import entries


def check(ok,what):
    if not ok:
        raise ArithmeticError(what)


def direct(lap,p,eta):
    # Integrate starts and lengths in the opposite order. Given length l,
    # two nonnegative excess lengths have sum equal to the start-set width.
    a,b=lap+sides.G,p+sides.G
    t=a+b+2*sides.T
    rise=(a+b)*(1/(t-Q(3,2))/4+3/(t+Q(1,2))/4-1/t)
    plain=(a+b)*rise/(a*a*b*b)
    overlap=(a+b+1)/(3*a*a*b*b)
    gap=1/(3*a*b*(1-sides.T))
    return plain+eta*(overlap+gap)


def laplace():
    checks=0
    # A single exponential at a time generates each monomial in a cubic.
    for p,eta in product(map(Q,['0','1/15','1/3','2/3','5/3','9/2','117/20']),
                         map(Q,['0','1','3/40'])):
        A,B=sides.tree({p/3:Q(1)},{p/3:Q(1)},Q(4,3),eta,Q(0))
        for j in range(15):
            s=Q(1+j,7)
            got=-sum(A[k]/(s+k)+B[k]/(s+k)**2 for k in set(A)|set(B))
            check(got==direct(s,p,eta),('integral',s,p,eta))
            checks+=1
    print('Laplace comparisons',checks)


def fourier():
    checks=0
    g=sides.G
    for k in range(1,5):
        for pinned in ([False,True] if k<4 else [False]):
            A,B=odd.convolution(k,pinned)
            source=Counter()
            for picks in product([0,1],repeat=k-1):
                source[odd.POWER*sum(picks)+odd.RATE*pinned]+=odd.EPS**picks.count(0)
            check(A[0]==Q(3,16)*4/g**2*source[0] and B[0]==0,'constant')
            for j in range(1,21):
                t=Q(j,13)
                f=lambda p: 2*p/(p*p+t*t)
                m=lambda p: 2*(p*p-t*t)/(p*p+t*t)**2
                kernel=f(g)/g+m(g)
                got=sum(A[p]*f(p)+B[p]*m(p) for p in set(A)|set(B) if p)
                want=Q(3,16)*kernel*sum(v*f(p) for p,v in source.items() if p)
                check(got==want,('Fourier',t,k,pinned))
                checks+=1
    print('Fourier comparisons',checks)


def haar():
    # Two independent Haar vectors with covariance delta/4.
    tensor=Counter()
    for x,y in product(range(4),repeat=2):
        for (a,b,u),(c,d,v) in product(entries(x,y),repeat=2):
            tensor[a,b,c,d]+=Q(u*v,16)
    for a,b,c,d in product(range(4),repeat=4):
        check(tensor[a,b,c,d]==Q(int(a==c and b==d),4),'two layers')
    print('two independent Haar layers',4**4)


if __name__=='__main__':
    laplace()
    fourier()
    haar()
