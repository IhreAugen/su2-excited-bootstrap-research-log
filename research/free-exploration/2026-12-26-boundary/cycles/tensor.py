"""Four fundamental slots at all orders of two intervals, in coordinates."""
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as Q

D=range(4)


def mul(i,j):
    if not i or not j:
        return i+j,1
    if i==j:
        return 0,-1
    return 6-i-j,1 if j-i in (1,-2) else -1


def entries(x,y):
    # X v conjugate(Y)
    for j in D:
        b,c=mul(x,j)
        i,d=mul(b,y)
        yield i,j,c*d*(1 if not y else -1)


def compare(a,b):
    # Four-coordinate expectation after extracting the odd outer factors
    # is linear in z=exp(-2 * middle gap). 0,1 denote the two coefficients.
    tensors=[Counter(),Counter()]
    for xs in product(D,repeat=4):
        i,j,k,l=xs
        first=int(i==j and k==l)
        cross=int(i==k and j==l)+int(i==l and j==k)
        for r,t,c in entries(*(xs[x] for x in a)):
            for u,v,d in entries(*(xs[x] for x in b)):
                tensors[0][r,t,u,v]+=first*c*d
                tensors[1][r,t,u,v]+=(2*cross-first)*c*d
    disjoint=(max(a)<min(b) or max(b)<min(a))
    slopes=[Q(-1,4),Q(-1,4),Q(1,12)]
    for i,j,k,l in product(D,repeat=4):
        got=Q(tensors[0][i,j,k,l],16),Q(tensors[1][i,j,k,l],48)
        h=int(i>0)+int(j>0)
        if i!=k or j!=l:
            expected=(0,0)
        elif disjoint:
            expected=(int(h==0),Q(int(h==2),3))
        else:
            expected=(Q(1,4),slopes[h]+int(h==0))
        if got!=expected:
            raise ArithmeticError((a,b,i,j,k,l,got,expected))
    print('intervals',a,b,'disjoint' if disjoint else 'overlap','checked',4**4)


if __name__=='__main__':
    for a in combinations(D,2):
        compare(a,tuple(i for i in D if i not in a))
