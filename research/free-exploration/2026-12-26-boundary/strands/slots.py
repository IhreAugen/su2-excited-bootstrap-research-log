"""Two-end pairing test against ordinary polynomial heat flow on S^3."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial


def require(ok,reason):
    if not ok:
        raise ArithmeticError(reason)


@cache
def matchings(n):
    if n==0:
        return ((),)
    ans=[]
    for i in range(1,n):
        others=[j for j in range(1,n) if j!=i]
        for rest in matchings(n-2):
            ans.append(((0,i),)+tuple((others[a],others[b]) for a,b in rest))
    return tuple(ans)


def basis(n):
    # The local epsilon at a pair contributes J[late,early].
    vectors=defaultdict(Counter)
    for pairs in matchings(n):
        mask=sum(1<<a for a,b in pairs)
        for colors in product((0,1),repeat=n//2):
            bits=sum(1<<(a if c else b) for (a,b),c in zip(pairs,colors))
            vectors[mask][bits]+=(-1)**(n//2-sum(colors))
    return vectors


def path_weight(n,mask,x):
    # x[t]=exp(-gap[t]/4).
    prob=Q(1)
    h=0
    for i in range(n):
        if mask>>i&1:
            h+=1
        else:
            prob/=h*(h+1)
            h-=1
        if i+1<n:
            prob*=x[i]**(h*(h+2))
    require(h==0,'ended with active pairs')
    return prob


def slots(n,x):
    data=Counter()
    for mask,vector in basis(n).items():
        factor=path_weight(n,mask,x)
        for a,s in vector.items():
            if not s:
                continue
            for b,t in vector.items():
                if t:
                    data[a,b]+=factor*(s*t)
    return data


# Independent complex coordinates (z,w,-conj(w),conj(z)) of the group matrix.
# Monomial exponents are in this order but with the minus removed from entry 2.
@cache
def modes(m):
    # Coefficients of exp(-lambda t/4) for a fixed input monomial.
    l=sum(m)
    d=l*(l+2)
    y=Counter({(m,d):Q(1)})
    for i,j in ((0,3),(1,2)):
        if not (m[i] and m[j]):
            continue
        a=list(m)
        a[i]-=1
        a[j]-=1
        for (p,b),v in modes(tuple(a)).items():
            z=4*m[i]*m[j]*v/(d-b)
            y[p,b]+=z
            y[p,d]-=z
    return y


@cache
def heat(m,x):
    y=Counter()
    for (p,d),a in modes(m).items():
        y[p]+=a*x**d
    return {p:c for p,c in y.items() if c}


@cache
def next_term(m,entry):
    a=list(m)
    a[entry]+=1
    return tuple(a)


def coordinate(n,x):
    # Traverse all 4^n matrix components. A missing matching means zero.
    def visit(i,a,b,poly):
        if i==n:
            value=Q()
            for (r,s,t,u),c in poly.items():
                if r==u and s==t:
                    value+=c*Q(factorial(r)*factorial(s),factorial(r+s+1))
            yield a,b,value
            return
        before=poly
        if i:
            before=Counter()
            for m,c in poly.items():
                for p,y in heat(m,x[i-1]).items():
                    before[p]+=c*y
        for entry in range(4):
            data={next_term(p,entry):(-y if entry==2 else y) for p,y in before.items() if y}
            yield from visit(i+1,a+((entry//2)<<i),b+((entry%2)<<i),data)
    return visit(0,0,0,{(0,0,0,0):Q(1)})


if __name__=='__main__':
    for n in range(2,9,2):
        for name,z in [('equal',(Q(1),)),('varied',(Q(2,3),Q(1,2),Q(3,4)))]:
            x=tuple(z[i%len(z)] for i in range(n-1))
            result=slots(n,x)
            count=nz=0
            for a,b,value in coordinate(n,x):
                require(value==result[a,b],(n,a,b,value,result[a,b]))
                nz+=int(bool(value))
                count+=1
            require(count==4**n,'component count')
            print(name,'slots',n,'components',count,'nonzero',nz,'equal',flush=True)
