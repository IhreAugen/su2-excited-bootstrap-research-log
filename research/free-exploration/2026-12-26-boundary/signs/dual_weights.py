"""No SDP solver. Heat-bath matrices, primal equality, and exact dual checks."""
from fractions import Fraction as F
from itertools import product
from math import prod


def require(test):
    if not test:
        raise ArithmeticError('exact certificate failure')


def psd(M):
    # Symmetric Schur elimination, including zero pivot rows.
    M=[row[:] for row in M]
    n=len(M)
    require(all(M[i][j]==M[j][i] for i in range(n) for j in range(n)))
    pivots=[]
    for k in range(n):
        p=M[k][k]
        require(p>=0)
        pivots.append(p)
        if p==0:
            require(all(z==0 for z in M[k][k:]))
        else:
            for i in range(k+1,n):
                for j in range(k+1,n):
                    M[i][j]-=M[i][k]*M[k][j]/p
    return pivots


def test(a):
    rows=list(product((-1,1),repeat=3))
    pi={x:F(a if abs(sum(x))==3 else 1,2*a+6) for x in rows}
    positive=[x for x in rows if sum(x)>0]
    def neg(x):
        return tuple(-i for i in x)
    def apply(f,x):
        total=F(0)
        for i in range(3):
            y=tuple(u if k!=i else -u for k,u in enumerate(x))
            total+=pi[y]*(f[x]-f[y])/(pi[x]+pi[y])
        return total
    p=F(a,a+1)
    v=p/(1+p)
    theta={x:(3*(1-p)/(1+p) if abs(sum(x))==3 else F(1)) for x in rows}
    trial={x:(1 if sum(x)>0 else -1)*(F(1) if abs(sum(x))==3 else v) for x in rows}
    primal=1+sum(pi[x]*trial[x]*(apply(trial,x)-trial[x]) for x in rows)
    dual=sum(pi[x]*theta[x] for x in rows)
    require(primal==dual and sum(pi.values())==1)
    M=[]
    for x in positive:
        row=[]
        for y in positive:
            f={z:int(z==y)-int(z==neg(y)) for z in rows}
            row.append(2*pi[x]*(apply(f,x)-theta[x]*f[x]))
        M.append(row)
    require(all(0<=theta[x]<=1 and apply(trial,x)==theta[x]*trial[x]
                and (1-theta[x])*(1-trial[x]**2)==0 for x in rows))
    print('heatbath',a,'G',dual,'test minority',v,'weights',*(theta[x] for x in positive),
          'pivots',*psd(M))
    return [(pi[x],theta[x]) for x in rows],dual


def main():
    cases=[test(a) for a in (1,3,7,13)]
    for t in (1,2,4):
        powers=0
        def integral(weights):
            # Expand product of linear terms in u^t and integrate.
            result=F(0)
            for flags in product((0,1),repeat=len(weights)):
                result+=prod(x if b else 1-x for x,b in zip(weights,flags))/(1+t*sum(flags))
            return result
        rates=[g for law,g in cases]
        value=F(0)
        for sample in product(*(law for law,g in cases)):
            mass=prod(p for p,x in sample)
            value+=mass/(1+t*sum(x for p,x in sample))
            powers+=1
        upper=integral(rates)
        require(value<=upper and 1-upper>=F(t,1+2*t)*min(1,sum(rates)))
        print('resolvent',t,'states',powers,'below envelope',value<upper,
              'envelope',upper)
    # A two-orbit reversible chain, ordered by the sign on each orbit.
    L=[[F(1,2),-F(1,2)],[-F(1,2),F(5,4)]]
    L[0][0]+=F(1,2)
    L[1][1]-=1
    pivots=psd(L)
    L[0][0]-=F(1,2)
    det=L[0][0]*L[1][1]-L[0][1]**2
    require(det<0)
    print('feasible pivots',*pivots,'det after clipping',det)


if __name__=='__main__':
    main()
