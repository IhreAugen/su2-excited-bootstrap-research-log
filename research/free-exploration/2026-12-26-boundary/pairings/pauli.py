"""Independent Newton coefficients using partial traces on explicit spin bits.

No use of the permutation representation, the canonical word generator,
or the set partition iterator from the computation. Last step compares.
"""
from functools import cache
from itertools import product
from math import factorial


def check(x, note):
    if not x:
        raise ArithmeticError(note)


def orders(n):
    def rec(prefix, pending):
        if not pending:
            yield prefix
        elif prefix.count(-1)==0:
            yield prefix
        else:
            i=prefix.index(-1)
            k=n-pending
            for j in range(i+1,len(prefix)):
                if prefix[j]!=-1:
                    continue
                w=list(prefix)
                w[i]=w[j]=k
                # Earlier chosen pairs can straddle this prefix. Reject
                # only a prefix containing both endpoints of every pair
                # placed so far and no unused positions.
                if 2*(k+1)<2*n and -1 not in w[:2*(k+1)]:
                    continue
                yield from rec(tuple(w),pending-1)
    return set(rec((-1,)*(2*n),n))


def uniform_partitions(n):
    # Every labeling onto l boxes enumerated, quotient by box order.
    for l in range(n,0,-1):
        for p in product(range(l),repeat=n):
            if len(set(p))<l:
                continue
            if any(p.index(i)>p.index(i+1) for i in range(l-1)):
                continue
            yield p,(-1)**(l-1)*factorial(l-1)


def remove_bit(i,k):
    return (k&((1<<i)-1))|((k>>(i+1))<<i)


def endpoints(basis,i,rho):
    if i not in basis:
        t=1<<len(basis)
        out={(x+d,y+d):v for (x,y),v in rho.items() for d in (0,t)}
        return basis+(i,),out
    j=basis.index(i)
    out={}
    for (x,y),v in rho.items():
        if ((x^y)>>j)&1:
            continue
        pair=remove_bit(j,x),remove_bit(j,y)
        out[pair]=out.get(pair,0)+v
    return basis[:j]+basis[j+1:],{k:v for k,v in out.items() if v}


@cache
def generator(basis,p):
    # -sigma_z sigma_z is diagonal. The other two Pauli matrices
    # exchange antiparallel bits with coefficient -2.
    columns=[]
    for x in range(1<<len(basis)):
        col={x:0}
        for i,v in enumerate(basis):
            for j,w in enumerate(basis[:i]):
                if p[v]!=p[w]:
                    continue
                if ((x>>i)^(x>>j))&1:
                    col[x^(1<<i)^(1<<j)]=-2
                    col[x]+=1
                else:
                    col[x]-=1
        columns.append(col)
    return columns


def apply(M,rho,offset):
    new={}
    for (x,y),v in rho.items():
        for z,c in M[x].items():
            term=(c-offset*(x==z))*v
            new[z,y]=new.get((z,y),0)+term
    return {k:v for k,v in new.items() if v}


def audit(m,nodes,word):
    result={}
    for p,mult in uniform_partitions(m):
        def step(k,basis,state,powers):
            alive,rho=endpoints(basis,word[k],state)
            if not rho:
                return
            if not alive:
                check(k==len(word)-1,'early return')
                result[powers]=result.get(powers,0)+mult*rho[0,0]
                return
            op=generator(alive,p)
            for degree,t in enumerate(nodes[len(alive)]):
                step(k+1,alive,rho,powers+(degree,))
                rho=apply(op,rho,t)
                if not rho:
                    break
            check(not rho,'missing pole')
        step(0,(),{(0,0):1},())
    return {k:v for k,v in result.items() if v}


if __name__=='__main__':
    import link
    for m in (2,3,4):
        words=orders(m)
        check(words==set(link.chambers(m)),'order list')
        total=0
        signed=0
        for w in sorted(words):
            a=audit(m,link.NODES,w)
            check(a==link.newton(m,w),'spin and permutation coefficients')
            total+=len(a)
            signed+=sum(a.values())
        print('spins',m,'words',len(words),'matching coefficients',total,'integer sum',signed,flush=True)
