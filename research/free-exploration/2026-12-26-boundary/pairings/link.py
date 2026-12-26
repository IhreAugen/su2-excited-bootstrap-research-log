"""Single-link cumulants of normalized SU(2) increments on up to four intervals.

Each chamber is a canonical word of interval endpoints. Expand the trace
in convolutions of exponentials with real exponents. No time mesh.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations, permutations
from math import factorial

# Twice the exponents. This includes every set partition of active spins.
NODES = ( (0,), (0,), (0,-1,3), (0,-1,3,-3), (0,-1,3,-3,-2,2,6,-6) )


def require(ok, what):
    if not ok:
        raise ValueError(what)


def chambers(m):
    def step(w, left, active):
        if len(w)==2*m:
            yield w
        if left<m:
            yield from step(w+(left,),left+1,active+(left,))
        for i in active:
            if len(active)>1 or left==m:
                yield from step(w+(i,),left,tuple(j for j in active if j!=i))
    yield from step((),0,())


def live(word):
    v=set()
    out=[]
    for i in word[:-1]:
        v.symmetric_difference_update({i})
        require(v,'disconnected time intervals')
        out.append(tuple(sorted(v)))
    return tuple(out)


def divisions(m):
    if m==1:
        yield (0,)
        return
    for p in divisions(m-1):
        for j in range(max(p)+2):
            yield p+(j,)


def cycles(g):
    seen=set()
    n=0
    for k in range(len(g)):
        if k in seen:
            continue
        n+=1
        while k not in seen:
            seen.add(k)
            k=g[k]
    return n


@cache
def tables(m):
    perms=list(permutations(range(m)))
    trace=[2**cycles(g) for g in perms]
    swaps={}
    for i,j in combinations(range(m),2):
        def swapped(g):
            v=list(g)
            v[i],v[j]=v[j],v[i]
            return perms.index(tuple(v))
        swaps[i,j]=tuple(map(swapped,perms))
    return trace,swaps


def newton(m, word, nodes=NODES):
    """Return integer numerators with denominator 2**(m+sum(index)).

    The heat generator on a block of active spins, with single-spin
    attenuation divided out, is sum(1/2 - swap_ij). Work in the
    permutation algebra, taking its spin trace at the very end.
    """
    trace,swaps=tables(m)
    identity=(1,)+(0,)*(len(trace)-1)
    gaps=live(word)
    out=defaultdict(int)
    for division in divisions(m):
        factor=(-1)**max(division)*factorial(max(division))
        def descend(k, label, v):
            if k==len(gaps):
                out[label]+=factor*sum(x*t for x,t in zip(v,trace))
                return
            active=gaps[k]
            pairs=[swaps[i,j] for i,j in combinations(active,2)
                   if division[i]==division[j]]
            for j,node in enumerate(nodes[len(active)]):
                if not any(v):
                    break
                descend(k+1, label+(j,), v)
                if j+1<len(nodes[len(active)]):
                    w=[(len(pairs)-node)*x for x in v]
                    for tr in pairs:
                        for row,col in enumerate(tr):
                            w[row]-=2*v[col]
                    v=tuple(w)
        descend(0,(),identity)
    return {key:value for key,value in out.items() if value}


def traces(m,nodes=NODES):
    """Exact signed sizes for each ordered chamber."""
    return [(w,live(w),newton(m,w,nodes)) for w in chambers(m)]


if __name__=='__main__':
    for m in (2,3,4):
        rows=traces(m)
        print(m,len(rows),sum(len(r[2]) for r in rows))
        for word,gaps,nums in rows:
            print(''.join(str(k) for k in word),len(nums),
                  sum(value>0 for value in nums.values()),min(map(sum,nums)),max(map(sum,nums)))
            for i in range(m):
                require(all(sum(j for g,j in zip(gaps,ix) if i in g)>0
                            for ix in nums),'every interval participates')
