"""Multiply a product of top-spin traces by ONE square and reproject.

Temporary link tags distinguish the new leg. Each link of the inserted
square occurs just once. No linear independence of traces is required.
"""
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'2026-12-26-gap'))
from trace_algebra import key,trace,add,spins,inverse,require,energy

TAG=1000


def merged(word,e):
    return tuple((e if x>0 else -e) if abs(x)==e+TAG else x for x in word)


def one_link(m,e,l):
    """Integrate the old and new legs on e against a fixed output degree."""
    slots=[(i,j) for i,w in enumerate(m) for j,z in enumerate(w) if abs(z) in (e,e+TAG)]
    require(len(slots)==l+1,('unresolved link',m,e,l))
    relabeled=tuple(merged(w,e) for w in m)
    yield l+1,key(*relabeled),Q(1)
    for (i,a),(j,b) in combinations(slots,2):
        old=abs(m[i][a])==abs(m[j][b])==e
        scale=Q(-1 if old else 1,2*(l+1)*(l if old else 1))
        x,y=relabeled[i],relabeled[j]
        rest=tuple(w for k,w in enumerate(relabeled) if k not in (i,j))
        same=x[a]==y[b]
        if i!=j:
            A,B=x[a+1:]+x[:a],y[b+1:]+y[:b]
            joined=(A+(inverse(B) if same else B),)
        else:
            A,B=x[a+1:b],x[b+1:]+x[:a]
            joined=(inverse(A)+B,) if same else (A,B)
            scale*=-2 if same else 4
        yield l-1,key(*rest,*joined),scale


@lru_cache(60000)
def multiply(m,w):
    require(len(w)==len(set(map(abs,w)))==4 and max(map(abs,w))<TAG,'simple square')
    seen=dict(spins(m))
    shared=[e for e in map(abs,w) if e in seen]
    if not shared:
        return {tuple(sorted(m+(trace(w),))):Q(1)}
    tagged=tuple(x+(TAG if x>0 else -TAG) if abs(x) in seen else x for x in w)
    out={tuple(sorted(m+(trace(tagged),))):Q(1)}
    for e in shared:
        total={}
        for t,x in out.items():
            size=sum(map(len,t))
            for new,v,c in one_link(t,e,seen[e]):
                # Cancellation of adjacent inverse pairs lowers degree. For
                # unresolved links only OLD pairs can cancel (the tag is distinct).
                if sum(map(len,v))==size-1-seen[e]+new:
                    add(total,{v:c*x})
        out=total
    return out


def validate(loops,maximum=4):
    # Compare the entire top-spin column with the prior full Casimir lift.
    from trace_algebra import product
    paths={()}
    count=different=0
    from trace_algebra import lift
    from clusters import haar
    for _ in range(maximum):
        future=set()
        for p in sorted(paths):
            for w in loops:
                left=multiply(p,w)
                right=product(p,key(w))
                if left!=right:
                    different+=1
                    residual=add(dict(left),right,-1)
                    norm=sum(x*y*c*haar(tuple(sorted(t+b))) for a,x in residual.items()
                             for b,y in residual.items() if spins(a)==spins(b)
                             for t,c in lift(a).items())
                    require(norm==0,(p,w,norm,left,right))
                future.update(left)
                count+=1
        paths=future
    return count,different


if __name__=='__main__':
    from supports import signed,ROOT,neighbors
    items=sorted(neighbors(ROOT))
    for j in (1,6,10):
        words=signed((ROOT,items[0],items[j]))
        print(words,validate(words))
