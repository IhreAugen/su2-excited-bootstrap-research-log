"""Rayleigh recursion in intermediate normalization. Face variables are independent."""
from collections import Counter
from itertools import product
from fractions import Fraction as Q
from functools import lru_cache
from harmonics import multiply,spins,trace,energy,require,add


@lru_cache(20000)
def evaluate(full):
    n=len(full)
    kinds,counts=zip(*sorted(Counter(full).items()))
    zero=(0,)*len(kinds)
    support=[tuple(map(abs,w)) for w in kinds]
    remain=Counter(e for w,c in zip(support,counts) for e in w for _ in range(c))
    require(all(i%2==0 for i in remain.values()),'vacuum parity')
    amplitude={zero:{():Q(1)}}
    pressures={}
    for m in sorted(product(*(range(c+1) for c in counts)),key=sum):
        if m==zero:
            continue
        left={e:0 for e in remain}
        for w,count,z in zip(support,counts,m):
            if count!=z:
                for e in w:
                    left[e]+=count-z
        rhs={}
        for i,w in enumerate(kinds):
            if not m[i]:
                continue
            prev=list(m)
            prev[i]-=1
            for a,x in amplitude[tuple(prev)].items():
                # One insertion can change 2j by at most one on the four links.
                for key,z in multiply(a,w).items():
                    if all(l<=left[e] for e,l in spins(key)):
                        add(rhs,{key:x*z})
        p=rhs.pop((),Q())
        if m==counts:
            require(not rhs,'vacuum')
            return p
        for k,c in pressures.items():
            if all(i>=j for i,j in zip(m,k)):
                remainder=tuple(i-j for i,j in zip(m,k))
                for key,x in amplitude[remainder].items():
                    if all(l<=left[e] for e,l in spins(key)):
                        add(rhs,{key:-c*x})
        if p:
            pressures[m]=p
        amplitude[m]={key:x/energy(key) for key,x in rhs.items()}
    raise ValueError(n)


def coefficient(words):
    return evaluate(tuple(sorted(map(trace,words))))


if __name__=='__main__':
    import time
    from supports import supports,signed
    for kind,n,items in supports(12):
        s=time.time()
        value=Q()
        count=0
        for faces,w in ([items[0],items[len(items)//2],items[-1]] if len(items)>40 else items):
            y=coefficient(signed(faces))
            value+=w*y
            count+=1
            if n>=10:
                print('  item',list(Counter(faces).values()),round(time.time()-s,2),flush=True)
        print(kind,n,count,round(time.time()-s,2),value,multiply.cache_info(),flush=True)
