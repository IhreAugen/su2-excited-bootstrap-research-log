"""Rayleigh recursion for a pinned winding line, keeping complete top spins."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from rows import check
from harmonics import energy,multiply,spins,key,trace,add


@lru_cache(30000)
def evaluate(line,full):
    kinds,counts=zip(*sorted(Counter(full).items()))
    reference=key(line)
    base=energy(reference)
    target=dict(spins(reference))
    zero=(0,)*len(kinds)
    amplitude={zero:{reference:Q(1)}}
    pressures={}
    support=[tuple(map(abs,w)) for w in kinds]
    for m in sorted(product(*(range(c+1) for c in counts)),key=sum):
        if m==zero:
            continue
        left=Counter(target)
        for w,count,z in zip(support,counts,m):
            if count!=z:
                for e in w:
                    left[e]+=count-z
        rhs={}
        for i,w in enumerate(kinds):
            if m[i]:
                prev=list(m)
                prev[i]-=1
                for a,x in amplitude[tuple(prev)].items():
                    for t,z in multiply(a,w).items():
                        if all(l<=left[e] for e,l in spins(t)):
                            add(rhs,{t:x*z})
        value=rhs.pop(reference,Q())
        if m==counts:
            check(not rhs,('final state',reference,rhs))
            return value
        for k,c in pressures.items():
            if all(i>=j for i,j in zip(m,k)):
                remainder=tuple(i-j for i,j in zip(m,k))
                for t,x in amplitude[remainder].items():
                    if all(l<=left[e] for e,l in spins(t)):
                        add(rhs,{t:-c*x})
        if value:
            pressures[m]=value
        if any(energy(t)<=base for t in rhs):
            raise ArithmeticError(('unresolved low state',full,line,m,rhs))
        amplitude[m]={t:x/(energy(t)-base) for t,x in rhs.items()}
    raise ArithmeticError(full)


def coefficient(line,raw):
    return evaluate(line,tuple(sorted(map(trace,raw))))
