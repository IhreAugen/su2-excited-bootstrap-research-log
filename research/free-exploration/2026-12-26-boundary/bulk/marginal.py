"""Half-degree variational identity with conditional Haar integration.

Maintain only the conditional mean on the links needed by later factors.
Shares the real quaternion calculus and the variational formula with halves.py.
Uses neither harmonic multiplication nor numerical linear algebra.
"""
from functools import lru_cache
from fractions import Fraction as R
from halves import normalize,cuts,prefix,inner,contract,inverse,sites,polynomial_add


@lru_cache(30000)
def labels(words):
    return frozenset(abs(x) for w in words for x in w)


@lru_cache(90000)
def integrate(m,private):
    if not private:
        return {m:R(1)}
    # sites() collects slots with the same absolute label.
    for group in sites(m):
        i,j=group[0]
        e=abs(m[i][j])
        if e not in private:
            continue
        if len(group)%2:
            return {}
        out={}
        for partner in group[1:]:
            factor,p=contract(m,group[0],partner)
            rest=private.intersection(labels(p))
            polynomial_add(out,integrate(p,rest),R(factor,len(group)+2))
        return out
    return {m:R(1)}


@lru_cache(30000)
def source(words,keep):
    out={}
    for w in sorted(set(words)):
        a=list(words)
        a.remove(w)
        a=tuple(a)
        new=labels((w,))
        before=labels(a).intersection(keep|new)
        private=new-keep
        for m,x in state(a,before).items():
            key=tuple(sorted(m+(w,)))
            if private:
                polynomial_add(out,integrate(key,private),x)
            else:
                polynomial_add(out,{key:x},1)
    for a,b in prefix(words):
        c=pressure(a)
        if c:
            polynomial_add(out,state(b,keep.intersection(labels(b))),-c)
    return out


@lru_cache(30000)
def state(words,keep):
    if not words:
        return {():R(1)}
    out={}
    for m,y in source(words,keep).items():
        polynomial_add(out,inverse(m),y)
    return out


@lru_cache(20000)
def pressure(words):
    n=len(words)
    if n%2 or any(len(t)%2 for t in sites(words)):
        raise ValueError('parity')
    half=n//2
    y=R()
    for a,b in cuts(words,half):
        keep=labels(a).intersection(labels(b))
        if keep:
            y+=inner(state(a,keep),source(b,keep))
    for d,rest in prefix(words):
        p=pressure(d)
        if p:
            for k in range(max(1,len(rest)-half+1),min(half,len(rest))):
                for a,b in cuts(rest,k):
                    keep=labels(a).intersection(labels(b))
                    if keep:
                        y-=p*inner(state(a,keep),state(b,keep))
    return y


def coefficient(raw):
    return pressure(tuple(sorted(normalize(w) for w in raw)))


if __name__=='__main__':
    import csv
    from pathlib import Path
    from collections import Counter
    counts=Counter()
    with (Path(__file__).resolve().parent/'words.csv').open() as stream:
        for row in csv.DictReader(stream):
            words=tuple(tuple(map(int,w.split('.'))) for w in row['signed_words'].split())
            actual=coefficient(words)
            if actual!=R(row['coefficient']):
                raise ArithmeticError((actual,row))
            counts[row['n'],row['family']]+=1
    print('through twelve, exact marginal equalities',sum(counts.values()))
    for key,value in counts.items():
        print(*key,value)
