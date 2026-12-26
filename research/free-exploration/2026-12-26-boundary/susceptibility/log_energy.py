"""Coefficients of -E0 from the log vacuum, with a final-support filter.

Signed half-trace words as in the December 26 log. One extra, static
quaternion i allows a source for one imaginary component. All arithmetic
is exact and every incidence is retained if it can return to the vacuum.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product as cartesian
from math import factorial, prod
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent.parent/'2026-12-26-gap'))
from trace_algebra import add, contractions, key, trace, require

I = 10**6


@lru_cache(200000)
def counts(m):
    return Counter(abs(j) for w in m for j in w if abs(j)!=I)


@lru_cache(200000)
def energy(m):
    return Q(sum(n*(n+2) for n in counts(m).values()),4)


@lru_cache(100000)
def canonical(m):
    sign = 1
    out = []
    for w in m:
        if any(abs(k)!=I for k in w):
            out.append(w)
        else:
            phase = sum(1 if k>0 else -1 for k in w)%4
            if phase%2:
                return (),0
            if phase==2:
                sign = -sign
    return tuple(out),sign


@lru_cache(100000)
def expand(m):
    """Output formal highest-spin projections with their ordinary coefficients."""
    ans = {m:Q(1)}
    if I not in {abs(e) for w in m for e in w}:
        lower = contractions(m)
    else:
        lower = {}
        for i,n in counts(m).items():
            if n>=2:
                add(lower,contractions(m,i))
    for k,c in lower.items():
        small,s = canonical(k)
        if not s:
            continue
        for t,x in expand(small).items():
            require(energy(t)<energy(m),'lower Casimir')
            add(ans,{t:s*c*x/(energy(t)-energy(m))})
    return ans


@lru_cache(50000)
def lift(m):
    ans = {m:Q(1)}
    for t,x in expand(m).items():
        if t!=m:
            add(ans,lift(t),-x)
    return ans


@lru_cache(80000)
def gamma(a,b):
    """Gamma between two projected half-trace products."""
    out = {}
    if not counts(a).keys() & counts(b).keys():
        return out
    h = energy(a)+energy(b)
    for m,x in lift(a).items():
        for n,y in lift(b).items():
            for k,v in expand(tuple(sorted(m+n))).items():
                add(out,{k:x*y*v*(h-energy(k))/2})
    return out


def partitions(m):
    kinds, reps = zip(*sorted(Counter(m).items()))
    if len(kinds)==1:
        for j in range(1,reps[0]//2+1):
            yield m[:j],m[j:]
        return
    for options in cartesian(*(range(c+1) for c in reps)):
        if options[0]==0:
            continue
        a = tuple(w for w,n in zip(kinds,options) for _ in range(n))
        b = tuple(w for w,n,c in zip(kinds,options,reps) for _ in range(c-n))
        if b and (options[0]==reps[0] or a<=b):
            yield a,b


@lru_cache(100000)
def component(full):
    total = counts(full)
    require(all(i%2==0 for i in total.values()),'vacuum parity')
    @lru_cache(None)
    def solve(m):
        if len(m)==1:
            return {m:1/energy(m)}
        limit = total-counts(m)
        accum = {}
        for x,y in partitions(m):
            if not counts(x).keys() & counts(y).keys():
                continue
            left,right = solve(x),solve(y)
            if not left or not right:
                continue
            coeff = 1 if x==y else 2
            for a,u in left.items():
                for b,v in right.items():
                    if any(abs(counts(a)[i]-counts(b)[i])>limit[i]
                           for i in counts(a).keys() | counts(b).keys()):
                        continue
                    for t,z in gamma(*sorted((a,b))).items():
                        if counts(t)<=limit:
                            add(accum,{t:coeff*u*v*z})
        if m==full:
            require(not accum or set(accum)=={()},'final support')
            return accum.get((),Q())
        return {k:v/energy(k) for k,v in accum.items() if k}
    v = solve(full)
    solve.cache_clear()
    return v


def prepare(s,a,b,term,vector):
    probes = (s.probes[a],s.probes[b])
    words = [s.words[i]+((-I,) if vector else ()) for i in probes]
    words.extend(s.words[i] for i in term)
    return tuple(trace(w) for w in words)


def coefficient(s,a,b,term,vector):
    wires = prepare(s,a,b,term,vector)
    # Restore the two marked derivatives; magnetic powers are ordinary powers.
    sign = prod(s.sign[i] for i in (s.probes[a],s.probes[b])+term)
    factors = prod(factorial(v) for v in Counter(wires).values())
    divisor = prod(factorial(v) for v in Counter(term).values())
    v = component(tuple(sorted(wires)))
    return sign*v*factors/divisor


if __name__=='__main__':
    from surfaces import Section
    from time import monotonic
    start = monotonic()
    S = Section(3,'flat')
    for a,b in [(0,0),(0,1),(0,2)]:
        for n in range(7 if a!=b else 5):
            m = list(S.generate(a,b,n))
            if m:
                for v in (False,True):
                    result = sum(coefficient(S,a,b,t,v) for t in m)
                    print(a,b,n,v,len(m),result,float(result),round(monotonic()-start,3),flush=True)
