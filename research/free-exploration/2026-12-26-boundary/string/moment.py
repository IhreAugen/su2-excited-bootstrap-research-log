"""Independent winding computation by conditional moments and a variational cut."""
from functools import lru_cache
from fractions import Fraction as R
from itertools import combinations
from rows import check
from halves import normalize,cuts,prefix,inner,sites,average,contract,polynomial_add
from marginal import integrate,labels


@lru_cache(30000)
def inverse(m,ref):
    if m==ref:
        return {}
    d=sum(len(t)*(2+len(t)) for t in sites(m))-sum(3*len(w) for w in ref)
    check(d>0,('low state',m,ref,d))
    result={m:R(4,d)}
    for t in sites(m):
        for a,b in combinations(t,2):
            c,u=contract(m,a,b)
            polynomial_add(result,inverse(u,ref),R(2*c,d))
    norminv=4 if ref else 1
    polynomial_add(result,{ref:average(tuple(sorted(m+ref)))},R(-4*norminv,d))
    return result


@lru_cache(30000)
def source(words,keep,ref):
    out={}
    fixed=labels(ref)
    check(fixed<=keep,'lost winding labels')
    for w in sorted(set(words)):
        a=list(words)
        a.remove(w)
        a=tuple(a)
        new=labels((w,))
        before=fixed|(labels(a)&(keep|new))
        for m,x in state(a,before,ref).items():
            p=tuple(sorted(m+(w,)))
            polynomial_add(out,integrate(p,new-keep),x)
    for a,b in prefix(words):
        c=pressure(a,ref)
        if c:
            polynomial_add(out,state(b,(keep&labels(b))|fixed,ref),-c)
    return out


@lru_cache(30000)
def state(words,keep,ref):
    if not words:
        return {ref:R(1)}
    out={}
    for m,x in source(words,keep,ref).items():
        polynomial_add(out,inverse(m,ref),x)
    return out


@lru_cache(30000)
def pressure(words,ref):
    n=len(words)
    half=n//2
    check(n%2==0 and all(len(t)%2==0 for t in sites(words)),'parity')
    fixed=labels(ref)
    y=R()
    for a,b in cuts(words,half):
        keep=(labels(a)&labels(b))|fixed
        if keep:
            y+=inner(state(a,keep,ref),source(b,keep,ref))
    for d,rest in prefix(words):
        c=pressure(d,ref)
        if c:
            for k in range(max(1,len(rest)-half+1),min(half,len(rest))):
                for a,b in cuts(rest,k):
                    keep=(labels(a)&labels(b))|fixed
                    if keep:
                        y-=c*inner(state(a,keep,ref),state(b,keep,ref))
    return y*(4 if ref else 1)


def coefficient(line,raw):
    ref=(normalize(line),) if line else ()
    return pressure(tuple(sorted(normalize(w) for w in raw)),ref)
