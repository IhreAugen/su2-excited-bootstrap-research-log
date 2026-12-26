"""Second method using ordinary real quaternion traces, with no spin filter.

Intermediate normalization and the variational identity reduce the largest
wavefunction degree to half the requested pressure order. Only the integer
labels of the four edges in each external word are shared with wave.py.
"""
from collections import Counter,defaultdict
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations,product


def reverse(w):
    return tuple(-i for i in reversed(w))


@lru_cache(40000)
def normalize(w):
    # Cyclic trace of a unit quaternion, invariant under conjugation.
    while w:
        done=False
        for i,x in enumerate(w):
            if x==-w[(i+1)%len(w)]:
                w=(w[i+2:]+w[:i]) if i+1<len(w) else w[1:-1]
                done=True
                break
        if not done:
            return min(v[i:]+v[:i] for v in (w,reverse(w)) for i in range(len(v)))
    return ()


def polynomial_add(dst,src,factor):
    if not factor:
        return
    for w,v in src.items():
        new=dst.get(w,0)+factor*v
        if new:
            dst[w]=new
        else:
            dst.pop(w,None)


@lru_cache(60000)
def sites(m):
    out=defaultdict(list)
    for i,w in enumerate(m):
        for j,k in enumerate(w):
            out[abs(k)].append((i,j))
    return tuple(sorted(out.values(),key=len))


def contract(m,first,second):
    """Replacement in the Euclidean contraction; the S^3 diagonal is separate."""
    i,u=first
    j,v=second
    A=m[i]
    B=m[j]
    untouched=[w for k,w in enumerate(m) if k!=i and k!=j]
    if i!=j:
        # Orient the whole second trace so the differentiated entries agree.
        a=A[u+1:]+A[:u]
        b=B[v+1:]+B[:v]
        if A[u]!=B[v]:
            b=reverse(b)
        factor=1
        rest=(a+reverse(b),)
    elif A[u]==A[v]:
        factor=-2
        rest=(A[u+1:v]+reverse(A[v+1:]+A[:u]),)
    else:
        factor=4
        rest=(A[u+1:v],A[v+1:]+A[:u])
    for w in rest:
        y=normalize(w)
        if y:
            untouched.append(y)
    return factor,tuple(sorted(untouched))


@lru_cache(180000)
def average(m):
    if not m:
        return R(1)
    if any(len(t)%2 for t in sites(m)):
        return R()
    # S^3 moments: pair just ONE distinguished index with every other one.
    items=sites(m)[0]
    y=R()
    for slot in items[1:]:
        c,a=contract(m,items[0],slot)
        y+=c*average(a)
    return y/(len(items)+2)


@lru_cache(20000)
def inverse(m):
    """Ordinary words for h^{-1}(m - Haar(m)), fixing the constant by integration."""
    if not m:
        return {}
    degree=sum(len(t)*(2+len(t)) for t in sites(m))
    result={m:R(4,degree)}
    for t in sites(m):
        for i,j in combinations(t,2):
            d,y=contract(m,i,j)
            polynomial_add(result,inverse(y),R(2*d,degree))
    result[()]=result.get((),R())-R(4,degree)*average(m)
    if not result[()]:
        del result[()]
    return result


def cuts(words,k):
    kinds,counts=zip(*sorted(Counter(words).items()))
    for c in product(*(range(i+1) for i in counts)):
        if sum(c)==k:
            a=tuple(w for w,i in zip(kinds,c) for _ in range(i))
            b=tuple(w for w,i,j in zip(kinds,counts,c) for _ in range(i-j))
            yield a,b


def prefix(words):
    # Avoid recomputing all terminal coefficients of the same order.
    for k in range(2,len(words),2):
        for a,b in cuts(words,k):
            if all(len(t)%2==0 for t in sites(a)):
                yield a,b


@lru_cache(12000)
def source(words):
    out={}
    for w in sorted(set(words)):
        a=list(words)
        a.remove(w)
        for m,y in state(tuple(a)).items():
            polynomial_add(out,{tuple(sorted(m+(w,))):y},1)
    for a,b in prefix(words):
        polynomial_add(out,state(b),-pressure(a))
    return out


@lru_cache(12000)
def state(words):
    if not words:
        return {():R(1)}
    out={}
    for m,y in source(words).items():
        polynomial_add(out,inverse(m),y)
    return out


def inner(f,g):
    return sum((x*y*t for a,x in f.items() for b,y in g.items()
                if (t:=average(tuple(sorted(a+b))))),R())


@lru_cache(20000)
def pressure(words):
    n=len(words)
    half=n//2
    if n%2 or any(len(t)%2 for t in sites(words)):
        raise ValueError('parity')
    ans=R()
    for a,b in cuts(words,half):
        ans+=inner(state(a),source(b))
    for d,rest in prefix(words):
        p=pressure(d)
        if p:
            for k in range(max(1,len(rest)-half+1),min(half,len(rest))):
                for a,b in cuts(rest,k):
                    ans-=p*inner(state(a),state(b))
    return ans


def coefficient(raw):
    return pressure(tuple(sorted(normalize(w) for w in raw)))


def verify(infile,verbose=False):
    import csv
    groups=Counter()
    with open(infile,newline='') as data:
        for row in csv.DictReader(data):
            words=tuple(tuple(map(int,w.split('.'))) for w in row['signed_words'].split())
            key=row['family'],int(row['n'])
            if groups[key]!=int(row['group']) or len(words)!=key[1]:
                raise ValueError(row)
            v=coefficient(words)
            if v!=R(row['coefficient']):
                raise ArithmeticError((row,v))
            groups[key]+=1
            if verbose:
                print(*key,row['group'],v,flush=True)
    for key,count in groups.items():
        print(*key,count,'equal')
    print(sum(groups.values()),'exact coefficients checked')


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',nargs='?',default='words.csv')
    parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args()
    verify(args.input,args.verbose)
