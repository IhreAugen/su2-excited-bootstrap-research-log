"""Independent free imaginary-time expansion allowing arbitrary link multiplicity.

At each cut use harmonic projection of a coordinate times a traceless
symmetric tensor. Dynamic states remember partial coordinate pairings,
rather than products of Wilson traces or coefficients of the log vacuum.
Use integer numerators with explicit common denominators.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations
from math import factorial, prod, lcm
from time_order import colors, cut_partitions, occurrence, require


def bits(mask):
    return [k for k in range(mask.bit_length()) if (mask>>k)&1]


def pairbit(i,j):
    a,b = sorted((i,j))
    return 1 << ((b*(b-1))//2+a)


@lru_cache(None)
def used(state):
    if not state:
        return 0
    low = state&-state
    return ENDS[low] | used(state^low)


PAIRS = {pairbit(i,j):(i,j) for i,j in combinations(range(12),2)}
ENDS = {b:(1<<pair[0])|(1<<pair[1]) for b,pair in PAIRS.items()}


@lru_cache(20000)
def local_add(old, idx, left, den):
    # With l active occurrences, harmonic multiplication has upward
    # coefficient 1, and two kinds of downward coordinate contraction.
    l = old.bit_count()
    alive = bits(old)
    ans = []
    if l+1<=left:
        ans.append((0,den))
    if l and l-1<=left:
        x = den//(2*(l+1))
        require(2*(l+1)*x==den and x%l==0,'harmonic scale')
        ans.extend((pairbit(i,idx),x) for i in alive)
        ans.extend((pairbit(i,j),-x//l) for i,j in combinations(alive,2))
    return ans


@lru_cache(512)
def transfer(n,incidences,order):
    # Multiplicity-two links always have one live index after the first
    # insertion and one scalar contraction after the second.
    simple = tuple(m for m in incidences if m.bit_count()==2)
    multi = tuple(m for m in incidences if m.bit_count()>2)
    tot = (1<<n)-1
    L = max([1]+[m.bit_count()//2 for m in multi])
    unit = lcm(*(2*j*(j+1) for j in range(1,L+1)))
    dmax = sum((m.bit_count()//2)*(2+m.bit_count()//2) for m in incidences)
    base = lcm(*range(1,dmax+1))
    data = [None]*(tot+1)
    data[0] = {(0,)*len(multi):[1]+[0]*order}
    actions = [[j for j,m in enumerate(multi) if (m>>i)&1] for i in range(n)]
    for mask in range(1,tot+1):
        K = {}
        for i in bits(mask):
            prev = mask^(1<<i)
            inc = actions[i]
            meta = [(j,multi[j]&prev,(multi[j]&~mask).bit_count()) for j in inc]
            for state,poly in data[prev].items():
                opts = [local_add(act^used(state[j]),i,left,unit) for j,act,left in meta]
                for transition in product(*opts):
                    weight = 1
                    new = list(state)
                    for j,(b,w) in zip(inc,transition):
                        new[j] |= b
                        weight *= w
                    key = tuple(new)
                    if key not in K:
                        K[key] = [weight*c for c in poly]
                    else:
                        ls = K[key]
                        for p in range(order+1):
                            ls[p] += weight*poly[p]
        if mask!=tot:
            extra = 3*sum((m&mask).bit_count()%2 for m in simple)
            for state,v in list(K.items()):
                energy = extra
                for m,s in zip(multi,state):
                    l = ((m&mask)^used(s)).bit_count()
                    energy += l*(l+2)
                if energy==0 or not any(v):
                    del K[state]
                else:
                    # Recursive multiplication by 1/(energy/4 + z).
                    # The order-j numerator includes base^j.
                    scale = 4*base//energy
                    v[0] *= scale
                    for j in range(1,len(v)):
                        v[j] = scale*(v[j]-v[j-1])
        data[mask]=K
    divisor = 4**len(simple)*unit**sum(m.bit_count() for m in multi)*base**(n-1)
    return data[tot],divisor,base


@lru_cache(4096)
def reduce_bonds(words,vec,order):
    rows = occurrence(words)
    slot = tuple(sum(1<<j for j in row) for row,_ in rows)
    weights,divisor,base = transfer(len(words),slot,order)
    fixed = [(*row,link) for row,link in rows if len(row)==2]
    tags = [link for row,link in rows if len(row)>2]
    total = [0]*(order+1)
    for pairs,v in weights.items():
        if not any(v):
            continue
        joins = fixed+[(*PAIRS[1<<k],link) for link,code in zip(tags,pairs) for k in bits(code)]
        contractions = colors(words,vec,joins)
        for j,x in enumerate(v):
            total[j] += contractions*x
    return tuple(Q(x,divisor*base**j) for j,x in enumerate(total))


def coefficient(s,a,b,term,imag):
    ids = (s.probes[a],s.probes[b])+term
    works = [s.words[p] for p in ids]
    vec = [int(imag),int(imag)]+[0]*len(term)
    ans = Q()
    for cut in cut_partitions(works,set(range(len(works)))):
        k = len(cut)-1
        result = [Q(1)]+[Q()]*k
        for block in cut:
            x = reduce_bonds(tuple(works[i] for i in block),tuple(vec[i] for i in block),k)
            result = [sum(result[i]*x[l-i] for i in range(l+1)) for l in range(k+1)]
        ans += factorial(k)*result[-1]
    return ans*prod(s.sign[i] for i in ids)/prod(factorial(n) for n in Counter(term).values())


if __name__=='__main__':
    import csv
    from pathlib import Path
    from surfaces import Section
    src = Path(__file__).with_name('multisets.csv')
    sheet = Section(3,'flat')
    groups = Counter()
    with src.open() as f:
        for j,row in enumerate(csv.DictReader(f)):
            a,b,n = (int(row[i]) for i in ('a','b','n'))
            term = tuple(map(int,row['faces'].split()))
            for v,tag in enumerate(('Re','Im')):
                x = coefficient(sheet,a,b,term,v)
                require(x==Q(row[tag]), str((j,tag,x,row[tag])))
            groups[a,b,n]+=1
            if j%50==0:
                print('checked',j+1,flush=True)
    print('all scalar and vector terms verified:',sum(groups.values()),'multisets')
    for k,v in sorted(groups.items()):
        print(*k,v)
