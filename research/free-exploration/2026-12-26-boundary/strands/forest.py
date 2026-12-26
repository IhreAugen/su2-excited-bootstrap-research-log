"""All fixed first-end pairings through six insertions on one physical square.

Compare the signed sum with the independent character process. Check the
tree bound on every individual paired-surface contribution before summing.
"""
from fractions import Fraction as Q
from itertools import product,combinations
from functools import cache
from math import factorial
from collections import Counter
from slots import matchings,require


@cache
def partitions(items):
    if not items:
        return ((),)
    a,*tail=items
    out=[]
    for parts in partitions(tuple(tail)):
        out.append(((a,),)+parts)
        for j,g in enumerate(parts):
            out.append(parts[:j]+((a,)+g,)+parts[j+1:])
    return tuple(out)


def coefficient(k):
    return (-1)**(k-1)*factorial(k-1)


def coloring(groups,n):
    result=[-1]*n
    for i,g in enumerate(groups):
        for j in g:
            result[j]=i
    return tuple(result)


@cache
def components(diagram):
    n=2*len(diagram[0])
    todo=set(range(n))
    parts=[]
    while todo:
        seed={min(todo)}
        while True:
            larger=set(seed)
            for p in diagram:
                for i,j in p:
                    if i in seed or j in seed:
                        larger.update((i,j))
            if larger==seed:
                break
            seed=larger
        parts.append(tuple(sorted(seed)))
        todo-=seed
    return tuple(parts)


@cache
def spin(p):
    y=Counter()
    for colors in product((0,1),repeat=len(p)):
        bits=sum(1<<(i if a else j) for (i,j),a in zip(p,colors))
        y[bits]=(-1)**(len(p)-sum(colors))
    return y


@cache
def corner(p,q):
    # Same positive orientation for the repeated square at every time.
    return sum(x*spin(q)[i] for i,x in spin(p).items())


@cache
def seconds(first,groups):
    start={a for a,b in first}
    return [v for v in matchings(len(groups)) if {a for a,b in v}==start and
            all(groups[a]==groups[b] for a,b in v)]


@cache
def blue(p,q,groups):
    return sum(corner(a,b) for a in seconds(p,groups) for b in seconds(q,groups))


@cache
def contacts(p):
    # One record per positive overlap, ordered by closing time.
    return tuple((i,j,min(t,v)-max(s,u),max(s,u),min(t,v))
                 for i,(s,t) in enumerate(p) for j,(u,v) in enumerate(p)
                 if max(s,u)<t<v)


@cache
def local(p,groups,x):
    weight=Q(1)
    for i,(s,t) in enumerate(p):
        height=sum(1 for u,v in p if u<t<=v and groups[u]==groups[s])
        weight/=height*(height+1)
    for k,r in enumerate(x):
        counts=Counter(groups[s] for s,t in p if s<=k<t)
        weight*=r**sum(h*(h+2) for h in counts.values())
    return weight


def fixed(diagram,parts,x):
    m=len(x)+1
    result=Q()
    a,b,c,d=diagram
    red=Q(corner(d,a)*corner(b,c),2**m)
    for part in partitions(tuple(range(len(parts)))):
        groups=coloring(tuple(tuple(i for j in group for i in parts[j]) for group in part),m)
        val=red*coefficient(len(part))*blue(a,b,groups)*blue(c,d,groups)
        for p in diagram:
            val*=local(p,groups,x)
        result+=val
    return result


@cache
def estimate(p,groups,x):
    result=Q(1)
    for i,(s,t) in enumerate(p):
        for r in x[s:t]:
            result*=r**3
        same=0
        for ii,j,length,u,v in contacts(p):
            if i==ii and groups[s]==groups[p[j][0]]:
                same+=1
                for r in x[u:v]:
                    result*=r**2
        result*=Q(2*(1+2*same),(1+same)*(2+same))
    return result


def bound(diagram,parts,x):
    m=len(x)+1
    groups=coloring(parts,m)
    corners=sum(len(components((a,b))) for a,b in zip(diagram,diagram[1:]+diagram[:1]))
    result=Q(2)**(corners-3*m)
    cross=Counter()
    for p in diagram:
        result*=estimate(p,groups,x)
        for i,j,*_ in contacts(p):
            pair=tuple(sorted((groups[p[i][0]],groups[p[j][0]])))
            if pair[0]!=pair[1]:
                cross[pair]+=1
    count=len(parts)
    if count==1:
        trees=1
    elif count==2:
        trees=cross[0,1]
    elif count==3:
        trees=sum(a*b for a,b in combinations(cross.values(),2))
    else:
        raise ValueError('test uses at most three pieces')
    return result*trees


@cache
def character(group,x):
    # On a single square the holonomy has heat speed four.
    if len(group)%2:
        return Q()
    state={0:Q(1)}
    previous=0
    for j in group:
        out=Counter()
        for h,y in state.items():
            for r in x[previous:j]:
                y*=r**(4*h*(h+2))
            if h:
                out[h-1]+=y/2
            out[h+1]+=y/2
        previous=j
        state=out
    return state[0]


def direct(x):
    total=Q()
    for part in partitions(tuple(range(len(x)+1))):
        v=Q(coefficient(len(part)))
        for g in part:
            v*=character(g,x)
        total+=v
    return total


def audit(m,x):
    signed=Q()
    absolute=Q()
    budget=Q()
    pieces=Counter()
    zero=0
    for diagram in product(matchings(m),repeat=4):
        parts=components(diagram)
        c=fixed(diagram,parts,x)
        upper=bound(diagram,parts,x)
        require(abs(c)<=upper,(diagram,c,upper))
        signed+=c
        absolute+=abs(c)
        budget+=upper
        pieces[len(parts)]+=1
        zero+=int(upper==0)
    require(signed==direct(x),(signed,direct(x)))
    print(m,'pieces',dict(sorted(pieces.items())),'no contact tree',zero)
    print('signed',signed,'absolute',absolute,'tree',budget,flush=True)


if __name__=='__main__':
    for m in (2,4,6):
        audit(m,tuple((Q(2,3),Q(3,4),Q(1,2))[i%3] for i in range(m-1)))
