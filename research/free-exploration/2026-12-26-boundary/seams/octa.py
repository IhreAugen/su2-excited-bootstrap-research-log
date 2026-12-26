"""Growth at one cubic vertex with missing sides paid separately."""
from itertools import combinations
from collections import Counter
from functools import cache
from fractions import Fraction as Q

edges=tuple((a,b) for a,b in combinations(range(6),2) if a//2!=b//2)
incidence=tuple(sum(1<<j for j,e in enumerate(edges) if i in e) for i in range(6))
mass=Q(2,5)


def require(x,message):
    if not x:
        raise ArithmeticError(message)


def states():
    for mask in range(1,4096):
        d=[(mask&e).bit_count() for e in incidence]
        if max(d)>2:
            continue
        pending=sum(1<<j for j in range(6) if d[j]==1)
        active=pending
        while active:
            yield mask,active
            active=(active-1)&pending


@cache
def fill(mask,active,y):
    if not active:
        return Q(1)
    v=(active&-active).bit_length()-1
    total=Q(0)
    for i,edge in enumerate(edges):
        if v not in edge or mask>>i&1:
            continue
        j=sum(edge)-v
        d=(mask&incidence[j]).bit_count()
        placed=mask|1<<i
        next_mask=active^(1<<v)
        if d==0:
            total+=fill(placed,next_mask|1<<j,y)+y*fill(placed,next_mask,y)
        elif d==1:
            if active>>j&1:
                total+=fill(placed,next_mask^(1<<j),y)
            else:
                total+=y*fill(placed,next_mask,y)
    return mass*(1+y)**2*total


if __name__=='__main__':
    cases=list(states())
    print('partial states',len(cases))
    for denom in (0,16,64,256,512,1024,2048):
        y=Q(1,denom) if denom else Q()
        values=Counter(fill(*s,y) for s in cases)
        worst=max(values)
        print('price',y,'distinct',len(values),'maximum at',min(s for s in cases if fill(*s,y)==worst),
              'upper billionths',-(-worst.numerator*10**9//worst.denominator))
        if denom==0:
            require(worst==Q(3056,3125),'unmarked')
        if denom==1024:
            require(worst<1,'growth')
