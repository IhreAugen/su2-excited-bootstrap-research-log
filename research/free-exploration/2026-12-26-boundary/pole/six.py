"""Enumerate simple six-rings and every fixed-input return with a shared output edge."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product


def move(x,i,s,L):
    y=list(x)
    y[i]=(y[i]+s)%L
    return tuple(y)


def edge(v,w):
    return min(v,w),max(v,w)


def incident(e,L):
    v,w=e
    for i in range(3):
        if v[i]!=w[i]:
            continue
        for s in (-1,1):
            a,b=move(v,i,s,L),move(w,i,s,L)
            yield frozenset((e,edge(a,b),edge(v,a),edge(w,b)))


def rings(L):
    o=(0,0,0)
    out=set()
    def walk(path):
        v=path[-1]
        if len(path)==6:
            if any(move(v,i,s,L)==o for i in range(3) for s in (-1,1)):
                out.add(frozenset(edge(u,w) for u,w in zip(path,path[1:]+[o])))
            return
        for i in range(3):
            for s in (-1,1):
                w=move(v,i,s,L)
                if w not in path:
                    walk(path+[w])
    walk([o])
    return out


def shifts(layer,L):
    return [tuple(sorted((edge(tuple((a-b)%L for a,b in zip(v,x)),
                                  tuple((a-b)%L for a,b in zip(w,x))),j)
                            for (v,w),j in layer))
               for x in {z for e,j in layer for z in e}]


def normalize(layer,L):
    return min(shifts(layer,L))


def admissible(layer):
    legs=defaultdict(list)
    for e,j in layer:
        for v in e:
            legs[v].append(j)
    return all(sum(x)%2==0 and sum(x)>=2*max(x) for x in legs.values())


def audit(L):
    # One representative per translation, checking that stabilizers are trivial.
    cycles=rings(L)
    shapes={normalize([(e,1) for e in c],L) for c in cycles}
    if len(cycles)!=6*len(shapes):
        raise ArithmeticError('six-ring stabilizer')
    rows=defaultdict(int)
    for rep in shapes:
        c={e for e,j in rep}
        for p in {p for e in c for p in incident(e,L)}:
            contacts=p&c
            for spins in product((0,2),repeat=len(contacts)):
                tau=[(e,1) for e in p^c]+[(e,s) for e,s in zip(contacts,spins) if s]
                if len(tau)<=4 or not admissible(tau):
                    continue
                rows[normalize(tau,L)]+=1
    maxima=Counter()
    bounds={}
    for tau,count in rows.items():
        j=Counter(v for e,v in tau)
        a,b=(j[1]-2)//2,j[2]
        # All translates realizing one fixed input must be counted.
        count*=shifts(tau,L).count(tau)
        if len(tau)<6 or 2+2*a!=j[1] or a+b>4 or count<1:
            raise ArithmeticError(tau)
        key=a,b
        maxima[key]=max(maxima[key],count)
        E=Q(3,4)*j[1]+2*b
        d=2**j[1]*3**b
        squared=(count*4*(1-Q(3,2)/E))**2/d
        if a+b<4:
            squared/=4
        if squared>1:
            raise ArithmeticError((tau,count,squared))
        bounds[key]=max(bounds.get(key,0),squared)
    print('L',L,'rooted rings',len(cycles),'translations',len(shapes),'input classes',len(rows))
    for key in sorted(maxima):
        print(*key,maxima[key],bounds[key])


if __name__=='__main__':
    print('a b max_count squared_ratio_bound (output and plaquette share an edge)')
    for n in (8,9,13):
        audit(n)
