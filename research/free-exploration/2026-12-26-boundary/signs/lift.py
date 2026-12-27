"""Frustrated signed example: enumerate both the signs and all deletion masks."""
from fractions import Fraction as F
from itertools import product
from math import prod


EDGES=((0,1,F(1,4)),(1,2,F(4,9)),(2,0,F(-9,16)),(2,3,F(1,9)),(2,3,F(-1,4)),(0,3,F(4,25)))
SIGNS=tuple(product((-1,1),repeat=4))
MASKS=tuple(product(range(2),repeat=len(EDGES)))


def need(ok):
    if not ok: raise ArithmeticError("lift identity")


def raw(s):
    return prod(1+w*s[i]*s[j] for i,j,w in EDGES)


def marked(s,a,m):
    return prod((c+w*s[i]*s[j] if bit else 1-c)
                for c,bit,(i,j,w) in zip(a,m,EDGES))


def reads(m,star):
    adj=[set() for _ in range(4)]
    for bit,(i,j,_) in zip(m,EDGES):
        if bit and (star or 3 not in (i,j)):
            adj[i].add(j)
            adj[j].add(i)
    # Sites 0,1,2 are readings. 3 is the extra boundary vertex.
    components=[]
    for i in range(4):
        if any(i in c for c in components): continue
        group={i}
        for _ in range(3):
            group=group.union(*(adj[j] for j in group))
        components.append(group)
    return components,max(len(c-{3}) for c in components)


def main():
    mass=sum(map(raw,SIGNS))
    for costs in [[abs(w) for _,_,w in EDGES],
                  [F(1,2),F(2,3),F(3,4),F(1,3),F(1,2),F(2,5)]]:
        law={(s,m):marked(s,costs,m) for s in SIGNS for m in MASKS}
        for s in SIGNS:
            need(sum(law[s,m] for m in MASKS)==raw(s))
        inner=outer=F(0)
        for m in MASKS:
            comps,k=reads(m,True)
            _,h=reads(m,False)
            need(k>=h)
            for s in SIGNS:
                p=law[s,m]
                for c in comps:
                    t=tuple(-x if i in c else x for i,x in enumerate(s))
                    need(law[t,m]==p)
                outer+=p*k
                inner+=p*h
        need(inner<outer)
        print(len(law),"cells; mean inner and full sizes",inner/mass,outer/mass)


if __name__=='__main__':
    main()
