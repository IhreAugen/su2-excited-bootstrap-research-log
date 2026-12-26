"""Geometry of the one-orientation Kubo test in 3D periodic volume."""
from itertools import product,combinations


def check(b,msg):
    if not b:raise ArithmeticError(msg)


def compute(L):
    # Construct all magnetic terms before computing conflicts.
    def shift(x,j):
        return tuple((v+(i==j))%L for i,v in enumerate(x))

    V=list(product(range(L),repeat=3))
    def edges(x,i,j):
        return {(x,i),(x,j),(shift(x,i),j),(shift(x,j),i)}

    touch={}
    full=[]
    for x in V:
        for i,j in combinations(range(3),2):
            f=edges(x,i,j)
            for z in f:touch.setdefault(z,set()).add(len(full))
            full.append(f)
    probe={x:set.union(*(touch[e] for e in edges(x,0,1))) for x in V}
    owners={}
    for x,P in probe.items():
        for p in P:owners.setdefault(p,set()).add(x)
    selected=set()
    banned=set()
    for x in V:
        adj=set.union(*(owners[p] for p in probe[x]))
        check(len(adj)==23 and x in adj,'magnetic degree')
        for p in adj:
            a,b,c=[min((u-v)%L,(v-u)%L) for u,v in zip(x,p)]
            check(c<=1 and a+b+c<=2,'distance')
        if x not in banned:
            selected.add(x)
            banned|=adj
    check(banned==set(V) and len(selected)*23>=len(V),'packing')
    check(sum(len(probe[x]) for x in selected)==len(set.union(*(probe[x] for x in selected))),
          'independent blocks')
    print('L',L,'sites',len(V),'greedy pack',len(selected),'max closed degree',23)


def main():
    for L in range(6,14):compute(L)


if __name__=='__main__':
    main()
