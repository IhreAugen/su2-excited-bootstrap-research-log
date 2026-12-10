"""Explicit finite-periodic geometry check of six-factor supports for sizes 6 and 7."""
from itertools import product
from collections import Counter
from cluster import edges,adj,canon
from fractions import Fraction as F
import json

def run(L):
    def wrap(p):return (tuple(i%L for i in p[0]),*p[1:])
    def wr(e):return tuple(tuple(i%L for i in v)for v in e)
    def pedges(p):return tuple(map(wr,edges(p)))
    root=((0,0,0),0,1)
    nb={wrap(y)for y in adj(root)}
    opts=[[s for s in nb if e in pedges(s)] for e in pedges(root)]
    surf=set()
    for pick in product(*opts):
        a=frozenset([root,*pick]);cnt=Counter(e for f in a for e in pedges(f));dd={e for e,i in cnt.items() if i%2}
        for g in set().union(*({wrap(x)for x in adj(f)}for f in a))-a:
            if set(pedges(g))==dd:surf.add(a|{g})
    def lift(p):return tuple(i-L if i>L//2 else i for i in p[0]),*p[1:]
    layer={frozenset([root])};count=[];sh={}
    for n in range(1,4):
        count.append(len(layer));sh.update(Counter(canon([lift(x) for x in y])for y in layer))
        layer={w|{z}for w in layer for f in w for z in {wrap(x)for x in adj(f)}-w}
    return len(surf),count,sh
if __name__=='__main__':
    from cluster import shapes
    geom=shapes()
    for L in [6,7,8,15]:
        n,count,sh=run(L)
        if n!=2 or {k:F(v,len(k))for k,v in sh.items()}!=geom:raise ArithmeticError('periodic geometry disagreement')
        print(json.dumps(dict(L=L,rooted_clusters=count,cube_surfaces=n)))
