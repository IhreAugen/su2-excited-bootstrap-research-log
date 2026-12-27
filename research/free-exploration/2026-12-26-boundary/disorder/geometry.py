"""Incidence identities in the pulse and slab arguments. Pure integer arithmetic."""
from collections import Counter
from itertools import product,combinations
import random


def check(ok,msg):
    if not ok:raise ArithmeticError(msg)


def axis_checks(L):
    vertices=list(product(range(L),repeat=3))
    def shift(x,i,d=1):
        return tuple((y+d*(i==j))%L for j,y in enumerate(x))
    def edges(n,x):
        a,b=(n+1)%3,(n+2)%3
        return frozenset([(a,x),(b,x),(a,shift(x,b)),(b,shift(x,a))])
    plane={(i,x):edges(i,x) for x in vertices for i in range(3)}
    touch={i:set() for i in plane}
    for p,links in plane.items():
        for e in links:touch[e].add(p)
    check(all(len(ps)==4 for ps in touch.values()),'four neighbors')
    opposite={e:{q for p in faces for q in plane[p] if q!=e and q[0]==e[0]}
              for e,faces in touch.items()}
    for group in opposite.values():
        check(len(group)==4 and len(set.union(*(touch[e] for e in group)))==16,
              'opposite edges pairwise free')
    read=Counter()
    for e in plane:
        used=set.union(*(set(plane[p]) for p in touch[e]))
        check(len(used)==13,'read set')
        read.update(used)
    check(set(read.values())=={13},'global multiplicity')
    rng=random.Random(581932+L)
    for k in range(8):
        D={p for p in plane if rng.randrange(8)<k+1}
        m=len(D)
        corners=sum(p[0]!=q[0] for ps in touch.values() for p,q in combinations(D&ps,2))
        a=b=0
        for x in vertices:
            for eps in product(range(2),repeat=3):
                z=sum((i,shift(x,i,eps[i])) in D for i in range(3))
                a+=z
                b+=z*(z-1)//2
        check(a==8*m and b==2*corners,'cube counting')
    for n in range(3):
        D={p for p in plane if p[0]==n}
        p=next(iter(D))
        i,x=next(iter(plane[p]))
        F={(i,shift(x,n,t)) for t in range(L)}
        changed={q for q in plane if len(F&plane[q])%2}
        check(p in changed and changed<=D,'line symmetry')
    for w in range(2,L-1):
        slab={e for e in plane if e[1][0]<w and shift(e[1],e[0])[0]<w}
        incidence={x:set() for x in vertices}
        for e in plane:
            incidence[e[1]].add(e)
            incidence[shift(e[1],e[0])].add(e)
        B={x for x in vertices if 0<len(slab&incidence[x])<6}
        check(len(B)==2*L**2,'boundary')
        outward={v:next(iter(incidence[v]-slab)) for v in B}
        check(all(len(incidence[v]-slab)==1 for v in B),'unique outward edge')
        mixed={p for p,links in plane.items() if 0<len(links&slab)<4}
        check(len(mixed)==4*L**2,'mixed count')
        bits={x:bool(rng.getrandbits(1)) for x in B}
        I={e for x,e in outward.items() if bits[x]}
        D={p for p,g in plane.items() if len(I&g)%2}
        check(D<=mixed,'outsider')
        d=Counter(e for p in D for e in plane[p])
        counts=Counter()
        m=j=g=0
        for x in B:
            uv=[sum(bits[x]!=bits[shift(x,a,sign)] for sign in [-1,1]) for a in [1,2]]
            m+=sum(uv)
            j+=uv[0]*uv[1]
            g+=sum(uv)*(sum(uv)+1)
            counts[tuple(sum(shift(x,a,sign)>x for sign in [-1,1]) for a in [1,2])]+=1
        check(m==2*len(D) and g==sum(y*y for y in d.values()),'wall degree')
        check(j==sum(p[0]!=q[0] for e in d for p,q in combinations(D&touch[e],2)),
              'wall corners')
        check(all(counts[a,b]==2*(L-2 if a==1 else 1)*(L-2 if b==1 else 1)
                  for a,b in product(range(3),repeat=2)),'entropy order')
        vectors=[]
        ids={x:i for i,x in enumerate(sorted(B))}
        for p in mixed:
            mask=0
            for e in plane[p]&slab:
                for x in (e[1],shift(e[1],e[0])):
                    mask^=1<<ids[x]
            check(mask.bit_count()==2,'transition pair')
            vectors.append(mask)
        pivots={}
        for q in vectors:
            while q:
                pos=q.bit_length()
                if pos not in pivots:
                    pivots[pos]=q
                    break
                q^=pivots[pos]
        check(len(pivots)==2*(L**2-1),'forest and binary rank')
    print('L',L,'edges',len(touch),'masks',8,'widths',L-3,
          'wall sites',2*L**2,'rank',len(pivots))


if __name__=='__main__':
    for L in [6,7,8,9,11]:
        axis_checks(L)
