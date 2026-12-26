"""Uniform lattice pressure, finite supports through twelve events. Large periods only."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations,product
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'2026-12-25-local-gap'))
from geometry import ROOT,neighbors,sides,move
import geometry


def check(ok,detail):
    if not ok:
        raise ArithmeticError(detail)


def cube(x):
    out=[]
    for d in range(3):
        ij=[i for i in range(3) if i!=d]
        out.extend([(x,*ij),(move(x,d),*ij)])
    return tuple(sorted(out))


@lru_cache(None)
def transformed(face):
    x,i,j=face
    out=[]
    for perm in permutations(range(3)):
        ii,jj=sorted([perm.index(i),perm.index(j)])
        for s in product((-1,1),repeat=3):
            y=tuple(x[p]*v-int(v<0 and p in (i,j)) for p,v in zip(perm,s))
            out.append((y,ii,jj))
    return tuple(out)


def normalized(faces):
    shift=tuple(map(min,zip(*(x for x,i,j in faces))))
    return tuple(sorted(((x[0]-shift[0],x[1]-shift[1],x[2]-shift[2]),i,j)
                        for x,i,j in faces))


def orbit(faces):
    return {normalized(conf) for conf in zip(*(transformed(p) for p in faces))}


def distinct(generators):
    seen=set()
    for faces in generators:
        y=normalized(faces)
        if y in seen:
            continue
        all_images=orbit(y)
        seen.update(all_images)
        yield min(all_images),Q(len(all_images),3)


def augment(items):
    for faces,unused in items:
        choices=set(faces)
        for p in set(faces):
            choices.update(neighbors(p))
        for q in sorted(choices):
            yield faces+(q,q)


def supports(nmax):
    check(2<=nmax<=12 and nmax%2==0,nmax)
    first=cube((0,0,0))
    seeds={
        2:(ROOT,ROOT),
        6:first,
        10:tuple(sorted(set(first)^set(cube((1,0,0))))),
        12:first+cube((1,1,0)),
    }
    for kind,source in seeds.items():
        all_items=[(source,Q(len(orbit(source)),3))]
        for n in range(kind,nmax+1,2):
            if n>kind:
                all_items=sorted(distinct(augment(all_items)))
            yield ('pairs' if kind==2 else 'odd'+str(kind)),n,all_items


def check_rows(faces):
    c=Counter(e for p in faces for e in sides(p))
    check(not any(x%2 for x in c.values()),('parity',faces))
    marked={faces[0]}
    for _ in range(len(faces)):
        marked|={p for p in faces if neighbors(p)&marked}
    check(marked==set(faces),('connected',faces))
    return max(c.values())


def signed(faces):
    edges,loops=geometry.signed_loops(faces)
    return tuple(loops)


if __name__=='__main__':
    for kind,n,terms in supports(12):
        peak=max(check_rows(p) for p,w in terms)
        print(kind,n,len(terms),sum(w for p,w in terms),peak,flush=True)
