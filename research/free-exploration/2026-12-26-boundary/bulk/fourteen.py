"""All large-period linked multiset shapes at order 14. No coefficient input."""
import argparse
import csv
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from pathlib import Path

from supports import supports,augment,cube,normalized,orbit,neighbors,signed,check_rows,check
from orbits import canonical


def encode(faces):
    # exact byte string for the translation-normalized coordinates and planes
    return bytes(v for xyz,i,j in faces for v in (*xyz,i,j))


def distinct(frames):
    seen=set()
    for faces in frames:
        s=normalized(faces)
        if encode(s) in seen:
            continue
        images=orbit(s)
        seen.update(encode(t) for t in images)
        yield min(images),Q(len(images),3)


def components():
    C=set(cube((0,0,0)))
    straight=C ^ set(cube((1,0,0))) ^ set(cube((-1,0,0)))
    bent=C ^ set(cube((1,0,0))) ^ set(cube((0,-1,0)))
    yield 'odd14',sorted(distinct([tuple(straight),tuple(bent)]))

    def bridged():
        # A walk from one shell edge to the other uses at most one extra square.
        # Their cube base points therefore differ by <=2 in each coordinate.
        reach=set().union(*(neighbors(x) for x in C))
        for pos in product(range(-2,3),repeat=3):
            T=set(cube(pos))
            if C&T or reach&T:
                continue
            for bridge in reach.intersection(set().union(*(neighbors(t) for t in T))):
                yield tuple(C|T)+(bridge,bridge)
    yield 'bridge12',sorted(distinct(bridged()))
    previous={family:batch for family,n,batch in supports(12) if n==12}
    for family in ('odd12','odd10','odd6','pairs'):
        yield family,sorted(distinct(augment(previous[family])))


def records(out):
    out.mkdir(exist_ok=True,parents=True)
    for name,shapes in components():
        print(name,'shapes',len(shapes),'weight',sum(q for _,q in shapes),flush=True)
        groups=defaultdict(list)
        for frame,m in shapes:
            check_rows(frame)
            w=canonical(signed(frame))
            groups[w].append((frame,m))
        with (out/(name+'.in')).open('x') as records,(out/(name+'.shapes')).open('x') as geometry:
            print('family,n,group,signed_words',file=records)
            print('family,n,group,weight,faces',file=geometry)
            for i,(w,group) in enumerate(sorted(groups.items())):
                check(canonical(w)==w,'signed reduction')
                code=' '.join('.'.join(map(str,p)) for p in w)
                print(name,14,i,code,sep=',',file=records)
                for faces,m in group:
                    code=' '.join('.'.join(map(str,(*x,d,e))) for x,d,e in faces)
                    print(name,14,i,m,code,sep=',',file=geometry)
        print(name,'groups',len(groups),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    records(parser.parse_args().out)
