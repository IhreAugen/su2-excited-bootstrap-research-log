"""Second enumeration of order 14, using doubled centers and translation only.

Verify each proposed labeled word and orbit. Registry keys are lossless bytes
(42 center coordinates) rather than hashes of configurations.
"""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations,product
import argparse
import csv
from pathlib import Path

from geometry_check import (move,candidates,enlarge,translate,images,touch,witness,
                            require,decode,center)


def shell(v):
    return {move(v,i,u) for i in range(3) for u in (-1,1)}


def odd_fourteen():
    a=shell((1,1,1))
    coords=set(product(range(-3,6,2),repeat=3))-{(1,1,1)}
    out=set()
    for b,c in combinations(coords,2):
        S=a^shell(b)^shell(c)
        if len(S)==14:
            out.add(translate(S))
    return out


def bridged_twelve():
    # Enumerate a crossing face first, then the second cube from one of its edges.
    a=shell((1,1,1))
    contact=set.union(*(set(touch(x)) for x in a))
    out=set()
    for w in contact:
        for q in touch(w):
            i=next(i for i,x in enumerate(q) if not x%2)
            for s in (-1,1):
                b=shell(move(q,i,s))
                if not b&contact:
                    out.add(translate([*a,*b,w,w]))
    return out


def compressed(t):
    return bytes(q+40 for p in t for q in p)


def registry(name):
    if name=='odd14':
        return set(map(compressed,odd_fourteen()))
    if name=='bridge12':
        return set(map(compressed,bridged_twelve()))
    odd=2 if name=='pairs' else int(name[3:])
    shapes=candidates(odd)
    for n in range(odd+2,14,2):
        shapes=enlarge(shapes)
    return {compressed(translate(s+(p,p))) for s in shapes
            for p in set().union(*(touch(f) for f in set(s)))}


def examine(source,out,name):
    with (source/(name+'.in')).open() as fp:
        words={int(row['group']):decode(row['signed_words']) for row in csv.DictReader(fp)}
    classes=registry(name)
    print(name,'independent translations',len(classes),flush=True)
    grouped={i:Counter() for i in words}
    count=0
    with (source/(name+'.shapes')).open() as fp:
        for row in csv.DictReader(fp):
            i=int(row['group'])
            faces=tuple(map(center,decode(row['faces'])))
            require(witness(faces,words[i]),row)
            stock=images(faces)
            require(3*Q(row['weight'])==len(stock),row)
            count+=1
            for prop in stock:
                classes.remove(compressed(prop))
                # Count ordered pairs on the first axis in every placement.
                h=Counter(t[0] for t in prop)
                for a,ma in h.items():
                    grouped[i][0]+=ma*(ma-1)
                    for b,mb in h.items():
                        if b>a:
                            grouped[i][b-a]+=2*ma*mb
    require(not classes and all(grouped.values()),name)
    with (out/(name+'.profile')).open('x') as fp:
        for i,row in grouped.items():
            require(sum(row.values())%182==0 and max(row)<=12,i)
            print(i,*(row[h] for h in range(13)),sep=',',file=fp)
    print(name,count,'witnesses',len(words),'groups',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('families',nargs='*',default=['odd14','bridge12','odd12','odd10','odd6','pairs'])
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for name in args.families:
        examine(args.source,args.out,name)
