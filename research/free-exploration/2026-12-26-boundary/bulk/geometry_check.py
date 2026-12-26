"""Audit the geometry, word reductions and reported sums independently.

Use doubled face centers. Generate *all* translation classes by shared
midpoints, without factoring rotations or reflections in the enumeration.
Every proposed signed word identification is tested by finding a witness.
"""
import csv
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import permutations,product


def require(test,context):
    if not test:
        raise ArithmeticError(context)


def move(x,i,dx):
    y=list(x)
    y[i]+=dx
    return tuple(y)


def center(data):
    x,y,z,i,j=data
    return tuple(2*t+int(d==i or d==j) for d,t in enumerate((x,y,z)))


@lru_cache(None)
def word(c):
    i,j=[i for i,x in enumerate(c) if x%2]
    return ((move(c,j,-1),1),(move(c,i,1),1),
            (move(c,j,1),-1),(move(c,i,-1),-1))


@lru_cache(None)
def touch(c):
    return frozenset(move(mid,k,v) for mid,s in word(c)
                     for k,x in enumerate(mid) if x%2==0 for v in (-1,1))


def translate(faces):
    # The least face center modulo even translation fixes the origin.
    a,b,c=min(faces)
    a-=a%2
    b-=b%2
    c-=c%2
    return tuple(sorted((x-a,y-b,z-c) for x,y,z in faces))


def candidates(odd):
    if odd==2:
        return {(a,a) for a in set(permutations((1,1,0)))}
    def surface(c):
        return {move(c,i,s) for i in range(3) for s in (1,-1)}
    first=surface((1,1,1))
    if odd==6:
        return {translate(first)}
    seeds=set()
    for v in product((-1,1,3),repeat=3):
        items=first ^ surface(v)
        if len(items)==odd:
            marked={min(items)}
            while True:
                larger=marked|set().union(*(touch(x)&items for x in marked))
                if marked==larger:
                    break
                marked=larger
            if marked==items:
                seeds.add(translate(items))
    return seeds


def enlarge(previous):
    return {translate(shape+(a,a)) for shape in previous
            for a in set().union(*(touch(p) for p in shape))}


def images(faces):
    return {translate([tuple(u[k]*s for k,s in zip(order,sign)) for u in faces])
            for order in permutations(range(3))
            for sign in product((-1,1),repeat=3)}


def witness(faces,words):
    """Backtrack through independent choices of edge labels, signs and trace order."""
    left=Counter(faces)
    right=Counter(words)
    val=Counter(m for f in faces for m,s in word(f))
    mult=Counter(abs(z) for w in words for z in w)
    if sorted(left.values())!=sorted(right.values()) or sorted(val.values())!=sorted(mult.values()):
        return False

    def solve(fs,ws,assigned):
        if not fs:
            return not ws
        f=max(fs,key=lambda f:(sum(m in assigned for m,s in word(f)),left[f],f))
        for w in sorted(ws):
            if left[f]!=right[w]:
                continue
            for line in (w,tuple(-x for x in w[::-1])):
                for k in range(4):
                    proposed=assigned.copy()
                    for (m,s),z in zip(word(f),line[k:]+line[:k]):
                        if val[m]!=mult[abs(z)] or proposed.setdefault(m,z*s)!=z*s:
                            break
                    else:
                        if len(set(map(abs,proposed.values())))!=len(proposed):
                            continue
                        if solve(fs-{f},ws-{w},proposed):
                            return True
        return False
    return solve(set(left),set(right),{})


def read(name):
    with open(name+'.csv',newline='') as data:
        yield from csv.DictReader(data)


def decode(raw):
    return tuple(tuple(map(int,w.split('.'))) for w in raw.split())


def run():
    data={}
    for r in read('words'):
        index=r['family'],int(r['n']),int(r['group'])
        require(index not in data,index)
        data[index]=decode(r['signed_words']),Fraction(r['coefficient'])
    groups=defaultdict(list)
    for r in read('shapes'):
        groups[r['family'],int(r['n'])].append((int(r['group']),Fraction(r['weight']),
                                                tuple(map(center,decode(r['faces'])))))
    volume=defaultdict(Fraction)
    size=defaultdict(Fraction)
    modes=defaultdict(Fraction)
    used=set()
    for odd in (2,6,10,12):
        family='pairs' if odd==2 else 'odd'+str(odd)
        independent=candidates(odd)
        for n in range(odd,13,2):
            if n>odd:
                independent=enlarge(independent)
            unseen=independent.copy()
            rows=groups.pop((family,n))
            for group,scale,faces in rows:
                key=family,n,group
                words,c=data[key]
                require(n==len(words)==len(faces) and witness(faces,words),key)
                used.add(key)
                imgs=images(faces)
                require(scale*3==len(imgs) and imgs.issubset(unseen),(key,faces))
                unseen.difference_update(imgs)
                # Look only at the x axis, in every physical placement.
                counts=Counter()
                for shape in imgs:
                    x=[p[0] for p in shape]
                    for i,a in enumerate(x):
                        for b in x[:i]:
                            counts[abs(a-b)]+=2
                size[n]+=abs(c)*scale
                for t in (family,'all'):
                    volume[n,t]+=c*scale
                    for h,m in counts.items():
                        modes[n-2,t,h]+=c*m/3
            require(not unseen,(family,n,len(unseen)))
            print(family,n,len(independent),'translations',len(rows),'witnesses',flush=True)
    require(not groups and used==set(data),'inputs')
    for r in read('energy'):
        n=int(r['n'])
        require(Fraction(r['P'])==volume.pop((n,r['kind'])),r)
        if r['kind']=='all':
            require(Fraction(r['abs_orbit_sum'])==size.pop(n),r)
    for r in read('axis'):
        index=int(r['n']),r['kind'],int(r['twice_separation'])
        require(Fraction(r['static'])==modes.pop(index),r)
    require(not (volume or modes or size),'outputs')
    print(len(used),'groups covered, energy, absolute sums and x-axis coefficients agree')


if __name__=='__main__':
    run()
