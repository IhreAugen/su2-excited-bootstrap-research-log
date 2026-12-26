"""Local path and cycle decomposition for an open complex of doubled faces."""
from collections import Counter,defaultdict
from itertools import product,combinations
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import csv


def faces(row):
    return tuple(tuple(map(int,t.split('.'))) for t in row['faces'].split())


def corners(p):
    x=p[:3]
    i,j=p[3:]
    y=tuple(a+(k==i) for k,a in enumerate(x))
    z=tuple(a+(k==j) for k,a in enumerate(x))
    t=tuple(a+(k in (i,j)) for k,a in enumerate(x))
    return (x,y),(x,z),(y,t),(z,t)


def geometry(shape,closed=False):
    if set(Counter(shape).values())!={2}:
        return
    vertices=defaultdict(list)
    links=defaultdict(list)
    for f,p in enumerate(sorted(set(shape))):
        for e in corners(p):
            links[e].append(f)
    if any(len(v)>2 for v in links.values()) or (not closed and all(len(v)==2 for v in links.values())):
        return
    edges=[]
    for e,pair in sorted(links.items()):
        if len(pair)==2:
            for v in e:
                vertices[v].append(len(edges))
            edges.append(tuple(pair))
    rings=[]
    for star in vertices.values():
        left=set(star)
        while left:
            comp={left.pop()}
            group=set(edges[next(iter(comp))])
            while True:
                nxt={e for e in left if group.intersection(edges[e])}
                if not nxt:
                    break
                comp.update(nxt)
                left.difference_update(nxt)
                for i in nxt:
                    group.update(edges[i])
            if len(comp)==len(group):
                rings.append(tuple(sorted(comp)))
            elif len(comp)+1!=len(group):
                raise ArithmeticError('vertex has degree at most two')
    return len(shape)//2,tuple(edges),tuple(sorted(rings))


def scan(path):
    out=defaultdict(list)
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if row['family']=='pairs':
                g=geometry(faces(row))
                if g:
                    out[int(row['n']),int(row['group'])].append((Q(row['weight']),g))
    return out


def check(data,path):
    with path.open() as stream:
        values={(int(r['n']),int(r['group'])):Q(r['coefficient']) for r in csv.DictReader(stream) if r['family']=='pairs'}
    counts=Counter()
    pressure=Counter()
    for key,row in data.items():
        if values[key]<=0:
            raise ArithmeticError((key,values[key]))
        for wt,(n,edges,rings) in row:
            counts[2*n,bool(rings),len(edges)>=n]+=1
            pressure[2*n,bool(rings),len(edges)>=n]+=wt*values[key]
    print('families',len(data),'shapes',sum(counts.values()))
    for (order,angle,cycle),m in sorted(counts.items()):
        label='corner' if angle else ('global' if cycle else 'tree')
        print(order,label,m,'pressure',f'{float(pressure[order,angle,cycle]):.12g}')


if __name__=='__main__':
    bulk=Path(__file__).resolve().parent.parent/'bulk'
    check(scan(bulk/'shapes.csv'),bulk/'words.csv')
