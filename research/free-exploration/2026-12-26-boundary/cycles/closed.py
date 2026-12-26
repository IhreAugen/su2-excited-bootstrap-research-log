"""Full doubled cube. Remove the intermediate two-sheet vacuum and rejoin by renewal."""
import csv
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
from renewal import compute,require
from geometry import geometry,faces


def single_layer(n,links,cycles):
    # Compute (T(0),T'(0)) without any normalization of the two time sheets.
    full=(1<<n)-1
    w=[(Q(1),Q(0))]
    for s in range(1,full+1):
        a,b=map(sum,zip(*(w[s^(1<<i)] for i in range(n) if s>>i&1)))
        if s!=full:
            rate=Q(3,4)*sum(((s>>i)^(s>>j))&1 for i,j in links)
            a/=rate
            b=(b-a)/rate
        w.append((a,b))
    color=Q(2)**(len(cycles)-3*n)
    return color*a,color*b


def cube():
    ps=[]
    for i,j in combinations(range(3),2):
        for d in range(2):
            ps.extend([tuple(d*(k not in (i,j)) for k in range(3))+(i,j)]*2)
    g=geometry(ps,closed=True)
    require((g[0],len(g[1]),len(g[2]))==(6,12,8),g)
    a,b=single_layer(*g)
    print('single sheet',a,b,flush=True)
    _,unjoined=compute(g)
    value=unjoined+a*b
    print('open pieces only',unjoined)
    print('rejoining',a*b)
    print('complete',value,f'{float(value):.12g}')
    return tuple(sorted(ps)),value


if __name__=='__main__':
    target,value=cube()
    base=Path(__file__).resolve().parent.parent/'bulk'
    with (base/'shapes.csv').open() as stream:
        group,=[r['group'] for r in csv.DictReader(stream) if tuple(sorted(faces(r)))==target]
    with (base/'words.csv').open() as stream:
        expect,=[Q(r['coefficient']) for r in csv.DictReader(stream)
                 if (r['family'],r['n'],r['group'])==('pairs','12',group)]
    require(value==expect,(value,expect))
    print('double cube matched',group)
