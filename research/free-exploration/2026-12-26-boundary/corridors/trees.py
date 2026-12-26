"""Direct interval integration for every tree of two-event faces in the bulk table.

Solve a second order scalar kernel equation with zero initial value and
derivative. There are no trace, wavefunction or orbit modules in this script.
"""
import csv
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import comb,factorial
from pathlib import Path


def sides(p):
    x=tuple(p[:3])
    i,j=p[3:]
    def move(k):
        return tuple(t+(d==k) for d,t in enumerate(x))
    return frozenset(((x,i),(x,j),(move(i),j),(move(j),i)))


def rooted(faces):
    counts=Counter(faces)
    if any(m!=2 for m in counts.values()):
        return None
    edges={q:sides(q) for q in counts}
    graph={q:{p for p,t in edges.items() if q!=p and edges[q]&t} for q in counts}
    if sum(map(len,graph.values()))!=2*(len(counts)-1):
        return None
    def visit(v,parent):
        return tuple(sorted(visit(child,v) for child in graph[v] if child!=parent))
    # The geometry table is independently checked for connectivity.
    return visit(max(graph,key=lambda q:len(graph[q])),None)


def product(f,g):
    h=defaultdict(Q)
    for (p,k),c in f.items():
        for (q,j),d in g.items():
            h[p+q,k+j]+=c*d
    return {key:v for key,v in h.items() if v}


@lru_cache(None)
def at(node):
    f={(Q(0),0):Q(1)}
    for child in node:
        f=product(f,message(child))
    return f


@lru_cache(None)
def message(node):
    # H = T f, H''(u) = f_link''(u)/4 * int_u^inf (v-u)exp(-3v) f(v) dv
    second=defaultdict(Q)
    for (p,k),c in at(node).items():
        for m in range(k+1):
            z=c*comb(k,m)*factorial(m+1)/(3+p)**(m+2)
            second[p+Q(3,2),k-m]+=z*Q(9,64)
            second[p+Q(7,2),k-m]+=z*Q(3,64)
    for _ in range(2):
        # integrate each x^k exp(-p*x) from 0 to u
        out=defaultdict(Q)
        for (p,k),c in second.items():
            if not p:
                out[p,k+1]+=c/(k+1)
            else:
                for m in range(k+1):
                    term=c*factorial(k)/factorial(k-m)/p**(m+1)
                    out[p,k-m]-=term
                    if m==k:
                        out[Q(0),0]+=term
        second=out
    return dict(second)


def compute(node):
    return sum(c*factorial(k)/(3+p)**(k+1) for (p,k),c in at(node).items())/4


def table(s):
    with open(Path(__file__).parent.parent/'bulk'/(s+'.csv')) as data:
        yield from csv.DictReader(data)


def run():
    ref={(int(r['n']),r['group']):Q(r['coefficient']) for r in table('words') if r['family']=='pairs'}
    totals=Counter()
    groups=defaultdict(set)
    sums=defaultdict(Q)
    peaks=Counter()
    for row in table('shapes'):
        if row['family']!='pairs':
            continue
        faces=[tuple(map(int,s.split('.'))) for s in row['faces'].split()]
        key=rooted(faces)
        if key is None:
            continue
        n=len(faces)
        v=compute(key)
        if v!=ref[n,row['group']]:
            raise ArithmeticError((row,key,v))
        peaks[n]=max(peaks[n],len(key))
        totals[n]+=1
        groups[n].add(row['group'])
        sums[n]+=Q(row['weight'])*v
    for n,count in sorted(totals.items()):
        print(n,count,'shapes',len(groups[n]),'words','degree <=',peaks[n],
              'pressure',sums[n])
    print('all',sum(totals.values()),'shapes agree')


if __name__=='__main__':
    run()
