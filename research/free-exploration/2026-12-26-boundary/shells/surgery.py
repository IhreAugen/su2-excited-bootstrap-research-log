"""Integrate simple closed cube shells, one shared edge and an intervening doubled face.

Only the areas, geometry and group contractions enter. No reference series
is loaded in the computation functions.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations,combinations
from collections import Counter,defaultdict
from math import factorial,comb


def require(good,data):
    if not good:
        raise ArithmeticError(data)


def surface_graph(blocks):
    # A face is specified by its doubled center. Pair up geometric sides by midpoint.
    faces=set()
    for x in blocks:
        for axis in range(3):
            for sign in (-1,1):
                c=tuple(2*t+1+sign*(axis==i) for i,t in enumerate(x))
                faces.symmetric_difference_update([c])
    edges=defaultdict(list)
    for p,c in enumerate(sorted(faces)):
        for i,t in enumerate(c):
            if t%2:
                for sign in (-1,1):
                    mid=tuple(y+sign*(i==j) for j,y in enumerate(c))
                    edges[mid].append(p)
    n=len(faces)
    require(len(edges)==2*n and all(len(pair)==2 for pair in edges.values()),blocks)
    graph=[0]*n
    for i,j in edges.values():
        graph[i]|=1<<j
        graph[j]|=1<<i
    require(all(m.bit_count()==4 for m in graph),graph)
    return graph


def cut_sizes(graph):
    cut=[0]*(1<<len(graph))
    for s in range(1,len(cut)):
        bit=s&-s
        i=bit.bit_length()-1
        cut[s]=cut[s^bit]+4-2*(graph[i]&s).bit_count()
    require(min(cut[1:-1])>=4 and cut[-1]==0,'cuts')
    return cut


def integral(graph,g=Q(3,4)):
    n=len(graph)
    cuts=cut_sizes(graph)
    values=[Q(1)]
    for s in range(1,len(cuts)):
        y=Q(0)
        t=s
        while t:
            bit=t&-t
            y+=values[s^bit]
            t^=bit
        values.append(y/(g*cuts[s]) if cuts[s] else y)
    return values[-1]*Q(4)**(1-n)


def evaluate(f):
    return sum(c*factorial(k)/p**(k+1) for (p,k),c in f.items() if c)


def product_poly(f,g):
    out=defaultdict(Q)
    for (p,i),x in f.items():
        for (q,j),y in g.items():
            out[p+q,i+j]+=x*y
    return out


def volterra(f,rate):
    # convolution with the causal exponential exp(-rate*t)
    out=defaultdict(Q)
    for (p,k),x in f.items():
        if p==rate:
            out[p,k+1]+=x/(k+1)
        else:
            for i in range(k+1):
                y=x*factorial(k)/factorial(k-i)/(p-rate)**(i+1)
                out[p,k-i]-=y
                if k==i:
                    out[rate,0]+=y
    return {key:x for key,x in out.items() if x}


def density(graph,g=Q(3,4)):
    """One specified edge of a cube. Group permutations by their interior cuts."""
    n=len(graph)
    cuts=cut_sizes(graph)
    second=next(i for i in range(n) if graph[0]>>i&1)
    weight=Counter()
    for perm in permutations(range(n)):
        factor=Q(4)**(1-n)
        gaps=[]
        mask=0
        for p in perm[:-1]:
            mask|=1<<p
            if (mask&1)^((mask>>second)&1):
                gaps.append(g*cuts[mask])
            else:
                factor/=g*cuts[mask]
        weight[tuple(sorted(gaps))]+=factor
    out=Counter()
    for rates,x in weight.items():
        f={(rates[0],0):x}
        for rate in rates[1:]:
            f=volterra(f,rate)
        out.update(f)
    result={key:x for key,x in out.items() if x}
    require(evaluate(result)==integral(graph,g),'marginal integrates to shell pressure')
    return result


def connect(f):
    """v -> int f(u) [int overlap_cov(u,v,w)dw]du, H(0)=H'(0)=0."""
    dd=defaultdict(Q)
    for (p,k),x in f.items():
        for i in range(k+1):
            c=x*comb(k,i)*factorial(i+1)/p**(i+2)
            dd[p-Q(3,2),k-i]+=Q(9,16)*c
            dd[p+Q(1,2),k-i]+=Q(3,16)*c
    return volterra(volterra(dd,Q(0)),Q(0))


def computation():
    a,b,c,d=(0,0,0),(1,0,0),(2,0,0),(1,1,0)
    pressure={}
    for name,blocks in [('cube',[a]),('double',[a,b]),('straight',[a,b,c]),('bent',[a,b,d])]:
        pressure[name]=integral(surface_graph(blocks))
    f=density(surface_graph([a]))
    h=connect(f)
    pressure['edge']=evaluate(product_poly(f,h))
    pressure['bridge']=evaluate(product_poly(product_poly(h,h),{(Q(3),0):Q(1,4)}))
    return f,pressure


if __name__=='__main__':
    f,pressure=computation()
    for key,val in sorted(f.items()):
        print('F',*key,val)
    for name,v in pressure.items():
        print(name,v,f'{float(v):.12g}')
