"""Check all data used by earlier martingale differences, including adjacent edges."""
from random import Random
from collections import defaultdict
from itertools import product


def run(L,seed):
    rng=Random(seed)
    def edge(x,y):
        return tuple(sorted((x,y)))
    table=[[min(abs(i-j),L-abs(i-j)) for j in range(L)] for i in range(L)]
    def distance(x,y):
        return table[x[0]][y[0]]+table[x[1]][y[1]]
    points=list(product(range(L),repeat=2))
    faces=defaultdict(set)
    adj=defaultdict(list)
    for i,j in points:
        a,b=(i+1)%L,(j+1)%L
        w=[(i,j),(a,j),(a,b),(i,b),(i,j)]
        es=[edge(x,y) for x,y in zip(w,w[1:])]
        for e in es:
            faces[e].update(es)
            x,y=e
            adj[x].append(y)
            adj[y].append(x)
    root=(0,0)
    path={root:()}
    active=[root]
    while active:
        x=active.pop(0 if seed==0 else rng.randrange(len(active)))
        rng.shuffle(adj[x])
        for y in adj[x]:
            if y in path:
                continue
            path[y]=path[x]+(edge(x,y),)
            active.append(y)
    if len(path)!=L*L or max(map(len,faces.values()))!=7:
        raise ArithmeticError('geometry')
    r=0
    count=shared=0
    while r<max(map(len,path.values())):
        s=max(1,2*r)
        groups=[]
        for i in sorted(points,key=lambda x:len(path[x])):
            if len(path[i])<=r:
                continue
            if 2*s+4>=2*(L//2):
                groups.append([i])
                continue
            for group in groups:
                if all(distance(i,j)>2*s+4 for j in group):
                    group.append(i)
                    break
            else:
                groups.append([i])
        for group in groups:
            seen=set()
            for i in group:
                p=path[i]
                if seen.intersection(p[-s:]):
                    raise ArithmeticError((L,r,s,i))
                shared+=int(bool(seen.intersection(p)))
                count+=1
                for d in (r,s):
                    end=max(0,len(p)-d)
                    seen.update(p[:end])
                    for e in p[end:]:
                        seen.update(faces[e])
        r=s
    print('period',L,'seed',seed,'targets',count,'visible overlap allowed',shared)


if __name__=='__main__':
    for L in (13,16,25,32):
        for seed in (0,7,19):
            run(L,seed)
