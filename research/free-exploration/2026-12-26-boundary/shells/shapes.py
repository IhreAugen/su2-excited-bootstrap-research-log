"""Count incidence pairs in finite polycube boundaries with an area cutoff."""
from collections import Counter,defaultdict
from itertools import combinations,product
from math import isqrt

def require(ok,data):
    if not ok:
        raise ArithmeticError(data)


def growth(S):
    for x in S:
        for i in range(3):
            for delta in [-1,1]:
                p=x[:i]+(x[i]+delta,)+x[i+1:]
                if p in S:
                    continue
                if p>(0,0,0):
                    yield S|{p}
                else:
                    yield frozenset([(0,0,0)]+[(a-p[0],b-p[1],c-p[2]) for a,b,c in S])


def projection(S):
    return sum(len({p[:i]+p[i+1:] for p in S}) for i in range(3))


def faces(S):
    # (normal direction, integer corner)
    return {(i, x[:i]+(x[i]+sign,)+x[i+1:]) for x in S
            for i in range(3) for sign in [0,1]
            if x[:i]+(x[i]+2*sign-1,)+x[i+1:] not in S}


def classify(F):
    # primal edge -> incident faces and dual adjacency
    edges=defaultdict(list)
    for i,x in F:
        for j in range(3):
            if j!=i:
                for sign in (0,1):
                    edges[3-i-j,x[:j]+(x[j]+sign,)+x[j+1:]].append((i,x))
    if any(len(ps)!=2 for ps in edges.values()):
        return
    flat=sum(i==j for ((i,_),(j,_)) in edges.values())
    adj=defaultdict(list)
    for p,q in edges.values():
        adj[p].append(q)
        adj[q].append(p)
    root=next(iter(F))
    reached={root}
    todo=[root]
    while todo:
        p=todo.pop()
        for q in adj[p]:
            if q not in reached:
                todo.append(q)
                reached.add(q)
    if len(reached)==len(F):
        return len(edges)-flat,flat


def count(limit):
    bend,flat,shapes=Counter(),Counter(),Counter()
    vol_max=isqrt(limit**3//216)
    current={frozenset([(0,0,0)])}
    for k in range(1,vol_max+1):
        kept=0
        for S in current:
            F=faces(S)
            n=len(F)
            if n>limit:
                continue
            hit=classify(F)
            if hit:
                b,f=hit
                kept+=1
                bend[n]+=b
                flat[n]+=f
                shapes[n]+=1
        print('volume',k,'projection filter',len(current),'accepted',kept,flush=True)
        if k<vol_max:
            current={P for S in current for P in growth(S) if 2*projection(P)<=limit}
    result={}
    for n,m in sorted(shapes.items()):
        b,f=bend[n],flat[n]
        require(b+f==2*n*m and b%12==f%6==0,(n,b,f,m))
        result[n]=(m,b//12,f//6)
        print('area',n,'boundaries',m,'corner',b//12,'flat',f//6)
    return result


if __name__=='__main__':
    count(30)
