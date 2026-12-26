"""Check the threshold inequalities by integer enumeration on small labelled graphs."""
from itertools import combinations
from collections import Counter


def bits(s):
    while s:
        x=s&-s
        yield x.bit_length()-1
        s-=x


def subsets(s):
    t=s
    while True:
        yield t
        if not t:
            break
        t=s&(t-1)


def rank(n,edges,mask,root=0):
    pieces=[root]+[1<<i for i in range(n) if not root>>i&1] if root else [1<<i for i in range(n)]
    start=len(pieces)
    for k in bits(mask):
        a,b=edges[k]
        x,y=next(i for i in pieces if i>>a&1),next(i for i in pieces if i>>b&1)
        if x!=y:
            pieces.remove(x)
            pieces.remove(y)
            pieces.append(x|y)
    return start-len(pieces)


def forests(n,edges,H,root=0):
    k=n-(root.bit_count() if root else 1)
    for ids in combinations(bits(H),k):
        mask=sum(1<<i for i in ids)
        if rank(n,edges,mask,root)==k:
            yield mask


def check(n):
    edges=tuple(combinations(range(n),2))
    count=trials=0
    for H in subsets((1<<len(edges))-1):
        if H.bit_count()<n-1 or H.bit_count()>2*n-2:
            continue
        if rank(n,edges,H)!=n-1:
            continue
        degree=Counter(i for j in bits(H) for i in edges[j])
        root=sum(1<<i for i in range(n) if degree[i]<4)
        if max(degree.values())>4 or not root:
            continue
        trees=list(forests(n,edges,H))
        double={x&y for x in trees for y in trees if x|y==H}
        if not double:
            raise ArithmeticError(('no tree cover',H))
        options=list(forests(n,edges,H,root))
        for X in subsets(H):
            u=min((D&X).bit_count() for D in double)
            v=min((T&X).bit_count() for T in options)
            if u+6*v>3*X.bit_count():
                raise ArithmeticError((H,X,u,v))
            trials+=1
        count+=1
    print('vertices',n,'connected graphs',count,'threshold subsets',trials)


if __name__=='__main__':
    for n in range(2,6):
        check(n)
