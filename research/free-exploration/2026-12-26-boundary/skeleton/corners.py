"""Endpoint contraction check. Four private slots and outgoing quaternions."""
from itertools import product


def pair(i,j):
    if i*j==0:
        return i+j,1
    if i==j:
        return 0,-1
    return 6-i-j,(1 if (i,j) in [(1,2),(2,3),(3,1)] else -1)


def conjugate(i):
    return 1 if i==0 else -1


def val(letters):
    k,a=0,1
    for x,inverse in letters:
        k,s=pair(k,x)
        a*=s*(conjugate(x) if inverse else 1)
    return a if k==0 else 0


def adj(x,y,a,b):
    # Shared links x,y outgoing at the same corner; a,b are private.
    return val(((x,1),(y,0),(a,0),(b,0)))


def opp(x,y,a,b):
    return val(((x,1),(a,0),(y,0),(b,0)))


def vector(s,t):
    i,x=pair(s,t)
    return i,x*conjugate(t)


def run():
    D=range(4)
    for x,y,p,q in product(D,repeat=4):
        i,c=vector(x,p)
        j,d=vector(y,q)
        a=sum(adj(x,y,u,v)*adj(p,q,u,v) for u,v in product(D,repeat=2))
        b=sum(opp(x,y,u,v)*opp(p,q,u,v) for u,v in product(D,repeat=2))
        if a!=4*c*d*(i==j) or b!=4*(x==p)*(y==q):
            raise ArithmeticError((x,y,p,q,a,b))
    print('same-corner and opposite-edge checks',4**4,'each')
    # Each of the four links has three perfect matchings or a four-block.
    counts={}
    for cols in product(range(4),repeat=4):
        n=[cols.count(k) for k in range(3)]
        if max(n)>2:
            continue
        k=n.count(2)
        counts[k]=counts.get(k,0)+1
        if k==2:
            if 3 in cols or sorted(n)!=[0,2,2]:
                raise ArithmeticError(cols)
    print('four events on one square after triple removal, by double-pair choices',sorted(counts.items()))


if __name__=='__main__':
    run()
