"""Independent finite geometry tests. Requires Python 3.10+ only.
The geometry is embedded in Z^d. Enumeration is not a proof for general size.
"""
from itertools import combinations,product
from fractions import Fraction
from collections import defaultdict,Counter

def need(x):
    if not x: raise ArithmeticError("shell mismatch")

def step(u,a,j=1):
    v=list(u); v[a]+=j
    return tuple(v)

def link(u,v):
    return tuple(sorted((u,v)))

def line(x,direction,dist):
    return frozenset(link(step(x,direction,i),step(x,direction,i+1)) for i in range(dist))

def cell(x,i,j):
    y=step(x,i); z=step(x,j); w=step(y,j)
    return frozenset([link(x,y),link(y,w),link(w,z),link(z,x)])

def diagram(m,n,d):
    x=(0,)*d
    H=line(x,0,m)|line(step(x,1,n),0,m)
    V=line(x,1,n)|line(step(x,0,m),1,n)
    states={}
    for string in (0,1):
        for a in range(1,d):
            for sign in [-1,1]:
                for i,j in combinations(range(m+1),2):
                    e=H
                    for k in range(i,j):
                        start=step(step(x,0,k),1,n*string)
                        if sign<0: start=step(start,a,-1)
                        e=e^cell(start,0,a)
                    need(len(e)==2*m+2 and e not in states)
                    states[e]=(string,a,sign,i,j)
    if n==m+1: states[V]=('vertical',)
    allp=set()
    for S in states:
        for u,v in S:
            i=next(k for k in range(d) if u[k]!=v[k])
            for j in range(d):
                if i!=j:
                    allp.add(cell(u,i,j)); allp.add(cell(step(u,j,-1),i,j))
    # First-order adjacency via symmetric differences. Compare with two walkers.
    edges=Counter()
    for A,B in combinations(states,2):
        u,v=states[A],states[B]
        touch=(A^B) in allp
        if V in (A,B):
            w=v if A==V else u
            expected=(m,n)==(1,2) and w[1]==1 and w[2]==1-2*w[0]
            val=Fraction(1,8)
        else:
            expected=u[:3]==v[:3] and abs(u[3]-v[3])+abs(u[4]-v[4])==1
            val=Fraction(1,4)
        need(touch==expected)
        if touch: edges[val]+=1
    need(len(states)==2*(d-1)*m*(m+1)+(n==m+1))
    need(edges[Fraction(1,8)]==2*((m,n)==(1,2)))
    return len(states),edges

def brute_shells(m,n,d):
    """Enumerate all open simple paths for the three pairings within the shell."""
    origin=(0,)*d; right=step(origin,0,m)
    points=[origin,right,step(origin,1,n),step(right,1,n)]
    dist=lambda x,y:sum(abs(a-b) for a,b in zip(x,y))
    def paths(x,y,r,visited):
        if dist(x,y)>r: return
        if x==y:
            yield frozenset()
            return
        for i,z in product(range(d),(-1,1)):
            a=step(x,i,z)
            if a in visited: continue
            for seq in paths(a,y,r-1,visited|{a}):
                yield seq|{link(x,a)}
    cap=2*m+2
    rows=defaultdict(set)
    for k in range(1,4):
        s,t=[points[j] for j in range(1,4) if j!=k]
        for P in paths(origin,points[k],cap-dist(s,t),{origin}):
            for Q in paths(s,t,cap-len(P),{s}):
                if P.isdisjoint(Q): rows[len(P|Q)].add(P|Q)
    need(set(rows)=={2*m,cap} and len(rows[2*m])==1)
    return len(rows[cap])

if __name__=='__main__':
    for d in (2,3):
        for m in range(1,7):
            for n in (m+1,m+2,m+4):
                dim,edges=diagram(m,n,d)
                num=brute_shells(m,n,d)
                need(num==dim)
                print("d=%d m=%d n=%d rank=%d within-pair edges=%d opposite-pair edges=%d"%(
                    d,m,n,dim,edges[Fraction(1,4)],edges[Fraction(1,8)]))
    print("All 36 first-excited geometry checks passed.")
