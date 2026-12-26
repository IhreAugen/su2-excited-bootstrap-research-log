"""Compare moment partitions to uncontracted and contracted graphs with optional bridges."""
from itertools import combinations,product
from math import factorial


def require(q,msg):
    if not q:
        raise ArithmeticError(msg)


def partitions(n):
    if n==1:
        yield (0,)
        return
    for s in partitions(n-1):
        for j in range(max(s)+2):
            yield s+(j,)


def part_value(n,fixed,bridges):
    ans=0
    for p in partitions(n):
        if all(p[x]==p[y] for x,y in fixed):
            q=(-1)**max(p)*factorial(max(p))
            for x,y,a,b in bridges:
                q*=a+(b if p[x]==p[y] else 0)
            ans+=q
    return ans


def join(labels,x,y):
    i,j=labels[x],labels[y]
    return [i if z==j else z for z in labels]


def trees(n,fixed,bridges):
    s=list(range(n))
    for x,y in fixed:
        s=join(s,x,y)
    size=len(set(s))-1
    ans=0
    for subset in combinations(range(len(bridges)),size):
        vertices=s
        val=1
        for i,(x,y,a,b) in enumerate(bridges):
            if i in subset:
                if vertices[x]==vertices[y]:
                    val=0
                    break
                vertices=join(vertices,x,y)
                val*=b
            else:
                val*=a+b if vertices[x]==vertices[y] else a
        if len(set(vertices))==1:
            ans+=val
    return ans


def run():
    count=0
    for n in range(1,5):
        # A fixed face graph and an independent choice of bridges can
        # produce loops and parallel edges after contraction.
        edges=list(combinations(range(n),2))
        for take in product((0,1),repeat=len(edges)):
            fixed=[xy for xy,t in zip(edges,take) if t]
            for use in product((0,1),repeat=len(edges)):
                bridges=[(x,y,7+i,(-1)**i*(i+2)) for i,(x,y) in enumerate(edges) if use[i]]
                lhs=part_value(n,fixed,bridges)
                for order in (bridges,bridges[::-1]):
                    require(lhs==trees(n,fixed,order),(n,fixed,order))
                    count+=1
    print('partition / contracted spanning tree identities checked',count)
    # p,m,q: divide by the common scalar one-point product first.
    for a,b,c in product(range(-2,4),repeat=3):
        got=part_value(3,[],[(0,1,1,a),(1,2,1,b),(0,2,1,c)])
        require(got==a*b*(1+c)+(a+b)*c,'belt cumulant')
    print('three-face polynomial checks',6**3)


if __name__=='__main__':
    run()
