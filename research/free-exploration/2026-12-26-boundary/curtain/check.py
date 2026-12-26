"""Independent sphere integrals, finite comparison blocks and tangent checks."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import prod


def require(ok,why):
    if not ok:
        raise AssertionError(why)


@lru_cache(None)
def moment(powers):
    # A Gaussian vector divided by its independent chi radius gives S^3.
    if any(n%2 for n in powers):
        return Q()
    return Q(prod(prod(range(1,n,2)) for n in powers),prod(range(4,4+sum(powers),2)))


def basis():
    x=[tuple(int(i==j) for i in range(8)) for j in range(8)]
    u,v=[{p:Q(1)} for p in x[:4]],[{p:Q(1)} for p in x[4:]]
    yield 'scalar',add(*(mul(u[i],v[i]) for i in range(4)))
    for i,j in combinations(range(4),2):
        yield 'skew',add(mul(u[i],v[j]),mul(u[j],v[i],-1))
        yield 'sym',add(mul(u[i],v[j]),mul(u[j],v[i]))
    for i in range(1,4):
        yield 'sym',add(*(mul(u[z],v[z]) for z in range(i)),mul(u[i],v[i],-i))


def add(*terms):
    out={}
    for x in terms:
        for m,c in x.items():
            out[m]=out.get(m,0)+c
    return {m:c for m,c in out.items() if c}


def mul(x,y,factor=1):
    return add(*({tuple(a+b for a,b in zip(m,n)):factor*c*d}
                 for m,c in x.items() for n,d in y.items()))


def inner(x,y):
    return sum(c*moment(m[:4])*moment(m[4:]) for m,c in mul(x,y).items())


def blocks(x):
    first,last,zero={}, {}, {}
    for m,c in x.items():
        a,b=m[:4],m[4:]
        first=add(first,{a+(0,)*4:c*moment(b)})
        last=add(last,{(0,)*4+b:c*moment(a)})
        zero=add(zero,{(0,)*8:c*moment(a)*moment(b)})
    sub={m:-z for m,z in zero.items()}
    return [zero,add(first,sub),add(last,sub),
            add(x,zero,{m:-z for m,z in first.items()},{m:-z for m,z in last.items()})]


def harmonics():
    data=list(basis())
    W=data[0][1]
    images=[blocks(mul(f,W)) for _,f in data]
    expected={'scalar':[Q(1,4),0,0,Q(1,4)],'skew':[0,0,0,Q(1,6)],
              'sym':[0,Q(1,12),Q(1,12),Q(1,9)]}
    cases=0
    for i,(kind,f) in enumerate(data):
        n=inner(f,f)
        require(n>0,'zero basis')
        for j,(_,g) in enumerate(data):
            require(inner(f,g)==n*(i==j),'basis Gram')
            for a,b in product(range(4),repeat=2):
                want=expected[kind][a]*n*(i==j and a==b)
                require(inner(images[i][a],images[j][b])==want,(i,j,a,b))
                cases+=1
        if kind=='sym':
            for z in images[i][1:3]:
                r=mul(z,W)
                low=sum(inner(r,g)**2/inner(g,g) for _,g in data)
                require(inner(r,r)-low==inner(z,z)/6,'31 or 13')
    print('Haar Gram entries',cases,'20 and 02 high residuals',18)


def positive(G):
    a=[list(map(Q,row)) for row in G]
    require(list(zip(*a))==list(map(tuple,a)),'asymmetric')
    for j in range(len(a)):
        p=a[j][j]
        require(p>=0,(j,p))
        if p==0:
            require(not any(a[j][j:]),'null off-diagonal')
            continue
        for i in range(j+1,len(a)):
            for k in range(j+1,len(a)):
                a[i][k]-=a[i][j]*a[j][k]/p
    return min(a[i][i] for i in range(len(a)))


def compare():
    # Basis normalizations make every link coefficient rational: e.g.
    # (2,0) is the actual image of a unit traceless (1,1) vector.
    for s,b in [(Q(6,5),Q(1)),(Q(2,3),Q(5,4))]:
        h,x=4-s-b,Q(3,2)-s
        G=[[x,-b/9,-b/6,0],[-b/9,h/9,0,0],[-b/6,0,(2-s)/6,-b/36],[0,0,-b/36,h/36]]
        p=positive(G)
        k=positive([[x,-b/6],[-b/6,h/6]])
        if b==1:
            t=positive([[x,-b/2],[-b/2,h]])
        else:
            a=Q(59,500)
            t=positive([[x,-b/2,0,Q(1,4)],[-b/2,4-s,-b/2,0],
                        [0,-b/2,Q(15,2)-s-b,0],[Q(1,4),0,0,s*a*(1+a)]])
        require(min(p,k,t)>0,'lost pivot')
        print('s, final minimum pivots',s,p,k,t)
    for d,t,z in [(4,Q(11,20),1),(5,Q(3,20),1),(4,Q(2,5),Q(10,9))]:
        g=Q(6,5)
        load=z*d*Q(59,500)*(1/(g-t)+1/(g+t))
        require(load<1,'integrated tail')
        print('degree time exp-space-bound load',d,t,z,load)


def tangents():
    dot=lambda x,y:sum(a*b for a,b in zip(x,y))
    def frame(z):
        n=dot(z,z)
        v=[(1+n)/(1-n)]+[2*x/(1-n) for x in z]
        rows=[[v[j+1]/v[0]]+[Q(i==j) for i in range(3)] for j in range(3)]
        return v,rows
    states=[frame([Q(i,6) for i in xyz]) for xyz in product(range(-1,2),repeat=3)]
    for (x,U),(y,V) in product(states,repeat=2):
        c=dot(x,y)
        require(c>=1,'pairing')
        G=[[Q(i==j)-u[0]*w[0] for j,w in enumerate(U)] for i,u in enumerate(U)]
        H=[[Q(i==j)-v[0]*w[0] for j,w in enumerate(V)] for i,v in enumerate(V)]
        C=[[(dot(u,v)*c-dot(u,y)*dot(x,v))/c**2 for v in V] for u in U]
        positive([m+n for m,n in zip(G,C)]+[list(m)+n for m,n in zip(zip(*C),H)])
    print('mixed-derivative block tests',len(states)**2)


if __name__=='__main__':
    harmonics()
    compare()
    tangents()
