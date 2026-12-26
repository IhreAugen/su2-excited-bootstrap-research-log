"""Independent finite checks of the electric identity and the nonbacktracking sum.

Part 1 uses the real coordinate action of left derivatives on four tangent columns.
Part 2 tests arbitrary lattice vector fields, and separately exact transported Gauss fields.
"""
from itertools import product
from fractions import Fraction as Q
from algebra import (I,E,mul,bar,add,dot,path,scale,derivative,check,unit,rng)
from geometry import move

ZERO=(0,0,0,0)


def coordinates(q):
    v=path(q)
    total=[ZERO]*3
    r=Q(0)
    for j in range(len(q)):
        m=[derivative(q,j,t) for t in E]
        for a in m:
            check(dot(v,a)==0,'unit')
        for a,t in enumerate(E):
            y=mul(mul(path(q[:j]),t),bar(path(q[:j])))
            check(m[a]==mul(y,v),'tangent frame')
            # Real link momenta. No target sum enters this quadratic form.
            mag=Q(rng.randint(-3,3),8)
            total[0]=add(total[0],scale(m[a],mag))
            total[1]=add(total[1],scale(y,mag))
            total[2]=add(total[2],scale(mul(bar(v),m[a]),mag))
    r=dot(total[0],total[0])
    check(r==dot(total[1],total[1])==dot(total[2],total[2]),'quadratic form')
    # Second derivatives contracted with P. Same-link rotations are ordered.
    for i,j in product(range(len(q)),repeat=2):
        for a,b in product(E,repeat=2):
            word=q[:]
            if i==j:
                word[i]=mul(a,mul(b,word[i]))
            else:
                word[i]=mul(a,word[i]);word[j]=mul(b,word[j])
            check(dot(v,path(word))==-dot(derivative(q,i,a),derivative(q,j,b)),
                  'contact term')


def ad(u,x):return mul(u,mul(x,bar(u)))


def flow(L,singlet):
    # Test a vector field not necessarily arising from a wavefunction.
    sites=list(product(range(L),repeat=3))
    edges=[(x,i) for x in sites for i in range(3)]
    if singlet:
        # Zero-divergence circulations on many elementary faces in a nonconstant
        # pure-gauge frame. Distinct vector directions need not commute.
        h={x:unit() for x in sites}
        a={e:ZERO for e in edges}
        for v in sites:
            for i,j in [(0,1),(0,2),(1,2)]:
                y=scale(E[rng.randrange(3)],rng.randint(-2,2))
                for e,w in [((v,i),1),((v,j),-1),((move(v,i,1,L),j),1),
                            ((move(v,j,1,L),i),-1)]:
                    a[e]=add(a[e],scale(y,w))
        u={(v,i):mul(h[v],bar(h[move(v,i,1,L)])) for v,i in edges}
        a={(v,i):ad(h[v],a[v,i]) for v,i in edges}
    else:
        basis=[I,*E,(Q(1,2),)*4]
        u={e:rng.choice(basis) for e in edges}
        a={e:(0,*[rng.randrange(-3,4) for _ in E]) for e in edges}
    adj={v:[] for v in sites}
    for v,i in edges:
        w=move(v,i,1,L)
        y,t=u[v,i],a[v,i]
        adj[v].append((w,y,t))
        adj[w].append((v,bar(y),scale(ad(bar(y),t),-1)))
    G={v:tuple(map(sum,zip(*(t for w,y,t in adj[v]))) ) for v in sites}
    N=Q(len(edges))
    K=sum(dot(t,t) for t in a.values())/(4*N)
    J=sum(dot(t,t) for t in G.values())/(4*N)
    if singlet:check(J==0,'Gauss')
    C=sum(dot(G[v],ad(y,G[w])) for v in sites for w,y,t in adj[v])/(4*N)
    check(abs(C)<=6*J,'mixed charge')
    expected=[K,(12*K-J)/5,(97*K-12*J-C)/25]
    accum=[Q(0)]*3
    count=[0]*3
    def extend(v,last,q,x,d):
        if d==3:return
        for w,y,t in adj[v]:
            if w==last:continue
            value=add(x,ad(q,t))
            accum[d]+=dot(value,value)
            count[d]+=1
            extend(w,v,mul(q,y),value,d+1)
    for v in sites:extend(v,None,I,ZERO,0)
    actual=[t/(4*n) for t,n in zip(accum,count)]
    check(actual==expected,'all nonbacktracking words')
    print('L',L,'Gauss',singlet,'paths',count,'K J C',K,J,C,'averages',*actual)


if __name__=='__main__':
    for n in (1,2,3,4):
        for i in range(3):coordinates([unit() for j in range(n)])
        print('word length',n,'coordinate, frame and second derivative checks exact')
    flow(4,False)
    flow(4,True)
