"""Twisted time gluing for SU(2), plus an independent small Z2 trace audit.

The auxiliary discrete group only checks Fourier bookkeeping. It is not an SU(2)
approximation and none of its weights enter the theorem.
"""
from itertools import product,combinations
from collections import Counter
from cut import unit,bar,path,check


def glue(shape,shift):
    sites=list(product(*(range(x) for x in shape)))
    edge={(v,a):unit() for v in sites for a in range(4)}
    def step(v,a):
        return tuple((u+(a==j)+(shift[j] if a==3 and v[3]==shape[3]-1 else 0))%shape[j]
                     for j,u in enumerate(v))
    def flip(v,a,tau):
        return -1 if a!=3 and v[3]==shape[3]-1 and v[a]==shape[a]-1 and tau[a] else 1
    check(all(step(step(v,i),j)==step(step(v,j),i) for v in sites
              for i,j in combinations(range(4),2)),'plaquette closure')
    count=0
    for v in sites:
        for i,j in combinations(range(4),2):
            A,B=edge[v,i],edge[step(v,i),j]
            C,D=edge[step(v,j),i],edge[v,j]
            face=path((A,B,bar(C),bar(D)))[0]
            # Separately follow the three-dimensional row transfer rule for
            # the temporal faces, including the shift after the last time row.
            if j==3:
                w=step(v,i)
                J=tuple((u+t)%m for u,t,m in zip(v[:3],shift[:3],shape[:3]))+(0,)
                if v[3]!=shape[-1]-1:J=(*v[:3],v[3]+1)
                temporal=path((edge[v,i],edge[w,3],bar(edge[J,i]),bar(edge[v,3])))[0]
                check(temporal==face,'time gluing')
            if i==0:
                neighbor=step(v,0)
                dot=path((edge[v,j],edge[step(v,j),0],bar(edge[neighbor,j]),bar(edge[v,0])))[0]
                check(dot==face,'spatial kernel')
            for tau in product((0,1),repeat=3):
                sign=flip(v,i,tau) if j==3 else 1
                xcut= -1 if i==0 and j==3 and tau[0] and v[0]==shape[0]-1 and v[3]==shape[3]-1 else 1
                tangent= -1 if i>0 and j==3 and tau[i] and v[i]==shape[i]-1 and v[3]==shape[3]-1 else 1
                check(sign==xcut*tangent,'twist split')
            count+=1
    print('SU2 shape',shape,'shift',shift,'face comparisons',count,'twist signs',8*count)


def layer(shift,tau):
    # Two spatial sites y and two time rows. Edge signs are bits. Gauge-fix
    # a spanning tree and count orbit representatives. k_s=2+z, k_t=3+2z.
    v=list(product(range(2),repeat=2))
    e=[(p,i) for p in v for i in range(2)]
    def step(p,i):
        y,t=p
        if not i:return 1-y,t
        return (y+shift*t)%2,1-t
    def mask(bits):return sum(1<<i for i in bits)
    def neg(m):return -1 if m.bit_count()%2 else 1
    tree=[e.index(x) for x in [((0,0),0),((0,0),1),((0,1),0)]]
    states=[i for i in range(1<<len(e)) if not i & mask(tree)]
    gauge=sorted({mask(i for i,(p,d) in enumerate(e)
                       if u[v.index(p)]!=u[v.index(step(p,d))])
                  for u in product((0,1),repeat=len(v))})
    check(len(gauge)*len(states)==1<<len(e),'gauge quotient')
    def layer_weight(x):
        prod0=1
        for p in v:
            face=mask(e.index(b) for b in ((p,0),(step(p,0),1),(step(p,1),0),(p,1)))
            z=neg(x&face)*(-1 if tau and p==(1,1) else 1)
            prod0*=3+2*z
        return prod0
    weights=list(map(layer_weight,states))
    J=mask(i for i,((y,t),d) in enumerate(e) if d==1 and t==1)
    def val(x):
        a=sum((x>>i)&1 for i in range(0,len(e),2))
        b=sum((x>>i)&1 for i in range(1,len(e),2))
        return 3**(4-a)*5**(4-b)
    data=[sum(val(m^g) for g in gauge) for m in range(1<<len(e))]
    # Put both square-root weights on the same side by similarity.
    def matrix(sign):
        return [[weights[i]*(data[x^y]+sign*data[x^y^J]) for y in states]
                for i,x in enumerate(states)]
    return matrix(1),matrix(-1),2*len(states)*len(gauge)


def mm(A,B):
    t=list(zip(*B))
    return [[sum(x*y for x,y in zip(a,b)) for b in t] for a in A]


def traces(A):
    B=mm(A,A)
    out={}
    for l in range(3,7):
        B=mm(B,A)
        out[l]=sum(x[i] for i,x in enumerate(B))
    check(min(out.values())>0 and all(out[l+1]**2<=out[l]*out[l+2] for l in (3,4)),
          'convex power traces')
    return out


def closed(l,shift):
    # Independent enumeration of closed mod-2 plaquette surfaces on the
    # complete spacetime graph, no gauge fixing or transfer kernel.
    sites=list(product(range(l),range(2),range(2)))
    def step(p,i):
        x,y,t=p
        return ((x+(i==0))%l,(y+(i==1)+(shift*t if i==2 else 0))%2,(t+(i==2))%2)
    def edge(p,i):return 1<<(3*sites.index(p)+i)
    piv={}
    kernel=[]
    temporal=xcut=ycut=0
    k=0
    for p in sites:
        for i,j in combinations(range(3),2):
            f=edge(p,i)^edge(p,j)^edge(step(p,i),j)^edge(step(p,j),i)
            w=1<<k
            if j==2:
                temporal|=w
                if p[2]==1:
                    if i==0 and p[0]==l-1:xcut|=w
                    if i==1 and p[1]==1:ycut|=w
            while f:
                b=f.bit_length()
                if b not in piv:
                    piv[b]=(f,w)
                    break
                u,v=piv[b]
                f^=u
                w^=v
            if not f:kernel.append(w)
            k+=1
    counts=Counter()
    w=0
    for k in range(1<<len(kernel)):
        if k:w^=kernel[(k&(-k)).bit_length()-1]
        b=(temporal&w).bit_count()
        counts[(w.bit_count()-b,b,(w&xcut).bit_count()%2,(w&ycut).bit_count()%2)]+=1
    out={}
    for parity,tau in product((0,1),repeat=2):
        out[parity,tau]=sum(m*2**(4*l-a)*3**(8*l-b)*2**b*(-1)**(tau*y)
                            for (a,b,x,y),m in counts.items() if x==parity)
    return out,len(kernel)


def compare(shift):
    alltr={}
    for tau in (0,1):
        A,B,den=layer(shift,tau)
        check(not any(any(row) for row in mm(A,B)),'orthogonal blocks')
        for b,X in enumerate((A,B)):alltr[b,tau]=traces(X)
    for l in (3,4):
        raw,n=closed(l,shift)
        check(all(raw[k]*den**l==alltr[k][l] for k in raw),'closed sums')
        check(raw[1,0]>=raw[1,1]>0,'conditional twist sign')
        print('Z2 shift',shift,'L',l,'closed surfaces',1<<n,'x- signs t=0,1',
              raw[1,0],raw[1,1],'exact match')


if __name__=='__main__':
    glue((6,6,6,3),(0,1,2,0))
    glue((7,6,7,4),(0,4,3,0))
    for shift in (0,1):compare(shift)
