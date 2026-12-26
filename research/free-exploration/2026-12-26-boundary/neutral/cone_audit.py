"""Rebuild the finite-volume incidence from links, independently of the 2x2 reduction."""
from fractions import Fraction as Q
from itertools import product


def check(q,msg):
    if not q:
        raise ValueError(msg)


def incidence(L):
    dirs=list(range(3))
    def shift(v,i):
        return tuple((z+int(i==j))%L for j,z in enumerate(v))
    links=[(v,i) for v in product(range(L),repeat=3) for i in dirs]
    index={e:k for k,e in enumerate(links)}
    faces=[]
    for v,i in links:
        for j in dirs[i+1:]:
            faces.append([index[e] for e in [(v,i),(v,j),(shift(v,i),j),(shift(v,j),i)]])
    return links,faces


def push(faces,x):
    # returns NN^t x on original link variables.
    y=[0]*len(x)
    for p in faces:
        a=sum(x[e] for e in p)
        for e in p:y[e]+=a
    return y


def shift(x,h):
    return [x[(j+h)%len(x)] for j in range(len(x))]


def verify(L):
    links,faces=incidence(L)
    pos=[v[2] for v,i in links]
    layers=[[j for j,e in enumerate(links) if e[1]!=2 and pos[j]==k] for k in range(L)]
    roots=layers[0]
    a=[int(z==0 and i!=2) for (p,i),z in zip(links,pos)]
    seq=[]
    for n in range(23):
        r=[a[g[0]] for g in layers]
        check(all(a[e]==b for b,g in zip(r,layers) for e in g),'transverse degeneracy')
        seq.append(r)
        a=push(faces,a)
    check(seq[0]==[1]+[0]*(L-1),'source')
    check(seq[1]==[10,1]+[0]*(L-3)+[1],'initial coefficients')
    for n in range(2,len(seq)):
        prev=seq[n-1]
        want=[18*t+u+v-64*w for t,u,v,w in zip(prev,shift(prev,-1),shift(prev,1),seq[n-2])]
        check(seq[n]==want,'recurrence from det=16 at level '+str(n))
    # Exact Green function, pick rational s in (0,1). First verify the scalar inverse,
    # then test the corresponding unreduced two-component vector on the actual graph.
    for s in [Q(1,2),Q(1,100),Q(29,30)]:
        a=(s+1/s)/2
        g=[2*(s**j+s**(L-j))/((1/s-s)*(1-s**L)) for j in range(L)]
        check([2*a*u-b-c for u,b,c in zip(g,shift(g,1),shift(g,-1))]==[2]+[0]*(L-1),
              'Green function on circle')
    for w in [3,4,11,50]:
        # polynomial test with arbitrary nonconstant tangential data
        g=[(j*j-9)*(-1)**j for j in range(L)]
        u=[(w*w-4)*y for y in g]
        v=[2*(x+y) for x,y in zip(g,shift(g,1))]
        x=[(v if i==2 else u)[z] for (p,i),z in zip(links,pos)]
        y=push(faces,x)
        lhs=[2*w*w*f-k for f,k in zip(x,y)]
        rhs=[(2*(w**4-9*w*w+16)*g[z]-w*w*(g[z-1]+g[(z+1)%L]))
             if i!=2 else 0 for (p,i),z in zip(links,pos)]
        check(lhs==rhs,'unreduced resolvent')
    print('L',L,'links',len(links),'faces',len(faces),'coefficients',len(seq),
          'layer size',len(roots),'3 periodic Green and 4 unreduced resolvent tests passed')


def reflection():
    count=0
    for L in range(6,21):
        for x in [Q(0),Q(1,7),Q(2,3),Q(17,18),Q(1)]:
            def gamma(j):return (x**j+x**(L-j))/(1+x**L)
            for d in range(1,L//2+1):
                check(gamma(d)**2<=gamma(min(2*d,L//2)),'folded reflection')
                count+=1
    print('finite reflection comparisons',count)


if __name__=='__main__':
    for L in [6,7,8,9,13,20]:verify(L)
    reflection()
