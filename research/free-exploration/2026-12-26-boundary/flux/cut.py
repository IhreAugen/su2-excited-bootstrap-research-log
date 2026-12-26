"""Cut-and-reflect geometry audit in rational unit quaternions, including the kinetic jets."""
from pathlib import Path
from itertools import product
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'probe'))
from algebra import I,E,add,mul,scale,bar,dot,path,unit,check

Z=(0,0,0,0)




def jetmul(a,b):
    # Value, first derivative, second derivative (not the Taylor coefficient).
    x,y,z=a
    u,v,w=b
    return (mul(x,u),add(mul(y,u),mul(x,v)),
            add(add(mul(z,u),mul(x,w)),scale(mul(y,v),2)))


def constant(q):return q,Z,Z


def expjet(v,eps):return I,scale(v,eps),scale(I,-1)


def measure(q,words):
    acc=constant(I)
    for word in words:
        p=constant(I)
        for e,sign in word:
            a=q(e)
            p=jetmul(p,a if sign>0 else tuple(map(bar,a)))
        acc=jetmul(acc,tuple((x[0],0,0,0) for x in p))
    return tuple(t[0] for t in acc)


def test(L,ny,nz):
    shape=(L,ny,nz)
    n=L//2
    odd=L%2
    sites=list(product(*(range(v) for v in shape)))
    trans=list(product(range(ny),range(nz)))
    both=[(u,i) for u in trans for i in (1,2)]

    def step(p,i):return tuple((a+(j==i))%shape[j] for j,a in enumerate(p))
    def face(p,i,j):
        return [((p,i),1),((step(p,i),j),1),((step(p,j),i),-1),((p,j),-1)]
    def plane(x):return [face((x,)+u,1,2) for u in trans]
    def stroke(x,u):return ((x,)+u,0)
    def line(u):return [(stroke(x,u),1) for x in range(L)]
    def word(f,q):return path([q[e] if d>0 else bar(q[e]) for e,d in f])
    def canonical(f):return tuple(sorted(e for e,d in f))

    faces=[face(p,i,j) for p in sites for i,j in [(0,1),(0,2),(1,2)]]
    edges=[(p,i) for p in sites for i in range(3)]
    q={e:unit() for e in edges}
    raw=[word(f,q)[0] for f in faces]

    # The x links are cut at n-1 and L-1 for even length, n for odd length.
    left=[j-1+odd for j in range(1,n+1)]
    right=[L-1+odd-x for x in left]
    cut={(p,i) for p,i in edges if i==0 and (p[0] in left)!=(step(p,i)[0] in left)
         and p[0] in left+right and step(p,i)[0] in left+right}
    check(len(cut)==(2-odd)*ny*nz,'cut count')
    g={p:I for p in sites}
    for e in cut:
        p,i=e
        v=step(p,i)
        if p[0] in left:g[p]=bar(q[e])
        else:g[v]=q[e]
    h={(p,i):mul(g[p],mul(x,bar(g[step(p,i)]))) for (p,i),x in q.items()}
    check(all(h[e]==I for e in cut),'gauge fixing')
    check(raw==[word(f,h)[0] for f in faces],'gauge invariance')
    counts={}
    def take(f,value,kind):
        key=canonical(f)
        check(key not in counts and word(f,h)[0]==value,'individual face '+kind)
        counts[key]=kind

    # Assemble Eqs. (2)-(3) from the two half graphs.
    used=set(cut)
    for k,seq in enumerate((left,right)):
        layers=([0] if odd else [])+seq
        def tangent(x,u,i):return h[((x,)+u,i)]
        for x in seq:
            for f in plane(x):
                used.update(e for e,d in f)
                take(f,word(f,h)[0],'tangent')
        for x,y in zip(layers,layers[1:]):
            first=x if k==0 else y
            def normal(u):
                used.add(stroke(first,u))
                val=h[stroke(first,u)]
                return val if k==0 else bar(val)
            for u,i in both:
                v=step((x,)+u,i)[1:]
                b=mul(normal(u),mul(tangent(y,u,i),bar(normal(v))))
                take(face((first,)+u,0,i),dot(tangent(x,u,i),b),
                     'shared-side' if x==0 and odd else 'internal')
    if odd:
        for f in plane(0):
            used.update(e for e,d in f)
            take(f,word(f,h)[0],'shared')
    for p,i in cut:
        for j in (1,2):
            a,b=h[p,j],h[step(p,0),j]
            take(face(p,0,j),dot(a,b),'cut')
    check(used==set(edges) and set(counts)=={canonical(f) for f in faces},'full cover')
    for u in trans:
        x=path([h[stroke(k,u)] for k in range(odd+n-1)])
        y=path([bar(h[stroke(k,u)]) for k in range(L-2+odd,odd+n-1,-1)])
        check(dot(x,y)==word(line(u),q)[0],'straight split')

    # Gauge-invariant product with a crossing link present three times. Test the
    # unfixed second derivative against both residual Gauss derivatives.
    count=0
    for e in sorted(cut)[:2]+sorted(cut)[-2:]:
        p,_=e
        words=[line(p[1:]),face(p,0,1),face(p,0,2)]
        for a in E:
            def change(f):
                if f==e:return expjet(a,1)
                return constant(h[f])
            expected=measure(change,words)
            for v,eps in ((p,-1),(step(p,0),1)):
                def transformed(f):
                    w,i=f
                    x=constant(h[f])
                    if f==e:return x
                    if w==v:return jetmul(expjet(a,eps),x)
                    if step(w,i)==v:return jetmul(x,expjet(a,-eps))
                    return x
                check(expected==measure(transformed,words),'two sided jet')
                count+=1
    print(shape,'edges',len(edges),'cut',len(cut),'faces',len(counts),'classes',
          [(a,list(counts.values()).count(a)) for a in sorted(set(counts.values()))],
          'lines',len(trans),'two-sided jets',count)


if __name__=='__main__':
    for L,y,z in [(6,6,6),(7,6,8),(8,7,6),(9,8,7),(10,6,6),(13,7,8)]:test(L,y,z)
