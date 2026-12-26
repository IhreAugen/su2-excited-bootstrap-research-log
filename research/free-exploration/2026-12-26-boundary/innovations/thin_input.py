"""Second-order columns on the actual small-transverse box of the width test.

Locality applies only to the probe. All links, the full potential and the
crossing faces are present in encode().
"""
from event_input import (Q,Layer,make_source,edges,op,add,inner,scaled,plus,
                         lam,encode,check,make)
from field_series import remove_constant,gradient,potential_step


def local_columns(n,profile,probe,bc,depth,length):
    layer=Layer(n,profile,bc,depth,length)
    v,sq=make_source(layer,probe)
    F1=op(layer.full,lambda t:Q(4,t))
    # Only products with an occurrence of a differentiated X-link survive.
    touch={m:x for m,x in F1.items() if edges(m)&v.keys()}
    other={m:x for m,x in F1.items() if m not in touch}
    F2=plus(potential_step(touch,touch),scaled(potential_step(touch,other),2))
    G1=layer.restrict(touch,v)
    G2=layer.restrict(F2,v)
    q1=remove_constant(plus(layer.restrict(F1),op(layer.pinned,lambda t:Q(4,t))))
    f=op(G1,lambda t:Q(1,t))
    y=op(remove_constant(plus(G2,gradient(q1,f))),lambda t:Q(1,t))
    alpha=Q(3,2)
    h=scaled(f,2)
    check(all(lam(m)==6 for m in f),'source order')
    # After splitting y by degree there is one additional independent
    # probe from the Hessian test. Keep the same basis order as event_input.
    from field_series import bilinear
    phi=remove_constant(layer.restrict(F1))
    r=op(G2,lambda t:Q(t,2))
    add(r,bilinear(q1,h,lambda w,l,d:Q((6+d-w)*(6-d+w),8)))
    add(r,bilinear(phi,h,lambda w,l,d:Q(w*w-(d-6)**2,4)))
    D=op(r,lambda t:2/(t*(t-2*alpha)))
    candidates=[('f',h),('D',D)]+[
        ('K'+str(k),{m:t for m,t in y.items() if lam(m)==k})
        for k in sorted(set(map(lam,y)))]
    columns=[]
    orthogonal=[]
    for label,col in candidates:
        tmp=col
        for p,d in orthogonal:
            tmp=plus(tmp,scaled(p,-inner(tmp,p)/d))
        d=inner(tmp,tmp)
        if d:
            columns.append((label,col))
            orthogonal.append((tmp,d))
    return layer,v,sq,columns


def inputs(s,depth,probe='corner'):
    n=2*s+1
    L=3*s+2
    data=local_columns(n,'alternating',probe,'flat',depth,L)
    return encode(data,n,'flat',L)


if __name__=='__main__':
    for arg in [(3,'alternating','cycle3','flat',2),(4,'alternating','corner','flat',1),
                (3,'alternating','all','flux',2),(3,'flat','cycle3','flat',2)]:
        a,b=make(*arg)
        c,d=encode(local_columns(*arg,5),arg[0],arg[3],5)
        check(a==c and b==d,'full/short inputs')
        print(*arg,'identical full input',len(a),'bytes')
    for s,j in [(2,2),(4,4),(4,6),(5,7)]:
        x,y=inputs(s,j)
        print('s',s,'depth',j,'links/faces/observed/functions',x.splitlines()[0].decode(),
              'basis',*y)
