"""Squared negative Sobolev norm of the centered future score, up to order 4."""
from fractions import Fraction as Q
from field_series import (Layer,make_source,check,inner,prod,gradient,plus,op,
                          scaled,remove_constant,directed_response,signatures,signature)
from plane import perimeter


def series(a):
    g1,g2,g3,q1,q2=(a[k] for k in ['G1','G2','G3','q1','q2'])
    g1,g2,g3=map(remove_constant,(g1,g2,g3))
    f=op(g1,lambda d:Q(1,d))
    f2=prod(f,f)
    c=plus(scaled(prod(f,g1),2),scaled(gradient(f,f),-1))
    r=remove_constant(plus(g2,gradient(q1,f)))
    y=op(r,lambda d:Q(1,d))
    k2=inner(g1,f)
    k3=2*inner(f,g2)+inner(q1,c)
    k4={'score':2*inner(f,g3),'mixed':2*inner(q1,prod(f,g2,signatures(q1))),
        'weight':inner(q2,c),'center':-2*inner(q1,f)*inner(q1,g1),'new':inner(r,y)}
    return f,y,(k2,k3,sum(k4.values())),k4


def verify(a,f,y,values):
    """Expand the centered elliptic equation through cubic order instead.

    At cubic order only the projection on the electric support of f is used.
    The raw messages are separately compared to the wave equation in plane_check.
    """
    g1,g2,g3,q1,q2=(a[k] for k in ['G1','G2','G3','q1','q2'])
    g1,g2,g3=map(remove_constant,(g1,g2,g3))
    p2=plus(q2,scaled(prod(q1,q1,a['keep']),-Q(1,2)))
    sig=signatures(f)
    z=op(remove_constant(plus(g3,gradient(q1,y,sig),gradient(p2,f,sig))),lambda d:Q(1,d))
    check(all(signature(k) in sig for k in z),'third projection')
    # q-weighted gradient energy of r f + r^2 y + r^3 z
    lap=lambda v:op(v,lambda d:d)
    ff=gradient(f,f)
    b2=inner(lap(f),f)
    b3=inner(ff,q1)+2*inner(lap(f),y)
    b4=inner(ff,q2)+2*inner(q1,gradient(f,y,signatures(q1)))+inner(lap(y),y)+2*inner(lap(f),z)
    check((b2,b3,b4)==values,'elliptic equation')


def compute(n,profile,probe,bc='flat',depth=2):
    layer=Layer(n,profile,bc,depth)
    v,norm=make_source(layer,probe)
    record={}
    sigma=directed_response(layer,v,norm,record=record)
    f,y,values,terms=series(record)
    verify(record,f,y,values)
    vals=tuple(x/norm for x in values)
    check(vals[0]==Q(4,243),'quadratic test')
    check(vals[1]==sigma[1]/6,'cubic test for these real profiles')
    if profile=='alternating' and bc=='flat':
        d,e=perimeter(n,n)
        a=[v.get(t,0)*layer.tips[t] for t in layer.order]
        s=sum(d[k]*x*x+2*e[k]*x*a[(k+1)%len(a)] for k,x in enumerate(a))
        check(s/(6*norm)==vals[1],'perimeter')
    print('case',n,profile,probe,bc,depth,'directions',len(f),len(y))
    print('K2 K3 K4',*vals)
    print('K4',' '.join(k+'='+str(x/norm) for k,x in terms.items()))
    print('decimal',' '.join(f'{float(x):.10f}' for x in vals),
          'partial sum',f'{float(sum(vals)):.10f}',flush=True)


if __name__=='__main__':
    for args in [(3,'alternating','one'),(3,'alternating','pair'),(3,'alternating','all'),
                 (3,'alternating','cycle3'),(3,'flat','cycle3'),(3,'alternating','all','flux'),
                 (3,'alternating','one','flat',1),(4,'alternating','corner')]:
        compute(*args)
