"""Independent ambient-coordinate polynomials and Casimir/product check."""
from fractions import Fraction as Q
from math import prod
from functools import cache
from pathlib import Path
import json
import moments
from message import image,check


def add(*rows):
    result={}
    for row in rows:
        for p,q in row.items():
            result[p]=result.get(p,0)+q
    return {p:q for p,q in result.items() if q}


def ambient(i,j,k,fac=1,m=()):
    if i<0 or j<0 or not fac:
        return {}
    e=[i,0,0,0,j,0,0,0]
    for l in m:
        e[l]+=1
    a={tuple(e):fac}
    for _ in range(k):
        b={}
        for h,c in a.items():
            for l in range(4):
                p=list(h)
                p[l]+=1
                p[l+4]+=1
                b[tuple(p)]=b.get(tuple(p),0)+c
        a=b
    return a


def d(p,l):
    res={}
    for v,c in p.items():
        if v[l]:
            u=list(v)
            u[l]-=1
            res[tuple(u)]=v[l]*c
    return res


def times(p,l=None,fac=1):
    res={}
    for v,c in p.items():
        u=list(v)
        if l is not None:
            u[l]+=1
        res[tuple(u)]=c*fac
    return res


@cache
def integral(p):
    if any(k%2 for k in p):
        return Q()
    # Reduce Haar even moments on each sphere by peeling two coordinates.
    if not any(p):
        return Q(1)
    i=next(j for j,k in enumerate(p) if k)
    b=list(p)
    b[i]-=2
    n=sum(p[:4]) if i<4 else sum(p[4:])
    return integral(tuple(b))*Q(p[i]-1,n+2)


def average(p):
    return sum((x*integral(v) for v,x in p.items()),Q())


def square(p):
    return sum((x*y*integral(tuple(u+v for u,v in zip(i,j)))
                for i,x in p.items() for j,y in p.items()),Q())


def norms(i,j,k):
    """Straight derivatives at z=(1,0,0,0), v=(0,1,0,0)."""
    p=ambient(i,j,k)
    A=add(ambient(i-1,j,k,i,(1,)),ambient(i,j-1,k,j,(5,)))
    hess=[]
    for l in range(1,4):
        hess.append(add(ambient(i-2,j,k,i*(i-1),(1,l)),ambient(i,j-2,k,j*(j-1),(5,l+4)),
           ambient(i-1,j-1,k,i*j,(5,l)),ambient(i-1,j-1,k,i*j,(1,l+4)),
           times(p,fac=-(i+j)) if l==1 else {}))
    def mixed(m):
        deriv=[d(A,l) for l in range(m,m+4)]
        rad=add(*(times(u,m+l) for l,u in enumerate(deriv)))
        entry=add(deriv[1],times(rad,m+1,-1))
        return average(entry),square(entry),sum(square(x) for x in deriv)-square(rad)
    return average(p),square(p),square(hess[0]),sum(map(square,hess)),mixed(0),mixed(4)


def four_lap(m):
    a,b,c=m
    return {m:-(3*(a+c)*(a+c+2)+3*(b+c)*(b+c+2)+(a+b)*(a+b+2)),
          (a-2,b,c):4*a*(a-1),(a,b-2,c):4*b*(b-1),(a,b,c-2):6*c*(c-1),
          (a-1,b-1,c+1):2*a*b,(a-1,b+1,c-1):6*a*c,(a+1,b-1,c-1):6*b*c}


def independent_image(rows,D):
    out={}
    def update(p,l,u):
        if sum(p) and (l or u):
            x,y=out.get(p,(0,0))
            out[p]=x+l,y+u
    for p in ((1,0,0),(0,1,0)):
        update(p,0,4*D*D)
    for pos,(p,l,u) in enumerate(rows):
        lp=four_lap(p)
        for k,r in lp.items():
            if r>0:
                update(k,r*D*l,r*D*u)
        for j,(q,v,w) in enumerate(rows[:pos+1]):
            lm=four_lap(tuple(x+y for x,y in zip(p,q)))
            # Four times Gamma by polarizing the Laplacian. Corresponding
            # contractions always appear in the same order in four_lap.
            for (k,r),x,y in zip(lm.items(),lp.values(),four_lap(q).values()):
                s=r-x-y
                check(s%2==0,'polarisation')
                if s:
                    a=s//2 if j==pos else s
                    tmp=[a*m*n for m in (l,u) for n in (v,w)]
                    update(k,min(tmp),max(tmp))
    return out


if __name__=='__main__':
    box=json.loads(Path(__file__).with_name('coefficients.json').read_text())
    rows=[((i,j,k),l,u) for i,j,k,l,u in box['rows']]
    a=independent_image(rows,box['D'])
    check(a==image(rows,box['D']),'box image')
    print('all Duhamel intervals by polarization',len(a))
    count=0
    for p,l,u in rows:
        if sum(p)<=6:
            check(norms(*p)==moments.norms(*p),'mixed norms '+str(p))
            count+=1
    print('four-component Haar integrations',count)
