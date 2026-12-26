"""Physical-link incidence, center signs and independent rotation differences.
Finite differences are diagnostics only. See WINDING.md for the inequalities.
"""
from collections import Counter
from math import sin,cos,sqrt,prod
from random import Random
from jets import times,star,add,scale,dot,basis,one
from winding import check


def geometry(n):
    # Transverse coordinates are taken modulo n; sites on the reference line have y=z=0.
    def edge(j,d,side):
        u=[j%n,0,0]
        if side:
            u[abs(side)]=1 if side>0 else n-1
        return (*u,d)

    steps=[]
    counts=Counter()
    for j in range(n):
        rail=edge(j,0,0)
        detours=[]
        for side in (1,-1,2,-2):
            d=abs(side)
            forward=side>0
            shift=0 if forward else side
            path=[(edge(j,d,shift),forward),
                  (edge(j,0,side),True),
                  (edge(j+1,d,shift),not forward)]
            x=[j,0,0]
            for e,s in path:
                a=e[-1]
                if not s:
                    x[a]=(x[a]-1)%n
                check(tuple(x)==e[:3],'edge base')
                if s:
                    x[a]=(x[a]+1)%n
                counts[e]+=1
            check(x==[(j+1)%n,0,0],'detour end')
            detours.append(path)
        steps.append((rail,detours))
    check(all(e not in counts for e,_ in steps),'central leg touched')
    check(all(v==(2 if e[-1] else 1) for e,v in counts.items()),'incidence')
    check(len(counts)==8*n,'support')
    return steps


def norm(q):
    return sqrt(dot(q,q))


def point(rng):
    q=tuple(rng.uniform(-1,1) for _ in range(4))
    return scale(1/norm(q),q)


def run(n,seed):
    rng=Random(seed)
    steps=geometry(n)
    corners={e for _,paths in steps for p in paths for e,s in p}
    U={e:point(rng) for e in sorted(corners|{e for e,_ in steps})}
    tau=1/50

    def factor(j):
        e,paths=steps[j]
        x=U[e]
        y=[]
        for path in paths:
            r=one
            for key,s in path:
                r=times(r,U[key] if s else star(U[key]))
            y.append(r)
        w=[dot(x,z) for z in y]
        s=sum(w)
        v=add(*y,scale(-s,x))
        t=tau*norm(v)
        value=add(scale(cos(t),x),scale(sin(t)/norm(v) if t else tau,v))
        return value,s,w

    def wilson():
        q=one
        for j in range(n):
            value,_,_=factor(j)
            q=times(q,value)
        return q[0]

    original=wilson()
    def modify(f):
        for e,q in U.items():
            U[e]=f(e,q)
    for axis in range(3):
        def switch(e,q):
            return scale(-1,q) if e[-1]==axis and e[axis]==n-1 else q
        modify(switch)
        check(abs(wilson()-(-1 if axis==0 else 1)*original)<1e-12,'center')
        modify(switch)

    rotations={}
    def gauge(e,q):
        i=e[:3]
        j=list(i)
        j[e[-1]]=(j[e[-1]]+1)%n
        a=rotations.setdefault(i,point(rng))
        b=rotations.setdefault(tuple(j),point(rng))
        return times(times(a,q),star(b))
    modify(gauge)
    check(abs(wilson()-original)<1e-12,'gauge')
    h=1e-5
    count=0
    for j in sorted({0,n//2,n-1}):
        rail,paths=steps[j]
        _,s,w=factor(j)
        for e,cap in [(rail,3*(1-tau*s)**2)]+[(e,tau**2*(2+z*z))
                                               for z,p in zip(w,paths) for e,_ in p]:
            q=U[e]
            cost=0
            for d in basis:
                U[e]=times((cos(h),*scale(sin(h),d)),q)
                up=factor(j)[0]
                U[e]=times((cos(h),*scale(-sin(h),d)),q)
                down=factor(j)[0]
                cost+=norm(add(up,scale(-1,down)))**2/(4*h*h)
            U[e]=q
            check(cost<=cap+1e-8,'derivative bound')
            count+=1
    return count


if __name__=='__main__':
    for m in range(6,97):
        geometry(m)
    print('periodic incidence L=6..96 checked')
    for m in (6,7,12,31,58,61):
        count=sum(run(m,11*i+7) for i in range(4))
        print('L',m,'gauge and center checks 4','local derivative sums',count)
