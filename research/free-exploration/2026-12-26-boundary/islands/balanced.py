"""Use both tree totals, allowing arbitrary one-link attachments at all exposed edges."""
from math import prod,comb
from fractions import Fraction as Q
from functools import cache
from boundary import g,ceiling


def setup(z=Q(103,100),a=Q(1,100),loss=Q(1,12),branch=Q(76,1000),
          E=(546604,852507,1370146),P=(839520,1150056,1143404,1091314,1050065),
          price=Q(0),weak=Q(3,14)):
    g.a=a
    g.gamma=Q(3,4)-a
    g.zeta=z
    g.B=loss+branch
    g.edge=tuple(Q(k,10**6) for k in E)
    g.path=(None,)+tuple(Q(k,10**6) for k in P)
    factor=Q(72058,100000)
    tip=Q(13878,10000)
    g.require(factor**2>=Q(27,52) and tip**2>=Q(52,27),'rounding')
    @cache
    def activity(used,paint):
        r=4-sum(used)
        if r>3 or any(x and not (used[i-1] and used[i]) for i,x in enumerate(paint)):
            return Q()
        kinds=[paint[i]+paint[(i+1)%4] for i,u in enumerate(used) if u]
        q=kinds.count(0)
        m=kinds.count(1)
        def vertical(rate):
            return sum((-1)**(i+j)*comb(q,i)*comb(m//2,j)*g.gamma/
                       (r*rate+Q(3,2)*i+2*j) for i in range(q+1) for j in range(m//2+1))
        v=Q(1) if not r else Q()
        if 0<r<3:
            v=vertical(g.gamma-g.B)
        if price and r:
            v+=price*vertical(weak-a-branch)
        return (g.zeta/(4*g.gamma**2)*v*(1,factor,1,tip)[r]
                *prod(g.half[h] for h in kinds))
    g.activity=activity
    g.extras.cache_clear()
    g.direction.cache_clear()
    s=3-a-3*g.B
    y=3*z/4*(1/(4*s-6)+3/(4*s+2)-1/s)
    g.require(s>Q(3,2) and 3*g.half[2]**2>=1,'branch parameters')
    first=g.extras((0,)*4,(-1,)*4)
    total=first+z/(4*(s-g.B))+price*z/(16*(weak-a-branch))
    values={(h,k):g.step(h,k) for h in range(6) for k in range(h+1)}
    return y,total,values


def run():
    y,t,d=setup()
    g.require(y<Q(76,1000) and t<1 and max(d.values())<1,'growth')
    print('branch',y,'upper billionths',ceiling(y),'vs 76000000')
    print('initial upper billionths',ceiling(t))
    for k,v in sorted(d.items()):
        print('path pair',*k,'upper billionths',ceiling(v))
    print('worst',max(d,key=d.get),max(d.values()))
    q=Q(101,103)
    n=1
    while (n+1)*(2*n+1)*q>n*(2*n-1):
        n+=1
    value=2*n*(2*n-1)*q**n*t
    print('two marks maximum at',n,'upper',ceiling(value,1))
    g.require(value<6000,'marked estimate')


if __name__=='__main__':
    run()
