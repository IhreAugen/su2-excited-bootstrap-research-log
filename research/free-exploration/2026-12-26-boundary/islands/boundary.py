"""Exact growth test allowing marked faces with arbitrary one-link attachments."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb,prod
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycles'))
import growth as g


def general(used,paint,vertical,terminal):
    r=4-sum(used)
    if r>2+int(terminal) or any(x and not (used[i-1] and used[i]) for i,x in enumerate(paint)):
        return Q()
    kinds=[paint[i]+paint[(i+1)%4] for i,u in enumerate(used) if u]
    q=kinds.count(0)
    m=kinds.count(1)
    g.require(m%2==0,'paint')
    v=Q(1)
    if r:
        v=sum((-1)**(i+j)*comb(q,i)*comb(m//2,j)*g.gamma/
              (r*(vertical-g.a-g.B)+Q(3,2)*i+2*j) for i in range(q+1) for j in range(m//2+1))
    g.require(v>0,'vertical integral')
    return g.zeta/(4*g.gamma**2)*v*g.slack**r*prod(g.half[h] for h in kinds)


original=g.activity


def test(price,c=Q(3,14)):
    @cache
    def activity(used,paint):
        y=original(used,paint)
        if sum(used)<4:
            y+=price*general(used,paint,c,True)
        return y
    g.activity=activity
    g.extras.cache_clear()
    g.direction.cache_clear()
    cases={(h,k):g.step(h,k) for h in range(6) for k in range(h+1)}
    top=max(cases,key=cases.get)
    first=g.extras((0,)*4,(-1,)*4)
    x=g.zeta/4
    stem=x/(3-g.a-4*g.B)
    isolated=price*x/(4*(c-g.a-g.B))
    return top,cases[top],first+stem+isolated,cases


def ceiling(q,d=10**9):
    return -(-q.numerator*d//q.denominator)


if __name__=='__main__':
    for u,p in product(product(range(2),repeat=4),repeat=2):
        g.require(original(u,p)==general(u,p,Q(3,4),False),'old weight')
    for val in (Q(1,100),Q(1,1000),Q(1,2000),Q(1,4000),Q(1,8000),Q(1,16000),Q(1,32000)):
        key,w,t,cases=test(val)
        print(val,key,'maximum and initial upper billionths',ceiling(w),ceiling(t))
        if val==Q(1,1000):
            g.require(w<1 and t<1,'sparse test')
            g.require(1-1/g.zeta-Q(7,3000)>Q(6,10000),'sparse radius')
            g.require(8/Q(3,10000)**2<10**8,'sparse marks')
    g.a=Q(1,10000)
    g.gamma=Q(3,4)-g.a
    g.zeta=Q(10001,10000)
    loss=Q(11,1000)
    tree=Q(448,10000)
    g.B=loss+tree
    g.edge=tuple(Q(k,10**6) for k in [537486,863147,1352075])
    g.path=(None,)+tuple(Q(k,10**6) for k in [847280,1144911,1138425,1087084,1046349])
    original.cache_clear()
    s=3-3*g.B-g.a
    bound=3*g.zeta/4*(1/(4*s-6)+3/(4*s+2)-1/s)
    print('one-square vertical loss',loss,'branch',bound,'vs',tree)
    g.require(bound<tree and s>Q(3,2),'one-square branch')
    top,w,t,cases=test(Q())
    for k,f in sorted(cases.items()):
        print('all contacts',*k,'upper billionths',ceiling(f))
    print('maximum',top,'initial upper billionths',ceiling(t))
    g.require(w<1 and t<1,'one-square test')
    g.require(1-1/g.zeta>Q(9,10**5),'one-square radius')
    g.require(8/Q(5,100000)**2<=32*10**8,'one-square marks')
