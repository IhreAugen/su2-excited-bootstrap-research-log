"""Certified decimal rates. No transcendental floating inputs."""
from fractions import Fraction as Q
from itertools import product
from math import comb,isqrt


def check(ok,tag):
    if not ok:raise ArithmeticError(tag)


def exp_bounds(x):
    # Absolute tail after degree 26, valid also for signed x.
    check(abs(x)<=1,'series interval')
    out=t=Q(1)
    for j in range(1,27):
        t*=x/j
        out+=t
    e=2*abs(t*x)/27
    return out-e,out+e


def printed(x):
    return f'{float(x):.10f}'


def verify(c,large):
    p=Q('0.08185266')
    if not large:
        beta=Q('.00454')
        special=Q('.00828')
        for count,q in enumerate(map(Q,['.060626','.02835','0']),1):
            slope=beta if count==3 else special
            check(3*(p-q)>=count*c+4*slope*comb(count,2),'cell bound')
    else:
        beta=special=Q()
        check(p-6*Q(1,100000)>=c,'thermodynamic cost')
    for ker in [Q(4),Q(7,4),Q(1)]:
        for e in [Q(),Q(1,100)]:
            u=Q(4,3)**2*(c-e)**3/ker
            print('pressure',c,'kappa',ker,'energy density',e,
                  'rate floor x 10^9',isqrt(int(u*10**18)))
            if ker==4:
                minimal=Q(('.01559' if large else '.01071') if e==0 else
                          ('.01282' if large else '.00828'))
                check(u>minimal**2,'shared prefactor')
    # Local exponential moments for the two families of incidence masks.
    for wall in (False,True):
        if wall:
            b=special
            degree=5
            t=Q('.217' if large else '.203')
            h=Q('.02334' if large else '.01923')
        else:
            b=beta
            degree=13
            t=Q('.182' if large else '.171')
            h=Q('.00977' if large else '.00818')
        m=Q()
        for u,v in product(range(3),repeat=2):
            d=u+v
            x=-t*c*d/(1 if wall else 2)-2*t*b*u*v+t**3*d*(d+wall)/6
            m+=Q(comb(2,u)*comb(2,v),16)*exp_bounds(degree*x)[1]
        slack=exp_bounds(-degree*h)[0]-m
        check(slack>0,'read bound')
        print('slab' if wall else 'all edges','clock',t,'rate',h,
              'mgf slack',printed(slack))

    # Row order, pair (u,v) counts the available faces in the two directions.
    pairs=[(0,1),(0,2),(1,1),(1,2),(2,2)]
    floors=list(map(Q,('.03070 .05426 .05426 .07354 .08999' if large else
                       '.02119 .03759 .04124 .05770 .07485').split()))
    for (u,v),bound in zip(pairs,floors):
        d=u+v
        loss=c*d+special*u*v
        k=Q(d+3,4)
        t=max((Q(i,1000) for i in range(300)),key=lambda x:2*x*loss-2*d*k*x**3/3)
        gain=2*t*loss-2*d*k*t**3/3
        prob=1-exp_bounds(-gain)[1]
        check(prob>bound,'entropy chord')
        print('neighbors',u,v,'clock',t,'1-bias',printed(prob),'floor',bound)
    a,b,x,y,z=floors
    check(2*a+2*y-4*x<0 and 2*b+z-4*a-4*y+4*x<0,'monotonic in L')
    unit=(8*a+2*b+16*x+8*y+z)/36+z/2
    check(unit>Q('.09778' if large else '.07745'),'wall entropy')
    print('vn bits at L=6, floor',unit,'odd link floor',z/2)


if __name__=='__main__':
    verify(Q('.06367'),False)
    verify(Q('.08179'),True)
    check(Q(3,1)**2*Q(9,2)<(7-Q(9,16))**2,'product energy constant')
    check((1-Q(8,300))/5>Q('.194'),'hyperbolic tangent')
    check(exp_bounds(Q('.7'))[1]**2<Q('4.06'),'exponential')
    check((Q('4.06')*Q('.8'))**2<Q(39)**2*Q('.194')**3,'group integration')
    print('product energy, short time and Haar integral verified')
