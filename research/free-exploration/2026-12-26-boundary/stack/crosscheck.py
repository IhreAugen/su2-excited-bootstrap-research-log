"""Independent finite checks: explicit tangent change, mixed log, supersolutions."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path


def check(test, where):
    if not test:
        raise ValueError(where)


def dot(x,y):
    return sum(v*w for v,w in zip(x,y))


def mink(x,y):
    return 2*x[0]*y[0]-dot(x,y)


def mul(v,c):
    return tuple(t*c for t in v)


def diff(x,y):
    return tuple(v-w for v,w in zip(x,y))


def direction(s,t):
    d = s*s+t*t
    return ((1+d)/(1-d), 2*s/(1-d), 2*t/(1-d))


def angular(x):
    return (0,-x[2],x[1])


def tangent():
    # Two nonconstant real modes. Compare the raw-coordinate action with
    # each block in COORDINATES. Scaling is chosen inside the angular ball.
    fs = [direction(Q(i,20),Q(j,20)) for i,j in product(range(-2,3),repeat=2)]
    n = 0
    for f,l in product(fs,repeat=2):
        p,q = f[0],f[1:]
        h = mul(l,1/dot(f,l))
        def pi(x):
            return diff(x[1:],mul(q,mink(f,x)))
        check(pi(f)==(0,0) and dot(h,f)==1,'vacuum')
        kq = angular(f)[1:]
        check(pi(angular(f)) == kq, '10')
        for z in product((Q(-3,7),Q(0),Q(5,3)), repeat=2):
            d = (dot(q,z)/p,)+z
            t = diff(d,mul(f,dot(h,d)))
            check(pi(t)==z and dot(h,t)==0, 'inverse')
            pred = diff(diff(angular((0,)+z)[1:],mul(kq,dot(h,d))),mul(q,dot(kq,z)))
            check(pi(angular(t))==pred, '11')
            kk = dot(h,angular(t))
            check(kk*kk <= Q(4,25)*(-mink(d,d)), '01')
            check(dot(t,t) <= (1+Q(118,500))*(-mink(d,d)), 'embedding')
            n += 1
    print('tangent coordinate tests',n)


def mixed():
    # Exact 4-leg transfer. Rotations are placed before and after two
    # parity-changing plaquettes. Compute scalars and the mixed derivative
    # of log Z both by quotient differentiation and by a formal log.
    legs = list(product(range(4),repeat=4))
    base = ((5,1,1,0),(1,2,0,0),(1,0,2,0),(0,0,0,2))
    face = ((0,0,0,1),(0,0,0,-2),(0,0,0,3),(1,-2,3,0))
    angle = ((0,0,0,0),(0,0,-1,0),(0,1,0,0),(0,0,0,0))
    def action(vec,op,positions):
        for k in positions:
            vec = {s:sum(op[s[k]][v]*vec[s[:k]+(v,)+s[k+1:]]
                         for v in range(4) if op[s[k]][v]) for s in legs}
        return vec
    def amplitude(i,j,left,right,first,second):
        vec = {s:int(not any(s)) for s in legs}
        for op,support in [(base,range(4)),(angle,[i] if left else []),
                           (face,range(4) if first else []),(base,range(4)),
                           (face,range(4) if second else []),
                           (angle,[j] if right else []),(base,range(4))]:
            vec = action(vec,op,support)
        return vec[0,0,0,0]
    # Formal variables h,k square to zero, lambda is retained to order 2.
    def multiply(x,y):
        out = {}
        for a,v in x.items():
            for b,w in y.items():
                pos = tuple(m+n for m,n in zip(a,b))
                if pos[0] <= 1 and pos[1] <= 1 and pos[2] <= 2:
                    out[pos] = out.get(pos,0)+v*w
        return out
    for i,j in ((0,0),(0,1)):
        z = {}
        for left,right,one,two in product(range(2),repeat=4):
            key = (left,right,one+two)
            z[key] = z.get(key,0)+amplitude(i,j,left,right,one,two)
        z0 = z[0,0,0]
        check(all(z[h,k,1]==0 for h,k in product(range(2),repeat=2)), 'first order')
        a = {k:Q(v,z0) for k,v in z.items() if k!=(0,0,0)}
        power = {(0,0,0):1}
        formal = Q(0)
        for r in range(1,5):
            power = multiply(power,a)
            formal += Q((-1)**(r-1),r)*power.get((1,1,2),0)
        quotient = (a[1,1,2]-a[1,1,0]*a[0,0,2]-a[1,0,2]*a[0,1,0]
                    -a[0,1,2]*a[1,0,0]+2*a[1,0,0]*a[0,1,0]*a[0,0,2])
        check(quotient==formal and formal!=0, 'second order')
        print('four-leg model, two rotation sites',i,j,'degree one zero, degree two',formal)


def supersolutions():
    # Upper certificates rounded outwards, checked by multiplication.
    # No import from budget.py. All proposed bounds must satisfy the inequalities.
    rows = Path(__file__).with_name('budget.txt').read_text().splitlines()
    n = 0
    for i,line in enumerate(rows):
        if not line.endswith(' OK'):
            continue
        l,t,r = map(Q,line.split()[1:4])
        printed = dict(s.split('=') for s in rows[i+1].split())
        def up(s):
            return (int(Q(printed[s])*1000)+1)*Q(1,1000)
        # Use a separate Taylor tail with 7 positive terms and geometric remainder.
        x = 8*r
        ex = sum(x**i/factorial(i) for i in range(7)) + x**7/factorial(7)/(1-x/8)
        c = Q(9,25)
        m = 6*(Q(21,25)+Q(25,16)*((1+5*r)*ex-1))
        C = 30*Q(25,16)*ex
        mp = 6*Q(25,16)*(13+40*r)*ex
        m1 = r*(Q(25,32)+Q(21,25)*(Q(2,5)+r/2))
        c1 = Q(25,8)+Q(21,25)*(Q(2,5)+5*r/2)
        check(l*m<c*r and c>l*mp and c>t+l*C,'radius')
        # Give each downstream response some slack independently.
        j = up('J')
        j1 = up('J1')
        u,w = up('U')*Q(101,100), up('W')*Q(101,100)
        v = up('X')*Q(103,100)
        h = up('H')*Q(104,100)
        check(j >= Q(7,20)+r+Q(2,5)*r*r+15*l*m,'source')
        check(j1 >= r/5+(15+Q(5,6)*(1+Q(2,5)*r))*l*m1,'singleton')
        check(c*u >= j+t*u+l*C*u,'first response')
        check(c*w >= Q(7,20)+(1+Q(4,5)*r)*r+Q(40,3)*l*m+l*mp*w,'future response')
        check(c*v >= l*C*(v+8*u*w)+(1+Q(4,5)*r)*u+
              Q(20,3)*(j+(t+l*C)*u),'mixed response')
        check((h-l*Q(21,50)*v)*(Q(6,5)-t)>=Q(2,5)*(j1+l*c1*u),'log')
        k = 1-Q(59,150)-5*h
        check(k>0 and (1+k-10*h)*(Q(36,25)-t*t)>8*Q(59,500)*Q(6,5),'coercivity')
        print('verified rounded supersolutions',l,t,'H <=',h)
        n += 1
    check(n==5,'all rows')


if __name__ == '__main__':
    tangent()
    mixed()
    supersolutions()
