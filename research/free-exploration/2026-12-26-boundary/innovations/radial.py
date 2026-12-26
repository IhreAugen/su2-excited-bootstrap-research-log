"""Uniform scalar bounds for the two-rotor path calculation, exact arithmetic."""
from fractions import Fraction as Q
from math import comb
from itertools import product

B=Q(13,50)
ALPHA=Q(127,200)
C=1/(4*ALPHA*B**2)
U=(Q(986,1000),Q(329,1000),Q(36,1000))
G=(-Q(286,1000),Q(350,1000),Q(75,1000))
ABS=(Q(345,1000),-Q(205,1000),Q(75,1000))
ERR=Q(141,1000)
DISK=Q(16,25)
VERTICES=[(Q(i,1000),Q(j,1000)) for i,j in
          [(664,0),(576,332),(332,576),(0,664),(-332,576),(-576,332),(-664,0)]]


def check(ok,name):
    if not ok:
        raise ArithmeticError(name)


def plus(*terms):
    return tuple(sum((a[i] for a in terms if i<len(a)),Q())
                 for i in range(max(map(len,terms))))


def times(q,a):
    return tuple(q*x for x in a)


def mul(p,q):
    return plus(*[(Q(),)*i+times(x,q) for i,x in enumerate(p)])


def bernstein(f,m=16):
    # From powers of t in [-1,1] to Bernstein coefficients on each of m cells.
    n=len(f)-1
    margins=[]
    for cell in range(m):
        lo,dx=Q(2*cell,m)-1,Q(2,m)
        a=[sum(f[j]*comb(j,k)*lo**(j-k)*dx**k for j in range(k,n+1)) for k in range(n+1)]
        margins.extend(sum(a[k]*Q(comb(i,k),comb(n,k)) for k in range(i+1))
                       for i in range(n+1))
    return min(margins)


def tail_moments(q):
    # sum_{j>=0} j^k q^j, k=0..3
    return [1/(1-q),q/(1-q)**2,q*(1+q)/(1-q)**3,q*(1+4*q+q*q)/(1-q)**4]


def harmonic_bounds():
    # Backward message, a_0=1. Constant ratio 1/50 from n=4 onwards.
    r=[Q(1),Q(165,1000),Q(104,10000),Q(35,100000),Q(74,10**7)]
    r.append(r[4]/50)
    check((1+r[2]-r[1]**2)/2 < 3*r[1],'radial order 1')
    for n in range(2,5):
        check((r[n-1]+r[n+1])/2 < n*(n+2)*r[n],'radial higher')
    check((50+Q(1,50))/2 < 5*7,'radial tail')
    # lower barrier a_2 >= s*a_1-h, on the two endpoints of the segment.
    s,h=Q(4,25),Q(33,2000)
    margins=[]
    for x,j in product((h/s,r[1]),(0,1)):
        y=s*x-h
        margins.append(-8*y+3*s*x+j*(x-x*y-s*(1+y-x*x))/2)
    check(min(margins)>=0,'lower polygon')
    a,b,c,d=tail_moments(Q(1,50))
    check(r[4]*(5*a+b)<Q(1,20000),'value error')
    check(r[4]*(120*a+74*b+15*c+d)/3<Q(32,100000),'derivative error')
    # Forward hidden filter, first bound is L2, not the pointwise coefficient.
    p=[Q(1),DISK/2,Q(425,10000),Q(3,1000),Q(13,100000)]
    p.append(p[4]/20)
    check((1+p[2]-p[1]**2)/2 < 3*p[1]/2,'filter order 1')
    for n in range(2,5):
        check((p[n-1]+p[n+1])/2 < (n*(n+2)-p[1])*p[n]/2,'filter higher')
    check(20+Q(1,20) < 5*7-p[1],'filter tail')
    a,b,_,_=tail_moments(Q(1,20))
    pointwise=3*p[2]+4*p[3]+p[4]*(5*a+b)
    check(pointwise<ERR,'filter uniform')
    print('filter tail',pointwise,'<',ERR)
    return [(x,y,z) for x,y in [(0,0),(h/s,0),(r[1],s*r[1]-h),(r[1],r[2]),(0,r[2])]
            for z in (0,r[3])]


def compare(vertices):
    # Uniform supersolution 7/20 - 3t/100 for the logarithmic slope.
    m=(Q(7,20),-Q(3,100))
    drift=plus((Q(),-Q(5)),times(2,mul((1,0,-1),m)))
    rhs=plus((Q(1),),times(m[1],drift),times(-3,m),mul((0,-2),mul(m,m)))
    check(bernstein(times(-1,rhs))>0,'radial log slope')
    check(1-2*Q(38,100)-Q(38,100)**2>0,'radial mixed derivative')
    check(bernstein(plus(ABS,G))>0 and bernstein(plus(ABS,times(-1,G)))>0,'abs')
    low=[]
    for x,y,z in vertices:
        a=(1-y-Q(1,20000),2*x-4*z,4*y,8*z)
        theta=x/Q(165,1000)
        floor=plus(times(theta,U),((1-theta)*Q(91,100),))
        v=plus(times(theta,G),((1-theta)/10,))
        low.append(bernstein(plus(a,times(-1,floor))))
        for sign in (-1,1):
            da=plus((sign*Q(32,100000),),(a[1],2*a[2],3*a[3]))
            f=plus(times(1-ALPHA,a),mul((0,1),da),times(-1,v))
            margin=bernstein(plus(mul(a,f),times(-C,mul(da,da))))
            low.append(margin)
            if margin<=0:
                print('failed vertex',x,y,z,sign,margin)
    print('10 backward vertices, Bernstein margin >=',min(low))
    check(min(low)>0,'scalar lower envelopes')


def polygon():
    for a,b in VERTICES:
        check(a*a+b*b<Q(4,9),'outer disk')
    for (a,b),(c,d) in zip(VERTICES,VERTICES[1:]):
        check((a*d-b*c)>0 and (a*d-b*c)**2>DISK**2*((a-c)**2+(b-d)**2),'inner disk')
    print('disk',DISK,'inside polygon inside radius 2/3')
    check(bernstein(U)>Q(69,100) and bernstein(plus(G,(Q(57,100),)))>0,'minima')
    check(bernstein(plus(times(-1,ABS),(Q(63,100),)))>0,'absolute maxima')
    check((1-Q(2,3)-ERR)*Q(69,200)>Q(3,50),'Hessian floor')
    check((1+Q(2,3))*Q(57,100)+ERR*Q(63,100)<Q(21,20),'gradient floor')
    check(Q(3,50)*(4*6-2)>Q(21,20),'degree four')


if __name__=='__main__':
    compare(harmonic_bounds())
    polygon()
    print('energy ratio',B**2,'angle <=',2*B/(1+B**2))
