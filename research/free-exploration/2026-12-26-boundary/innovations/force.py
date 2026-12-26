"""First force coefficient and quaternion tangent identities, all rational."""
from fractions import Fraction as Q
from itertools import product


def check(b,msg):
    if not b:raise ArithmeticError(msg)


def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def comm(x,y):
    return tuple(Q(a-b,2) for a,b in zip(mul(x,y),mul(y,x)))


def linear(x,s,y):
    return tuple(a+s*b for a,b in zip(x,y))


def check_geometry():
    axis=[(0,1,0,0),(0,0,1,0),(0,0,0,1)]
    count=0
    for y0 in product(range(-3,4),repeat=3):
        y=(0,)+y0
        p=[comm(e,y) for e in axis]
        z=[mul(v,e) for v,e in zip(p,axis)]
        check(all(sum(a[j] for a in z)==2*y[j] for j in range(4)),'Ito product')
        check(sum(dot(v,v) for v in p)==2*dot(y,y),'parallel damping')
        for e,v in zip(axis,p):
            check(not dot(v,y),'skew')
            # coefficient of dB in d(yU) matches infinitesimal change.
            check(linear(mul(y,e),1,v)==linear(mul(e,y),-1,v),'linearized SDE')
        count+=1
    print('quaternion vectors',count,'input directions',len(axis))


def main():
    check_geometry()
    corner=Q('0.148778719')
    lam=Q(3,4)
    for name,size,rate,c in [('corner',2,lam,corner),
                             ('one exposed edge',1,lam,Q(2,27)),
                             ('interior',1,2*lam,Q(2,27))]:
        # Gram factor (4c)/16, ordered kernel row bound 2*size/rate.
        raw=c*size/(2*rate)
        beta=raw*4/2
        print(name,'force variance coefficient',raw,'leading beta <=',beta)
        check(beta<Q('.396744'),'leading term')
    for s in (1,2,3,4,5,7,10,20):
        a,b=0,1000000000
        while a+1<b:
            t=(a+b)//2
            if 16*t**(s+1)<=(t+10**8)**(s+1):a=t
            else:b=t
        print('middle planes',s,'sufficient beta',Q(a,10**8))


if __name__=='__main__':
    main()
