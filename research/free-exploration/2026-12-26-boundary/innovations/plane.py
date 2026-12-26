"""Cubic boundary operator for the full-plane instantaneous energy test."""
from fractions import Fraction as Q

ALPHA=Q(3,2)


def check(ok,label):
    if not ok:
        raise ArithmeticError(label)


def coeff(n):
    return Q(4,3*n)


def second(k):
    l=3*k
    return 2*coeff(k+1)**2*l/(16*(Q(l,2)-ALPHA))


def side(j):
    """Per boundary face, sum over the two normal directions, per tip."""
    energy=Q(3*(j+1),4)
    A=Q(3,8)/energy+Q(1,8)/(energy+2)
    B=Q(1,2)/(energy+2)
    d=2*6*Q(4,27)/4*coeff(3)*coeff(j)
    return d*B,d*A


def corner():
    # The coefficients of v_a.v_b count both orders, divide by two for P_ab.
    t=Q(4,27)
    q=3*coeff(3)*t
    hh=9*t**2
    w=Q(1,8)*(2*q+hh)*coeff(2)
    mixed=6*t*Q(1,2)*coeff(2)*coeff(3)*Q(3,8)*coeff(3)
    return 2*(w+mixed)/2


def walk(n,m):
    for L in (n,m,n,m):
        yield 2
        yield from [3]*(L-1)


def perimeter(n,m):
    size=2*n+2*m
    diag=[Q()]*size
    next_=[]
    for i,j in enumerate(walk(n,m)):
        d,o=side(j)
        diag[i]+=d
        diag[(i+1)%size]+=d
        next_.append(o+(corner() if j==2 else 0))
    return diag,next_


def above(z,diag,edges):
    # Arrowhead elimination of zI-P, with the closing edge kept separate.
    current=z-diag[0]
    last=z-diag[-1]
    link=edges[-1]
    for i in range(len(diag)-2):
        if current<=0:
            return False
        last-=link**2/current
        link=edges[i]*link/current
        current=z-diag[i+1]-edges[i]**2/current
    return current>0 and current*last>(link+edges[-2])**2


def perron(n,m):
    d,o=perimeter(n,m)
    s=10**10
    lo,hi=0,s
    while hi-lo>1:
        mid=(lo+hi)//2
        if above(Q(mid,s),d,o):
            hi=mid
        else:
            lo=mid
    check(not above(Q(lo,s),d,o) and above(Q(hi,s),d,o),'bracket')
    return lo,hi


def row_check():
    check(second(2)==Q(8,81) and second(3)==Q(1,24),'quadratic')
    check(corner()==Q(52,729),'hidden corner')
    row=sum(side(2))+sum(side(3))+corner()
    check(row>2*sum(side(3)) and row==Q(556,4131),'corner row')
    print('sigma2 tip',second(2),'bulk',second(3),'xi2 tip',second(2)/ALPHA)
    print('tangential corner diagonal / offdiagonal',*side(2))
    print('tangential side diagonal / offdiagonal',*side(3))
    print('additional hidden corner',corner())
    print('sigma3 <=',row,'xi3 <=',row/ALPHA)
    print('truncated at r=1, row sum, xi <=',(second(2)+row)/ALPHA,
          'diagnostic only, NO bound on the remainder')
    for n,m in [(3,3),(3,4),(4,4),(5,7),(8,8),(12,17),(24,24),(49,49)]:
        lo,hi=perron(n,m)
        print(n,m,'sigma3 bracket',lo,hi,'times 1e-10')


if __name__=='__main__':
    row_check()
