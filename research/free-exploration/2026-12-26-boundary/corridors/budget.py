"""Interval transfer estimate for every spatial cut with two W events."""
from fractions import Fraction as Q

a,b=Q(7,40),Q(133,200)
c,d=Q(19,100),Q(1,4)
gamma=Q(1,200)
x=Q(90)
y=Q(1,7200)
r=y/a
z=x*y*y/a**4


def require(good,detail):
    if not good:
        raise ArithmeticError(detail)


def trace(g):
    t=3-2*g
    return Q(3,16)/t**2*(1/(t-Q(3,2))-1/(t+Q(1,2)))


def cost(m):
    t=Q(3,2)-2*gamma
    return 2/t*(2/(m-gamma)+3/t)


def sizes(j,k):
    # exponents beyond four per heavy slab
    return z**j*r**(k-4*j)


def tail(shift,mult,j0=0,t0=0):
    """Sum mult*(2k+shift)^2*z^j*r^t for j>=j0,t>=t0, k=4j+t."""
    u=shift+8*j0+2*t0
    ej=z/(1-z)
    et=r/(1-r)
    variance=64*z/(1-z)**2+4*r/(1-r)**2
    mean=u+8*ej+2*et
    return mult*z**j0*r**t0*(variance+mean*mean)/(1-z)/(1-r)


def fixed(j,kmin):
    # Only the tail at this fixed j, k>=kmin
    return tail(3,2,j,kmin-4*j)-tail(3,2,j+1,kmin-4*j)


def main():
    require(16*c*c<=9-48*a and 16*d*d<=9-12*b,'mixing rates')
    require(0<r<1 and 0<z<1 and d>c>gamma,'summability')
    t=trace(gamma)
    t1=trace(gamma+Q(1,20))
    small=6*(t**3+Q(10,84)*t1**2)
    require(small<Q(1,100),'two distinct faces')
    terms={
        'empty':t,
        'transverse':cost(c)*(7*sizes(0,2)+fixed(0,4)),
        'one heavy':x*y*y*(cost(d)/b**4+small)+cost(c)*fixed(1,6),
        'two heavy':cost(c)*(25*sizes(2,8)+fixed(2,9)),
        'three or more':cost(c)*tail(3,2,3,0)
    }
    ratio=x*sum(terms.values())
    require(ratio<Q(9,10),ratio)
    require(4*(1+2/(c-gamma))<50 and Q(3,2)-2*gamma>1,'ends')
    end=50*tail(5,3)
    total=2*x*end*end/(1-ratio)
    require(total<3*10**10,'prefactor')
    for s,v in terms.items():
        print(s,'x cost <',Q(1+int(x*v*10**9),10**9))
    print('ratio <',Q(1+int(ratio*10**9),10**9))
    print('one end <',int(end)+1,'two orientations <',int(total)+1)
    print('per complete slab squared',1/(x*x*y))
    print('domain',c,d,gamma,x,y,r,z)
    print('trace',t,'two distinct',small)


if __name__=='__main__':
    main()
