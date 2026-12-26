"""Rational tests for time-dependent charged responses. See README.md."""
from fractions import Fraction as Q


def check(v,msg):
    if not v:
        raise ArithmeticError(msg)


def ceiling(x,n=7):
    return Q((x*10**n).__ceil__(),10**n)


def barrier(H,b,C,t):
    """Tangent upper bound sqrt(9+4*b^2*x) <= (9+4*b^2*x+t^2)/(2t)."""
    a=(1+b)*b*b/6
    m=(1+b)*(1-C*b/3)-2*H*b*b/t
    k=(1+b)*C*C/6-H*(9+t*t)/(2*t)
    check(a>0 and k>0 and 4*a*k>m*m,'positive quadratic')
    check(1+b>2*H*b*b/t,'positive upper slope')
    inv=1+b/2
    I=2*C/inv
    print('barrier',H,b,C,t,'Fisher <=',I,'tangent margin >=',-ceiling(m*m/(4*a)-k))
    return inv,C,I


def casimir(d,stars,lag,w,e):
    """Pauli projection and integration by parts at one charged vertex."""
    check(len(stars)==d,'incidence')
    a=min(row[0] for row in stars)
    U=2*sum(row[1] for row in stars)
    r=(2-2*lag)**2/(12*lag*a)
    s=2*(1+2*lag)**2/(12*lag*a)
    check(0<lag<1 and w>2+r and (w-2-r)*(w+1-s)>r*s,'Schur')
    check(6*Q(d-1,d)>lag*U+w*e,'commutator margin')
    c=(Q(3,d)+e)/4
    print('vertex',d,'a',a,'U',U,'parameters',lag,w,'horizontal >=',e,'charge >=',c)
    return c


def atom(c,mu,v):
    a=mu-c
    check(a>0 and v>=0,'moments')
    return [(c,v/(a*a+v)),(mu+v/a,a*a/(a*a+v))]


def chi(distribution):
    return sum(p/(2*x) for x,p in distribution)


def add(A,B):
    return [(x+y,p*q) for x,p in A for y,q in B]


def main():
    internal=barrier(Q(20,7),Q('.48'),Q('6.105'),Q('3.44'))
    exposed=barrier(Q(10,3),Q('.43'),Q('6.67'),Q('3.39'))
    tri=barrier(Q(4,3),Q('.88'),Q('3.92'),Q('3.78'))
    cb=casimir(6,[internal]*3+[exposed]*3,Q('.0313'),Q('14.20'),Q('.183'))
    ci=casimir(6,[internal]*6,Q('.0327'),Q('13.39'),Q('.194'))
    ct=casimir(3,[tri]*3,Q('.0746'),Q('5.81'),Q('.386'))
    I=internal[2]
    face=chi(atom(2*cb,Q(3,2),I/4))
    core=chi(atom(2*ci,Q(3,2),I/4))
    iso=chi(atom(2*ci,Q(3,2),3*I/16))
    unit=atom(ct,Q(3,4),tri[2]/16)
    free=chi(add(unit,unit))
    weak=chi(add(add(unit,unit),add(unit,unit)))
    for name,x in [('throughout box',face),('interior',core),
                   ('isotropic torus',iso),('decoupled',free),
                   ('magnetic response at zero interface',weak)]:
        print(name,x,'<=',ceiling(x),f'{float(ceiling(x)):.7f}')
    check(face<1 and iso<1 and free<Q(1,2),'target')


if __name__=='__main__':
    main()
