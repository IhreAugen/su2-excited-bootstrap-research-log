"""Check arithmetic, interpolation and the signed quaternion schedule."""
from fractions import Fraction as F
from itertools import product
from math import factorial


def require(a):
    if not a:
        raise ArithmeticError('Green kernel check')


def constants():
    vertices=8*8*9
    bad_cost=F(64*512**2,96)
    # log(24)<3.5 by a finite exponential sum.
    require(sum(F(7,2)**k/factorial(k) for k in range(12))>24)
    slack=bad_cost/(4*vertices)-F(7,2)
    require(slack>72)
    print('vertex cap',vertices,'log path exponent lower',slack)
    # cosh(a)-1 <= a^2 for a<=1 via (2n)! >= 2*12^(n-1).
    require(F(1,2)/(1-F(1,12))<1)
    require(F(1+4,100)<F(1,2))
    print('energy loss upper 1/20 of good mass')


def time_edges():
    # Four corners of one space-time square with the usual Lipschitz constraints.
    # For any bad endpoint check both the discrete horizontal slopes and the
    # interpolated continuous difference, with and without time-boundary contacts.
    sides=[(0,1),(2,3),(0,2),(1,3)]
    count=0
    for bad in product([False,True], repeat=4):
        for vals in product(range(-2,3),repeat=3):
            p=(0,)+vals
            if any(abs(p[i]-p[j])>int(not (bad[i] or bad[j])) for i,j in sides):
                continue
            for j in (0,1):
                require(abs(p[j]-p[j+2])<=1)
                if bad[j] and bad[j+2]:
                    require(p[j]==p[j+2])
            for t in (F(0),F(1,5),F(2,3),F(1)):
                d=(p[0]-p[1])*(1-t)+(p[2]-p[3])*t
                require(abs(d)<=1)
                if (bad[0] and bad[2]) or (bad[1] and bad[3]):
                    require(d==0)
            count+=1
    print('integer square labelings',count)


def identity():
    count=0
    for a,b,u,v in product(range(1,5),range(1,5),range(-2,3),range(-2,3)):
        # a,b represent exp(phi) and v already includes transport.
        delta=(u-v)*(a*a*u-b*b*v)-(a*u-b*v)**2
        cosh=F(a*a+b*b,2*a*b)
        require(delta==-2*(cosh-1)*(a*u)*(b*v))
        require(abs(delta)<=(cosh-1)*((a*u)**2+(b*v)**2))
        count+=1
    print('weighted bilinear tests',count)


def schedule():
    # Signed multiplication table for (1,i,j,k); derive conjugation on each basis.
    def mul(a,b):
        if a==0 or b==0 or a==b:
            return (-1,0) if a==b and a else (1,a+b)
        return (1 if a%3+1==b else -1,6-a-b)
    total=[0]*4
    for q,j in product(range(4),repeat=2):
        s,r=mul(q,j)
        t,k=mul(r,q)
        require(k==j)
        total[k]+=(39-1)*s*t*(-1 if q else 1)
    coeffs=[F(z,4*40) for z in total]
    J=coeffs[0]
    require(coeffs[1:]==[0,0,0] and J>F(361,392))
    lower=2*(1-J)-F(128,10000)
    require(lower>F(1,20))
    print('diagonal average',' '.join(map(str,coeffs)),'mass before smoothing',lower)


if __name__=='__main__':
    constants()
    time_edges()
    identity()
    schedule()
