"""Independent tensor Bernstein signs after clearing denominators, plus Laplace algebra."""
from fractions import Fraction as Q
from math import comb, factorial


class Polynomial:
    def __init__(self, value):
        self.coef = value if isinstance(value,dict) else {(0,0):Q(value)}

    def __mul__(self, other):
        if not isinstance(other,Polynomial):
            other = Polynomial(other)
        out = {}
        for (i,j),x in self.coef.items():
            for (k,l),y in other.coef.items():
                pos=i+k,j+l
                out[pos] = out.get(pos,0)+x*y
        return Polynomial(out)

    __rmul__ = __mul__

    def __add__(self, other):
        if not isinstance(other,Polynomial):
            other = Polynomial(other)
        out=self.coef.copy()
        for p,v in other.coef.items():
            out[p]=out.get(p,0)+v
        return Polynomial(out)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-1)*other

    def __rsub__(self, other):
        return other+(-1)*self


def positive(name, f):
    n=max(i for i,j in f.coef)
    m=max(j for i,j in f.coef)
    low=min(sum(t*comb(u,i)*comb(v,j)/(comb(n,i)*comb(m,j))
                for (i,j),t in f.coef.items())
            for u in range(n+1) for v in range(m+1))
    print(name, n, m, 'min Bernstein',low)
    if low <= 0:
        raise ValueError(name)


def determinants():
    theta=Polynomial({(1,0): Q(1)})
    q=Q(1,3)+Polynomial({(0,1):Q(1,27)})
    a=Q(3,4)
    m=Q(13,20)
    b=3*m
    M=Q(6,5)
    # Determinants of the bottom-right principal submatrices, even case.
    E=M-theta*Q(1,3)
    old,minor=1,3*b+a-E-theta
    positive('even3',minor)
    for i,h in [(2,0),(1,a),(0,2)]:
        old,minor=minor,(i*b+h-E)*minor-(i+1)*theta*old
        positive('even'+str(i),minor)
    # Odd case. U,V are the numerators of the two one-particle denominators.
    E=m-theta*q
    H=3*b-E-theta
    L=(2*b+a-E)*H-3*theta
    U=(b-E)*L-theta*H
    A=(2-a-E)*L-theta*H
    V=L+A*q
    for n,f in zip('HLUAV', [H,L,U,A,V]):
        positive(n,f)
    den=4*(a-E)*U*V
    num=theta*q*(L+(a-E)*H)*((b+a)*V+3*U)
    positive('ratio below 97/100',Q(97,100)*den-num)


def rates():
    a=Q(3,4)
    m=Q(13,20)
    M=Q(6,5)
    eta=Q(1,1000)
    # First integrate over the two time variables s=lag, b=length-lag,
    # or s=length, b=extra time. Exponents are stored as positive rates.
    entries=[(Q(1,4),2*m,2*m),(a,2*m+M,2*m+M),(-1,2*m+2*a,2*m+2*a),
             (1,4*m,M),(-1,3*m+a,M)]
    tr=sum(2*c/(x*y) for c,x,y in entries)
    # Hilbert-Schmidt square as a product of separate u,v integrals.
    y=M-eta
    terms=[(Q(1),2,0),(2,1,1),(1,0,2),(2/y,1,0),(2/y,0,1),(2/y**2,0,0)]
    def moment(n):
        return factorial(n)/(2*(m-eta))**(n+1)
    norm2=sum(c*d*moment(i+k)*moment(j+l)
              for c,i,j in terms for d,k,l in terms)
    print('feedback',3*tr,'shift factor^2',norm2)
    if norm2>=64 or tr+8*eta>=Q(5,16):
        raise ValueError('frequency')


if __name__=='__main__':
    determinants()
    rates()
