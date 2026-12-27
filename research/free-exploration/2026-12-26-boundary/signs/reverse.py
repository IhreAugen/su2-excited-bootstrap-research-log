"""Finite arithmetic checks for REVERSE.md, independent of sample data."""
from fractions import Fraction as F
from math import comb


def require(ok):
    if not ok:
        raise ArithmeticError("reverse comparison")


def commutator():
    # One plaquette on the class-function subspace: four identical edge spins.
    # Multiplication by half trace has off-diagonals 1/2 in the character basis.
    n=25
    def V(x):
        y=[F(0)]+x+[F(0)]
        return [(y[i]+y[i+2])/2 for i in range(n)]
    def dot(x,y):
        return sum(u*v for u,v in zip(x,y))
    def mul(x,y):
        return [u*v for u,v in zip(x,y)]
    def sub(x,y):
        return [u-v for u,v in zip(x,y)]
    def K(x):
        return sub([l*(l+2)*z for l,z in enumerate(x)],V(x))
    checks=0
    for R in range(1,11):
        a=[F(max(l-R,0),4) for l in range(n)]
        q=[4*t*t for t in a]
        def H(x):
            return sub(K(x),mul(x,q))
        def ad(x):
            return sub(mul(a,H(x)),H(mul(a,x)))
        for j in range(n):
            x=[F(int(i==j)) for i in range(n)]
            exact=sub(mul(a,ad(x)),ad(mul(a,x)))
            expected=[-z/16 if min(j,l)>=R else F(0)
                      for l,z in enumerate(V(x))]
            require(exact==expected)
            checks+=1
        u=[F((-1)**i*(i+R),1+i%4) for i in range(n)]
        v,w=mul(a,u),mul(q,u)
        double=sub(mul(a,ad(u)),ad(v))
        require(dot(K(u),w)==dot(w,w)+4*dot(v,H(v))+2*dot(u,double))
        for l in range(n):
            require(a[l]**2<=F(l*(l+2),16))
            if l>=R:
                require(64*F(l-R//2,4)**2 >= R**2)
            if l>=2*R:
                require(F(l*(l+2),4)<=32*a[l]**2)
    print('double commutator columns',checks,'form identities',10)


def cos_moment(k,m):
    # Haar radial density is (1-cos(2 theta))/pi. Count constant Fourier terms.
    numerator=0
    for j in range(m+1):
        freq=(m-2*j)*k
        numerator+=comb(m,j)*(2*int(freq==0)-int(abs(freq)==2))
    return F(numerator,2**(m+1))


def radial():
    count=0
    for k in range(1,18,2):
        require(cos_moment(k,2)==(F(1,4) if k==1 else F(1,2)))
        if k==1:
            continue
        for m in range(43):
            target=F(0) if m%2 else F(comb(m,m//2),2**m)
            require(cos_moment(k,m)==target)
            count+=1
    print('Haar and angular moments k>=3',count)
    # Raw norm and cross term, multiplying independent straight lines.
    for n in (1,4,9,16,36):
        t=F(1,n+2)
        Z=F(0)
        for j in range(0,n+1,2):
            Z+=comb(n,j)*(t*t*cos_moment(3,2))**j
        a=(1+t*t/2)**n
        b=(1-t*t/2)**n
        require(2*Z==a+b)
        require(1-b/Z==(a-b)/(a+b))
    print('squared amplitudes and odd test norms checked',5)


if __name__=='__main__':
    commutator()
    radial()
