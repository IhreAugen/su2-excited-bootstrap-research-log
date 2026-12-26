"""Scalar cumulants and the small-time strip obstruction, rational checks."""
from fractions import Fraction as Q
from math import comb, factorial


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def cumulants(N):
    c={}
    # Haar moments E[(Re U)^(2j)] = Catalan(j)/4^j.
    m={2*j:Q(comb(2*j,j),4**j*(j+1)) for j in range(N//2+1)}
    for n in range(2,N+1,2):
        c[n]=m[n]-sum(comb(n-1,k-1)*c[k]*m[n-k] for k in range(2,n,2))
        if n>2:
            rhs=-sum(k*(n-k)*comb(n,k)*c[k]*c[n-k] for k in range(2,n,2))
            require(c[n]*n*(n+2)==rhs,'Bessel recursion')
        require((-1)**(n//2-1)*c[n]>=6*Q(factorial(n-1),24**(n//2)),'sign and growth')
    return c


def mult(n,j):
    return comb(n,n//2-j)- (comb(n,n//2-j-1) if n//2>j else 0)


def check():
    c=cumulants(128)
    for n in range(2,129,2):
        a={0:1}
        for step in range(n):
            b={}
            for i,k in a.items():
                for l in (i+1,i-1):
                    if l>=0:
                        b[l]=b.get(l,0)+k
            a=b
        require(a[0]==mult(n,0) and a[2]==mult(n,1)<=3*a[0],'tensor multiplicities')
        if n<=16:
            print('slots',n,'moment cumulant',c[n],'singlets',a[0],'triplets',a[2],
                  'eigenvalue',2**n*c[n]/a[0])
    print('Haar moments and spin steps checked to',128)
    # For a fixed row of q faces and a fixed lag spread <= 1,
    # the lower comparison uses e^{-3/4} > 1/3 on each shared slot.
    # These are sizes of explicit lower estimates, not simulated terms.
    for q in (1,2,4,8):
        for n in (2,4,8,16,32,64,128):
            h=Q(1,400*q*n*n)
            lower=Q(mult(n,0),2)*2**n*Q(1,2**(2*q*n))*(
                  6*Q(factorial(n-1),24**(n//2)))**(2*q+2)
            lower*=h**(q*n)*Q(1,3**(n*(q-1))*factorial(n))
            k=lower.numerator.bit_length()-lower.denominator.bit_length()
            scale=Q(2)**k
            require(Q(1,2)<lower/scale<2,'binary bracket')
            print(f'lower size q={q} n={n} between binary exponents {k-1} and {k+1}')


if __name__=='__main__':
    check()
