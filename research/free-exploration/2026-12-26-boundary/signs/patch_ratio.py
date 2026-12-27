"""Locality, parity convolution and two-block endpoint checks."""
from fractions import Fraction as F
from itertools import combinations,product


def require(ok):
    if not ok:
        raise ArithmeticError("parity comparison")


def geometry(L):
    # Translate one transverse column: face membership uses only the x coordinate.
    layers=tuple(range(0,3*(L//3),3))
    checked=0
    for a in range(L):
        for i,j in combinations(range(3),2):
            face=((a,i),(a,j),((a+int(j==0))%L,i),((a+int(i==0))%L,j))
            touched=set()
            for k in layers:
                if any((x==k if d==0 else (x-k)%L in (0,1)) for x,d in face):
                    touched.add(k)
            require(len(touched)<=1)
            checked+=1
    return checked


def kernel(t,broken=False):
    return [[F(1+((x//2+1)*(3+y//2)+t*(x//2+(2*y//2 if broken else 2*(y//2))+1)
                    +int(x%2!=y%2)*(2+t))%11)
             for y in range(4)] for x in range(4)]


def parity(K,s):
    return [[(row[j]+s*row[j^1])/2 for j in range(4)] for row in K]


def multiply(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def ratio(A):
    return max(abs(x-y)/(x+y) for row in A for x,y in zip(row[::2],row[1::2]))


def test(A,B):
    # Odd separately in two signs, with correlated transverse coefficients.
    def psi(x):
        i,j=x
        return (-1)**(i+j)*(3*(i//2)+2*(j//2)-1)
    raw=odd=even=positive=F(0)
    for x,y in product(product(range(4),repeat=2),repeat=2):
        p=psi(x)*psi(y)
        aa,bb=A[x[0]],B[x[1]]
        a,b=aa[y[0]],bb[y[1]]
        c,d=aa[y[0]^1],bb[y[1]^1]
        raw+=p*a*b
        odd+=p*(a-c)*(b-d)/4
        even+=abs(p)*(a+c)*(b+d)/4
        positive+=abs(p)*a*b
    require(raw==odd and even==positive and abs(raw)<=ratio(A)*ratio(B)*even)
    return raw!=0


def main():
    print('column face tests',sum(geometry(L) for L in range(6,80)))
    # First attempt: 2*y//2 reads the sign, instead of twice the orbit label.
    A,B=kernel(0),kernel(1,broken=True)
    lhs,rhs=parity(multiply(A,B),-1),multiply(parity(A,-1),parity(B,-1))
    require(B[0][0]!=B[1][1] and lhs!=rhs)
    print('broken sign symmetry, original mismatch',lhs[0][0],rhs[0][0])
    nonzero=0
    for t,s in product(range(6),repeat=2):
        A=kernel(t)
        B=kernel(s)
        require(all(A[i][j]==A[i^1][j^1] for i,j in product(range(4),repeat=2)))
        C=multiply(A,B)
        for sig in (-1,1):
            require(parity(C,sig)==multiply(parity(A,sig),parity(B,sig)))
        require(ratio(C)<=ratio(A)*ratio(B))
        nonzero+=int(test(A,B))
    print('36 pairs, nonzero signed matrix elements',nonzero)
    require(nonzero>0)


if __name__=='__main__':
    main()
